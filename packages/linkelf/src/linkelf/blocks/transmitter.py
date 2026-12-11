"""Transmitter blocks: PAM symbols to the transmitted waveform (both views), and the Tx DAC.

:class:`PamTransmitter` is the reference transmitter, assembled from the transmit DSP's blocks (:mod:`linkelf.blocks.tx_dsp`). Process view, per chunk of symbols: the level table (:class:`~linkelf.blocks.tx_dsp.PamMapper`;
by default the equally spaced levels of :func:`~linkelf.core.signal.sources.stimulus.symbol_levels`), the Tx FFE in the symbol domain
(:class:`~linkelf.blocks.tx_dsp.TxFfe`: its taps, or a DPD FFE's 2D LUT), an optional memoryless DPD
(:class:`~linkelf.blocks.tx_dsp.MemorylessDpd`), an optional DAC (:class:`TxDac`), Tx noise (white per symbol, at the FFE output: the
SNDR model, shaped by the pulse without Tx FFE), the hold, optionally with Tx jitter that moves each symbol's pulse (the standard's
model) or each transition (:func:`~linkelf.core.signal.sources.stimulus.jittered_hold_chunk`), and the edge FIR. An optional driver
DDJ reads the per-UI output after the DAC, the signal a driver sees, before the Tx noise.
Linear view: the DTFT of one symbol's waveform (Tx FFE, hold, edge and the jitter delay).
"""

from __future__ import annotations

import dataclasses
import os
import warnings

from dataclasses import dataclass, field
from pathlib import Path
from typing import NamedTuple

import numpy as np
from scipy.signal import lfilter

from linkelf.core.noise import jitter as NS
from linkelf.core.signal.dsp.taps import check_banks, fir_sparse, fir_stream
from linkelf.core.signal.ams.adc import AdcChunk, adc_new, adc_quantize
from linkelf.core.noise.streams import jitter_new, noise_read, white_noise_new
from linkelf.core.noise.devices import tx_noise_rms_v
from linkelf.core.signal.sources.stimulus import (EdgeFilter, edge_filter, hold_upsample, jittered_hold_chunk,
                                                  jittered_hold_new, tx_ddj_chunk, tx_ddj_new)
from linkelf.core.signal.dsp.mapper import is_equal_spacing, level_indices
from linkelf.core.types import Chunk, NoiseSource, SettingUpdate, TimeBase
from linkelf.blocks.base import Block, Knob, LinearView, ProcessResult
from linkelf.blocks.stages import Decision, Filter, Source
from linkelf.blocks.tx_dsp import MemorylessDpd, PamMapper, TxFfe, TxPrecoder

__all__ = ["PamTransmitter", "TxDac", "TxDspOutput", "JitterDoubleCountWarning"]

_SUFFIX = {"DutyCycle": "dcd", "BoundedJitter": "buj", "PeriodicJitter": "pj"}
_DAC_TIE = 1e-9
"""Fraction of an LSB: an FFE sum this close to a code boundary sits on it. FFE outputs are a finite set and some
fall exactly on a boundary (0 for a mid-rise grid), and the rounding of the sum depends on where the chunk is cut."""


def _extra_jitter_sources(name, levels):
    """Timing sources (distributions) of a clock's extra jitter levels, for the linear view; a frequency
    offset is a drift and declares none."""
    out, seen = [], {}
    for lv in levels:
        kind = type(lv).__name__
        if kind not in _SUFFIX:
            continue
        seen[kind] = seen.get(kind, 0) + 1
        sid = f"{name}.{_SUFFIX[kind]}" + (f"{seen[kind]}" if seen[kind] > 1 else "")
        x, p = NS.timing_distribution(lv)
        out.append(NoiseSource.timing(sid, x_ui=x, p=p))
    return out


class JitterDoubleCountWarning(UserWarning):
    """A clock, a :class:`PamTransmitter` or a :class:`~linkelf.blocks.receiver.Sampler`, built with a dual-Dirac at the lumped level
    (``jitter_dd_ui`` not 0) and, among its mechanisms (``jitter_extra``), timing sources that dual-Dirac may already hold: a
    duty-cycle distortion, a bounded jitter or periodic tones (:mod:`linkelf.core.noise.jitter`, "Two levels of jitter"). Both levels are applied, so the same jitter may be counted twice: keep one. Raised when the block is built, at the first
    line outside the package that built it (Python shows it once per such line); nothing is refused and no result changes."""


#: the timing sources a dual-Dirac lumps: a dual-Dirac itself, a duty-cycle distortion, a bounded jitter and periodic
#: tones; not a frequency offset or a spread spectrum, drifts a dual-Dirac does not fit
_DUAL_DIRAC_LUMPS = (NS.DualDirac, NS.DutyCycle, NS.BoundedJitter, NS.PeriodicJitter)


def _holds_jitter(level) -> bool:
    """Whether a level holds any jitter: a size, a peak to peak or a tone's amplitude not 0."""
    if isinstance(level, (NS.DualDirac, NS.BoundedJitter)):
        return float(level.amplitude) != 0
    if isinstance(level, NS.DutyCycle):
        return float(level.pp) != 0
    if isinstance(level, NS.PeriodicJitter):
        return any(float(t[0]) != 0 for t in level.tones)
    return False


def _dual_dirac_overlap(dd_ui, levels) -> tuple:
    """The levels of a clock's ``jitter_extra`` that its lumped dual-Dirac ``dd_ui`` may already hold: those of a kind a
    dual-Dirac lumps that hold any jitter, in their order, where ``dd_ui`` is not 0; else empty.

    Examples
    --------
    >>> _dual_dirac_overlap(0.02, (NS.DutyCycle(0.01), NS.FrequencyOffset(100.0), NS.PeriodicJitter(((0.005, 1e6),))))
    (DutyCycle(pp=0.01), PeriodicJitter(tones=((0.005, 1000000.0),)))
    >>> _dual_dirac_overlap(0.0, (NS.DutyCycle(0.01),)), _dual_dirac_overlap(0.02, (NS.PeriodicJitter(((0.0, 1e6),)),))
    ((), ())
    """
    if not float(dd_ui):
        return ()
    return tuple(lv for lv in levels if isinstance(lv, _DUAL_DIRAC_LUMPS) and _holds_jitter(lv))


#: the frames a block's warning of its jitter skips, so that it names the line that built the block: the package's and those of
#: ``dataclasses.replace`` (prefixes of the files' paths; a prefix as long as the path itself does not match)
_SKIP_FRAMES = (os.path.join(str(Path(__file__).parents[1]), ""), os.path.splitext(dataclasses.__file__)[0])


def _warn_two_levels(block) -> None:
    """Warn where a clock carries a dual-Dirac at the lumped level (``jitter_dd_ui``) and, in ``jitter_extra``, sources a dual-Dirac
    lumps: a :class:`JitterDoubleCountWarning`, at the first line outside the package that built the block; nothing
    is refused and nothing changes."""
    lumped = _dual_dirac_overlap(block.jitter_dd_ui, block.jitter_extra)
    if not lumped:
        return
    names = ", ".join(dict.fromkeys(type(lv).__name__ for lv in lumped))
    warnings.warn(f"{block.name}: its lumped dual-Dirac jitter (jitter_dd_ui, A_DD {float(block.jitter_dd_ui):g} UI) may already "
                  f"hold its {names} (jitter_extra), and both are applied, so the same jitter may be counted twice: keep one level, "
                  "jitter_dd_ui 0 with the mechanisms, or the lumped term without them",
                  JitterDoubleCountWarning, stacklevel=3, skip_file_prefixes=_SKIP_FRAMES)


@dataclass
class TxDac(Block):
    """Transmitter DAC on one value per UI: saturation at +-``full_scale_v`` and a uniform quantizer.

    The transmit chain is digital FFE, DAC, driver. The FFE lives inside :class:`PamTransmitter`, so a
    transmitter takes its DAC as ``PamTransmitter(dac=TxDac(...))`` and applies it between the FFE and
    the hold. On its own it works on any one-per-UI ``"samples"`` chunk, in front of a transmitter that
    takes samples, for instance.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    n_bits : float, optional
        Bits N, greater than 1. None: a true bypass (below).
    full_scale_v : float, optional
        Full scale F in V at the FFE output, as for the ADC, with no clip backoff: the range is +-F,
        LSB = 2 F / (2^N - 1), values beyond +-F saturate. Required with ``n_bits``.

    Notes
    -----
    The quantizer is the ADC's (:func:`~linkelf.core.signal.ams.adc.adc_quantize`), on its mid-rise grid: for
    integer N, 2^N levels with the outer ones at +-F and none at 0, so an exact 0 goes to +LSB / 2. A
    value within 1e-9 LSB of a code boundary counts as on it, and ties go up: a digital FFE's output
    can sit exactly on a boundary, and the rounding of the sum must not choose the code.

    ``n_bits=None`` is a through: the output is the input itself, nothing is drawn from any random
    stream, and a :class:`PamTransmitter` with it gives the same bits as one without.

    Process view: a ``"samples"`` chunk in and out. Observable ``"dac_clipped"``: the number of saturated
    values in the chunk. Linear view: a through with the quantization noise as a flat source, LSB^2 / 12 at
    the symbol rate, as :class:`~linkelf.blocks.receiver.AdcQuantizer` does, valid while the input does
    not saturate.

    No standard defines a Tx DAC, and a sheet's run has none. A walk of a link takes a transmitter's DAC by this linear
    view: its quantization noise, LSB^2 / 12 per symbol, added to the Tx noise in variance and carried to the decision as the Tx noise
    is, through the pulse with no Tx FFE. That holds where the transmit DSP's outputs fall across the steps at random: through a pulse
    the error's variance is within about 12 % of LSB^2 / 12 from some fifty distinct outputs (53 from PAM4 through a Tx FFE of three
    unequal taps), and where they are fewer (NRZ, or no Tx FFE) it is a fixed error per output, anywhere from 0 to about 1.5 times
    that, which the walk's warnings say. The steps themselves and the clipping are not on a pulse (the walk says when the outputs reach
    past the full scale); a time-domain run and the pattern path, which run this block, take them.

    Not modelled: INL and DNL, glitches, finite settling, tap resolution (the FFE taps are ideal numbers,
    and only the sum of the taps goes through the DAC), output impedance.

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
    >>> dac = TxDac("dac", tb, n_bits=2, full_scale_v=1.5)
    >>> r = dac.process(Chunk(np.array([-2.0, 0.2, 0.99]), 3, tb, "samples", "V"), None)
    >>> r.out.values.tolist(), r.out.start, r.observables["dac_clipped"]
    ([-1.5, 0.5, 0.5], 3, 1)
    >>> TxDac("dac", tb).process(Chunk(np.array([0.123]), 0, tb, "samples", "V"), None).out.values.tolist()
    [0.123]
    """

    name: str
    timebase: TimeBase
    n_bits: float | None = None
    full_scale_v: float | None = None
    views = frozenset({"linear", "process"})
    noise_dependent = True
    KNOBS = (Knob("n_bits", "value", "bits"), Knob("full_scale_v", "value", "V"))
    observables = frozenset({"dac_clipped"})
    input_kinds = frozenset({"samples"})
    output_kind = "samples"
    through_observables = {"dac_clipped": 0}
    noise: tuple = field(init=False)
    quantizer: object = field(init=False, repr=False)

    def __post_init__(self):
        if self.n_bits is not None and self.full_scale_v is None:
            raise ValueError(f"{self.name}: a DAC needs its full scale full_scale_v (+-volts at the FFE output)")
        self.quantizer = None if self.n_bits is None else adc_new(self.n_bits, self.full_scale_v)
        f_b = 1 / self.timebase.ui_s
        self.noise = () if self.quantizer is None else (NoiseSource.voltage(
            f"{self.name}.quantization", f_hz=[0.0, f_b / 2], psd_v2_per_hz=[self.quantization_v2 / (f_b / 2)] * 2),)

    @property
    def quantization_v2(self) -> float:
        """Variance of the quantization error, LSB^2 / 12 (0 when bypassed)."""
        return 0.0 if self.quantizer is None else self.quantizer.lsb_v**2 / 12

    def convert(self, values) -> AdcChunk:
        """The converted values and which of them saturated (stateless, so any chunk cutting gives one result)."""
        if self.quantizer is None:
            return AdcChunk(values, np.zeros(np.shape(values), dtype=bool))
        x = np.asarray(values, dtype=float)
        tie = _DAC_TIE * self.quantizer.lsb_v
        return AdcChunk(adc_quantize(self.quantizer, x + tie).y, np.abs(x) > self.full_scale_v + tie)

    def stages(self) -> tuple:
        return (Source("quantization", declares=self.noise),                   # the linear view's; the code quantizes
                Decision("convert", self.forward, acts="quantize"), self.curve_stage())

    def _linear(self, f_hz) -> LinearView:
        f_hz = np.asarray(f_hz, dtype=float)
        return LinearView(f_hz=f_hz, h=np.ones(f_hz.shape, dtype=complex), noise=self.noise,
                          note="linearized DAC: uniform quantization noise LSB^2/12, valid without saturation")

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        return None

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "samples":
            raise ValueError(f"{self.name} takes a samples chunk, one value per UI")
        if self.quantizer is None:
            return ProcessResult(out=chunk, state=state, consumed=chunk.n, observables={"dac_clipped": 0})
        q = self.convert(chunk.values)
        return ProcessResult(out=Chunk(q.y, chunk.start, chunk.timebase, "samples", chunk.unit), state=state,
                             consumed=chunk.n, observables={"dac_clipped": int(np.count_nonzero(q.clipped))})


class TxDspOutput(NamedTuple):
    """What a transmitter's DSP makes of some symbols, one value per UI, in V: the levels, the FFE's output, the memoryless DPD's
    and the drive (after the DAC), before the Tx noise (:meth:`PamTransmitter.transmit_dsp`)."""

    levels_v: np.ndarray
    ffe_v: np.ndarray
    dpd_v: np.ndarray
    drive_v: np.ndarray


@dataclass
class PamTransmitter(Block):
    """PAM transmitter on the engine grid: the reference transmitter, assembled from the transmit DSP's blocks.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    n_levels : int, default 4
        The blocks of its lane whose levels act (a driver of symbols, a clock recovery, an enabled precoder or decoder) hold the same:
        :func:`~linkelf.system.config.configure` refuses a lane whose blocks disagree.
    amplitude_v : float, default 1
        Peak level A_v (levels ``amplitude_v * pam_levels(n_levels)``, or ``amplitude_v`` times the level table).
    ffe_taps : array_like, default (1,)
        Tx FFE, ``y[k] = sum_i c[i] a[k - i]``; the cursor tap ``n_pre`` delays the data by n_pre UI. With ``ffe`` given it is
        that block's (its linear part for a 2D LUT), and is set there.
    edge : EdgeFilter, optional
        Transition model (:func:`~linkelf.core.signal.sources.stimulus.edge_filter`); default ideal hold.
    snr_tx_db : float, optional
        Tx noise: white Gaussian per symbol with variance ``amplitude_v^2 10^(-snr/10)``
        (``snr_tx_reference="peak"``: Eq. (93A-30), which has h(0) squared and no sigma_X^2, and 178A
        since D1.3 #511, sheet parameter ``S_tn_w_AM = 0``) or ``amplitude_v^2 sigma_X^2 10^(-snr/10)``
        (``"signal"``, sheet parameter ``S_tn_w_AM = 1``), added after the FFE (SNR_TX, the SNDR); see
        :func:`~linkelf.core.noise.devices.tx_noise_rms_v`. ``inf`` keeps the stream (and so every other
        seeded stream) but adds nothing.
    snr_tx_reference : {"peak", "signal"}, default "peak"
    noise_rms_v : float, optional
        Tx noise given directly as its RMS per symbol (white per symbol, held for the UI, added after
        the FFE), e.g. from a noise declaration at the transmitter's output
        (:func:`linkelf.blocks.noise.place_noise`); it replaces the level ``snr_tx_db`` would give.
        0 keeps the stream and adds nothing.
    jitter_rj_ui, jitter_dd_ui : float, default 0
        Tx jitter per symbol: random (Gaussian rms) and dual-Dirac (+-dd), in UI (the standard's sigma_RJ
        and A_DD with ``jitter_mode="pulse"``): the lumped level of the jitter, the specification's view. Its mechanisms are the
        other level (``jitter_extra``, ``jitter_sources``); both are supported and every level given is applied, so a dual-Dirac here
        beside the mechanisms it lumps warns (Warns; :mod:`linkelf.core.noise.jitter`, "Two levels of jitter").
    jitter_mode : {"pulse", "edge"}, default "pulse"
        How the jitter moves the held waveform, each UI by its own offset (:func:`~linkelf.core.signal.sources.stimulus.jittered_hold_new`).
        ``"pulse"``: each symbol's whole one-UI pulse moves, so neighbouring pulses overlap or leave a gap (the standard's model, IEEE
        Std 802.3 Equation (93A-28): the voltage error at a sampling instant is about minus the sum of each symbol's level times its
        offset times the pulse's slope); a crossing between two symbols moves by about the mean of their offsets. ``"edge"``: each
        transition moves by the offset of the symbol after it, a two-level waveform with jittered edges (a driver's), so an isolated bit
        is shortened or lengthened by its two edges and nothing moves between equal symbols; a crossing moves by its own offset. The
        statistical engine takes the mode as the block holds it: the walk moves each symbol's pulse in ``"pulse"`` mode
        (:func:`~linkelf.engines.statistical.walk.moves_pulses`) and takes ``"edge"`` by the pulse's slope; the pattern path moves the
        symbols in either.
    jitter_point : {"output", "symbol"}, default "output"
        ``"output"``: the jitter moves each UI of the FFE output (a driver's edges). ``"symbol"``: it
        moves each symbol's whole FFE pulse, the hold before the FFE (the standard's model, whose h_J is
        the slope of the pulse with Tx FFE). Equal without Tx FFE.
    max_offset_ui : float, default 0.5
        Offsets are clipped to +-this; the waveform is delayed by ceil(max_offset_ui M) samples when
        there is jitter. Larger than 1 UI is allowed for slow jitter (jitter-tolerance tones).
    jitter_extra : tuple, default ()
        More clock jitter, as declared (:mod:`linkelf.core.noise.jitter`): :class:`DutyCycle`,
        :class:`BoundedJitter`, :class:`PeriodicJitter` (several tones), realized by
        :func:`~linkelf.core.noise.streams.jitter_new` with the RJ and DD: the jitter by its mechanisms. A frequency offset belongs to
        the receiver's clock (the same relative drift), not here. Beside a ``jitter_dd_ui`` not 0, any of these that holds jitter
        warns (Warns).
    ddj_ui : tuple, default ()
        Optional driver DDJ model (:func:`~linkelf.core.signal.sources.stimulus.tx_ddj_new`): each edge moves by
        sign(x_k) sum_i c_i x_(k-i) UI, x the normalized transitions of what the driver sees: the per-UI
        FFE output, after the DAC and before the Tx noise, over its peak (``amplitude_v *
        sum(abs(ffe_taps))``, as the DAC converts that value), so x stays in [-1, 1]. Off by default:
        data-dependent jitter arises from the channel in the time domain; this adds only a driver's own.
        Refused with ``jitter_point="symbol"`` and more than one FFE tap: there the FFE acts on the
        jittered hold, so there is no per-UI FFE output to read.
    dac : TxDac, optional
        The DAC between the FFE and the hold, before the Tx noise. A bypassed one (``n_bits=None``) gives
        the same bits as none. Refused like ``ddj_ui`` with ``jitter_point="symbol"`` and more than one
        FFE tap, with or without jitter.
    floating_banks : tuple of (int, int), default ()
        Banks of ``ffe_taps`` far from the others, each ``(start, length)`` with ``start`` an index into
        ``ffe_taps`` (:func:`~linkelf.core.signal.dsp.taps.tap_mask`). Given, they are used as they are; not given,
        there are none, and nothing selects them. ``ffe_taps`` stays the flat line and must be
        zero outside the fixed part and the banks.
    n_fixed : int, optional
        Length of the fixed part of ``ffe_taps``. None: everything before the first bank.
    levels : array_like, optional
        The level table, normalized to the peak (:class:`~linkelf.blocks.tx_dsp.PamMapper`,
        :func:`~linkelf.core.signal.dsp.mapper.level_table`, :func:`~linkelf.core.signal.dsp.mapper.levels_from_curve`). None:
        equally spaced, today's levels to the last bit.
    ffe : TxFfe, optional
        The Tx FFE as a block (:class:`~linkelf.blocks.tx_dsp.TxFfe`): form ``"taps"``, form ``"2d_lut"`` (the DPD FFE) or bypassed.
        None: form ``"taps"`` from ``ffe_taps``, ``floating_banks`` and ``n_fixed``. Given, those three are its own: set them there.
    dpd : MemorylessDpd, optional
        The memoryless DPD (1D LUT) between the FFE and the DAC (:class:`~linkelf.blocks.tx_dsp.MemorylessDpd`).
    jitter_sources : tuple, default ()
        Shaped phase noise of the transmitter's clock: timing :class:`~linkelf.core.types.NoiseSource` values (UI^2/Hz, the one-sided
        PSD from 0 to f_baud / 2, or a distribution), such as a Tx PLL's profile
        (:meth:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile.timing_source`), realized at one value per UI on top of the RJ
        and DD (:func:`~linkelf.core.noise.streams.jitter_new`), each on its own stream, as a sampler's are.
    precoder : TxPrecoder, optional
        The lane's 1/(1+D) mod M precoder on the symbols, before the level table (:class:`~linkelf.blocks.tx_dsp.TxPrecoder`,
        P802.3dj D3.3 176.7.1.2). None, or one not enabled: no precoding, today's numbers to the last bit. Enabled, it takes a
        ``"symbols"`` chunk only (levels given as samples carry no symbols to precode).
    disabled : bool, default False
        The transmitter disabled, as the transmit disable functions and the QUIET mode turn it off (IEEE Std 802.3-2022 93.7.6 and
        93.7.7; IEEE Std 802.3ck-2022 162.8.2, 162.8.6 and 162.8.7; P802.3dj D3.3 179.8.6 and 179.8.7): it drives a constant
        level, 0 V, with no transitions and no Tx noise or quantization of its own, and declares no noise. Its chunks are taken
        and consumed as when enabled and its delay is the same, so a run lines up with the enabled one. A transmitter that leaks
        when off is a model of its own (:func:`linkelf.system.tx_voltage.transmitter_disabled` takes one). False: the transmitter
        as before, to the last bit.

    Warns
    -----
    JitterDoubleCountWarning
        When built with a dual-Dirac at the lumped level (``jitter_dd_ui`` not 0) and, in ``jitter_extra``, sources a dual-Dirac
        lumps (a duty-cycle distortion, a bounded jitter, periodic tones), naming the block, its A_DD and those sources: the lumped
        term may already hold them, and both are applied. Keep one level.
        A warning only: nothing is refused and nothing applied changes. The sinusoid of a jitter tolerance test
        (:func:`~linkelf.system.rx_jitter_tolerance.case_transmitter`, :func:`~linkelf.engines.timedomain.jtol.sj_runner`) is the
        test's applied stress and does not warn.

    Notes
    -----
    Process input: a ``"symbols"`` chunk (symbol indices) or a ``"samples"`` chunk (levels, one per
    UI, used as given; with a 2D LUT each must be one of the levels). Output: a ``"waveform"`` chunk starting at sample
    ``chunk.start * M``. With a working DAC, observable ``"dac_clipped"``: the saturated UIs of the chunk.

    The transmit DSP: its blocks are ``mapper`` (built from ``n_levels``, ``amplitude_v`` and ``levels``) and
    ``tx_ffe`` (``ffe``, or one built from ``ffe_taps``), then ``dpd`` and ``dac``. A 2D LUT or a memoryless DPD acts on the per-UI
    output, so, like the DAC, it is refused with ``jitter_point="symbol"`` and jitter. With a DPD its curve, and with a 2D LUT that is
    not a linear FFE its table, are among the stages, so the statistical engine takes the link by its patterns; the linear view is
    then that of the FFE's linear part.

    **The hold's delay.** With jitter (any of ``jitter_rj_ui``, ``jitter_dd_ui``, ``jitter_extra``, ``ddj_ui`` or
    ``jitter_sources``) the jittered hold delays the whole waveform by :attr:`delay_samples`, ceil(``max_offset_ui`` M) samples, so
    that no offset moves a symbol before its UI: with the default ``max_offset_ui`` of 0.5, half a UI, 8 samples at 16 per UI.
    Without jitter the delay is 0. A sampler's phase counts from the transmitter's start, so a sampler placed on the link with the
    jitter off takes its samples half a UI early once it is on. Both engines take the delay as the block states it (the walk's
    sampling instant subtracts it), so a phase searched with the jitter on stays right; a phase searched with it off is moved by
    :attr:`delay_samples` of the jittered transmitter. The system's builders (the reference links of
    :mod:`linkelf.system`) place their samplers from the transmitter they build, its delay included. A link built by hand places
    its sampler itself: add ``delay_samples`` to a phase found with the jitter off. Turning the jitter on or off through
    :meth:`Link.with_settings <linkelf.blocks.link.Link.with_settings>` (or :func:`~linkelf.system.config.at_settings`) while the
    sampler keeps its phase is warned of there. The delay itself stays as it is: moving it would move every
    recorded result with transmitter jitter.
    """

    name: str
    timebase: TimeBase
    n_levels: int = 4
    amplitude_v: float = 1.0
    ffe_taps: tuple = (1.0,)
    edge: EdgeFilter | None = None
    snr_tx_db: float | None = None
    snr_tx_reference: str = "peak"
    noise_rms_v: float | None = None
    jitter_rj_ui: float = 0.0
    jitter_dd_ui: float = 0.0
    jitter_mode: str = "pulse"
    jitter_point: str = "output"
    max_offset_ui: float = 0.5
    jitter_extra: tuple = ()
    ddj_ui: tuple = ()
    dac: TxDac | None = None
    floating_banks: tuple = ()
    n_fixed: int | None = None
    levels: tuple | None = None
    ffe: TxFfe | None = None
    dpd: MemorylessDpd | None = None
    jitter_sources: tuple = ()
    precoder: TxPrecoder | None = None
    disabled: bool = False
    views = frozenset({"linear", "process"})
    noise_dependent = False
    KNOBS = (Knob("ffe_taps", "taps"), Knob("floating_banks", "index"), Knob("amplitude_v", "value", "V"),
             Knob("snr_tx_db", "value", "dB"), Knob("noise_rms_v", "value", "V"),
             Knob("jitter_rj_ui", "value", "UI"), Knob("jitter_dd_ui", "value", "UI"), Knob("levels", "value"),
             Knob("ffe", "block"), Knob("dpd", "block"), Knob("precoder", "block"))
    observables = frozenset({"dac_clipped"})
    input_kinds = frozenset({"symbols", "samples"})
    noise: tuple = field(init=False)
    tap_mask: np.ndarray | None = field(init=False, repr=False)
    mapper: PamMapper = field(init=False, repr=False)
    tx_ffe: TxFfe = field(init=False, repr=False)

    def __post_init__(self):
        if self.jitter_point not in ("output", "symbol"):
            raise ValueError('jitter_point must be "output" or "symbol"')
        if self.ffe is not None:
            self._take_ffe()
        self.jitter_extra = tuple(self.jitter_extra)
        _warn_two_levels(self)                                     # the two levels of jitter: a warning only
        self.ddj_ui = tuple(float(c) for c in np.atleast_1d(self.ddj_ui)) if np.size(self.ddj_ui) else ()
        if any(isinstance(lv, NS.FrequencyOffset) for lv in self.jitter_extra):
            raise ValueError(f"{self.name}: give a frequency offset to the receiver's sampler (the relative drift "
                             "of the two clocks); a transmitter's hold cannot drift without bound")
        if any(isinstance(lv, NS.SpreadSpectrum) for lv in self.jitter_extra):
            raise ValueError(f"{self.name}: give spread spectrum to the receiver's sampler (the relative drift of the "
                             "two clocks); its phase swings by many UI, beyond a transmitter's hold")
        NS.jitter_keywords(self.jitter_extra)                      # checks the levels
        self.jitter_sources = tuple(self.jitter_sources)
        for src in self.jitter_sources:
            if src.quantity != "timing":
                raise ValueError(f"{self.name}: {src.source_id} is {src.quantity}; jitter sources are timing sources")
        self.ffe_taps = np.atleast_1d(np.asarray(self.ffe_taps, dtype=float)).ravel()
        self.floating_banks, self.tap_mask = check_banks(self.ffe_taps, self.floating_banks, self.n_fixed, what=self.name)
        self.mapper = PamMapper(f"{self.name}.mapper", self.timebase, int(self.n_levels), self.amplitude_v, levels=self.levels)
        if self.levels is not None:
            self.levels = self.mapper.levels
        self.tx_ffe = self.ffe if self.ffe is not None else TxFfe(f"{self.name}.ffe", self.timebase, taps=self.ffe_taps,
                                                                    floating_banks=self.floating_banks, n_fixed=self.n_fixed)
        self._check_dsp()
        if self.ddj_ui and self._ffe_on_waveform:
            raise ValueError(f"{self.name}: ddj_ui reads the per-UI FFE output, and with jitter_point='symbol' and "
                             f"{self.ffe_taps.size} FFE taps there is none (the FFE acts on the jittered hold); use "
                             "jitter_point='output'")
        if self.dac is not None and self.dac.timebase != self.timebase:
            raise ValueError(f"{self.name}: its DAC is built for {self.dac.timebase}, the transmitter for {self.timebase}")
        if self.dac_on and self.jitter_point == "symbol" and self.ffe_taps.size > 1:
            raise ValueError(f"{self.name}: a DAC converts the per-UI FFE output, and with jitter_point='symbol' and "
                             f"{self.ffe_taps.size} FFE taps there is none (the FFE acts on the jittered hold); use "
                             "jitter_point='output'")
        if self.edge is None:
            self.edge = edge_filter()
        f_b = 1 / self.timebase.ui_s
        f = np.linspace(0, f_b * self.timebase.samples_per_ui / 2, 257)
        held = 2 / f_b * np.sinc(f / f_b) ** 2 * np.abs(self._edge_response(f)) ** 2     # a white per-UI value of unit variance
        srcs = []
        if self.has_tx_noise:
            srcs.append(NoiseSource.voltage(f"{self.name}.tx_noise", f_hz=f, psd_v2_per_hz=self.tx_noise_rms_v**2 * held))
        if self.dac_on:
            srcs.append(NoiseSource.voltage(f"{self.dac.name}.quantization", f_hz=f,
                                            psd_v2_per_hz=self.dac.quantization_v2 * held))
        if self.jitter_rj_ui:
            srcs.append(NoiseSource.timing(f"{self.name}.rj", f_hz=[0.0, f_b / 2],
                                           psd_ui2_per_hz=[2 * self.jitter_rj_ui**2 / f_b] * 2))
        if self.jitter_dd_ui:
            srcs.append(NoiseSource.timing(f"{self.name}.dd", x_ui=[-self.jitter_dd_ui, self.jitter_dd_ui],
                                           p=[0.5, 0.5]))
        srcs += _extra_jitter_sources(self.name, self.jitter_extra)
        self.noise = tuple(srcs) + self.jitter_sources
        if self.disabled:                                       # off: a constant level, nothing of its own (the docstring)
            self.noise = ()

    def _take_ffe(self) -> None:
        """The FFE given as a block: ``ffe_taps``, ``floating_banks`` and ``n_fixed`` become its own, and given ones must agree."""
        f = self.ffe
        if not isinstance(f, TxFfe):
            raise ValueError(f"{self.name}: ffe is a TxFfe block, not {type(f).__name__}")
        if f.timebase != self.timebase:
            raise ValueError(f"{self.name}: its Tx FFE is built for {f.timebase}, the transmitter for {self.timebase}")
        taps = np.asarray(f.linear_taps, dtype=float)
        own = not (f.is_lut or f.bypass)
        banks, n_fixed = (tuple(f.floating_banks), f.n_fixed) if own else ((), None)
        given = np.atleast_1d(np.asarray(self.ffe_taps, dtype=float)).ravel()
        if not (np.array_equal(given, [1.0]) or np.array_equal(given, taps)) or \
                (self.floating_banks and tuple(self.floating_banks) != banks) or (self.n_fixed is not None and self.n_fixed != n_fixed):
            raise ValueError(f"{self.name}: the Tx FFE is the block ffe, so its taps and banks are set there, not in ffe_taps or "
                             "floating_banks")
        self.ffe_taps, self.floating_banks, self.n_fixed = taps, banks, n_fixed

    def _check_dsp(self) -> None:
        if self.dpd is not None:
            if not isinstance(self.dpd, MemorylessDpd):
                raise ValueError(f"{self.name}: dpd is a MemorylessDpd block, not {type(self.dpd).__name__}")
            if self.dpd.timebase != self.timebase:
                raise ValueError(f"{self.name}: its memoryless DPD is built for {self.dpd.timebase}, the transmitter for {self.timebase}")
        if (self.tx_ffe.is_lut or self.dpd_on) and self.jitter_point == "symbol" and self.has_jitter:
            raise ValueError(f"{self.name}: a 2D LUT or a memoryless DPD acts on the per-UI FFE output, and with jitter_point='symbol' "
                             "and jitter there is none (the FFE acts on the jittered hold); use jitter_point='output'")
        if self.tx_ffe.is_lut and self.tx_ffe.table.n_levels != int(self.n_levels):
            raise ValueError(f"{self.name}: its 2D LUT is over {self.tx_ffe.table.n_levels} levels, the transmitter has {self.n_levels}")
        if self.precoder is not None:
            if not isinstance(self.precoder, TxPrecoder):
                raise ValueError(f"{self.name}: precoder is a TxPrecoder block, not {type(self.precoder).__name__}")
            if self.precoder.timebase != self.timebase:
                raise ValueError(f"{self.name}: its precoder is built for {self.precoder.timebase}, the transmitter for {self.timebase}")
            if self.precoder.n_levels != int(self.n_levels):
                raise ValueError(f"{self.name}: its precoder is mod {self.precoder.n_levels}, the transmitter has {self.n_levels} levels")

    def with_settings(self, **values) -> "PamTransmitter":
        """As :meth:`Block.with_settings <linkelf.blocks.base.Block.with_settings>`; a new ``ffe`` brings its own taps and banks."""
        if "ffe" in values and self.ffe is not None and not {"ffe_taps", "floating_banks"} & set(values):
            base = dataclasses.replace(self, ffe=None, ffe_taps=(1.0,), floating_banks=(), n_fixed=None)
            return Block.with_settings(base, **values)
        return super().with_settings(**values)

    @property
    def dpd_on(self) -> bool:
        """Whether a memoryless DPD acts (none, or a bypassed one: False)."""
        return self.dpd is not None and not self.dpd.bypass

    @property
    def precodes(self) -> bool:
        """Whether its symbols are precoded: a precoder enabled and not bypassed (P802.3dj D3.3 176.7.1.2)."""
        return self.precoder is not None and self.precoder.precodes

    @property
    def dsp_is_linear(self) -> bool:
        """Whether its transmit DSP is a linear FFE: no DPD acting and the Tx FFE linear (the level table aside)."""
        return not self.dpd_on and self.tx_ffe.is_linear

    @property
    def level_table(self) -> np.ndarray:
        """The normalized levels its mapper uses."""
        return self.mapper.table

    @property
    def equal_levels(self) -> bool:
        """Whether its levels are today's, equally spaced from -A_v to A_v."""
        return self.levels is None or is_equal_spacing(self.mapper.table, int(self.n_levels))

    def small_signal(self, swing: float) -> "PamTransmitter":
        """The transmitter at a small swing, for a small-signal response: its amplitude times ``swing``, no DAC, and a 2D LUT
        replaced by its linear part, since its entries do not scale. Its level table and memoryless DPD stay."""
        if self.tx_ffe.is_lut:
            ffe = TxFfe(f"{self.name}.ffe", self.timebase, taps=tuple(self.ffe_taps))
            return dataclasses.replace(self, amplitude_v=float(self.amplitude_v) * swing, dac=None, ffe=ffe, ffe_taps=(1.0,),
                                       floating_banks=(), n_fixed=None)
        return dataclasses.replace(self, amplitude_v=float(self.amplitude_v) * swing, dac=None)

    def transmit_dsp(self, symbols) -> TxDspOutput:
        """Its DSP on some symbols from rest, with no noise: the levels, the FFE's and the memoryless DPD's outputs, and the drive
        after the DAC, one per UI (what an adapter of its tables reads). A precoder that is enabled precodes them first, from rest."""
        symbols = np.asarray(symbols, dtype=np.int64)
        if self.precodes:
            symbols = self.precoder.run(symbols, 0)[0]
        levels = self.mapper.levels_of(symbols)
        y, _ = self.tx_ffe.run(levels, symbols, self.tx_ffe.new_state())
        d = self.dpd.table(y) if self.dpd_on else y
        drive = self.dac.convert(d).y if self.dac_on else d
        return TxDspOutput(levels, y, d, drive)

    @property
    def has_jitter(self) -> bool:
        return bool(self.jitter_rj_ui or self.jitter_dd_ui or self.jitter_extra or self.ddj_ui or self.jitter_sources)

    def quiet(self) -> "PamTransmitter":
        """The same transmitter with no Tx noise and no random jitter. Its driver's data-dependent jitter (``ddj_ui``) is a function
        of the data, so it stays. Without jitter its hold is not delayed (:attr:`delay_samples`), so its waveform comes that much
        earlier."""
        if not (self.has_tx_noise or self.jitter_rj_ui or self.jitter_dd_ui or self.jitter_extra or self.jitter_sources):
            return self
        return dataclasses.replace(self, snr_tx_db=None, noise_rms_v=None, jitter_rj_ui=0.0, jitter_dd_ui=0.0, jitter_extra=(),
                                   jitter_sources=())

    @property
    def has_tx_noise(self) -> bool:
        """Whether the transmitter keeps a Tx-noise stream (``snr_tx_db`` or ``noise_rms_v`` given)."""
        return self.snr_tx_db is not None or self.noise_rms_v is not None

    @property
    def dac_on(self) -> bool:
        """Whether a DAC converts the per-UI output (no DAC, or a bypassed one: False)."""
        return self.dac is not None and self.dac.quantizer is not None

    @property
    def tx_noise_rms_v(self) -> float:
        """RMS of the Tx noise per symbol (0 without ``snr_tx_db`` or ``noise_rms_v``)."""
        if self.noise_rms_v is not None:
            return float(self.noise_rms_v)
        if self.snr_tx_db is None:
            return 0.0
        return tx_noise_rms_v(self.amplitude_v, self.snr_tx_db, self.n_levels, self.snr_tx_reference)

    @property
    def _ffe_on_waveform(self) -> bool:
        return self.has_jitter and self.jitter_point == "symbol" and self.ffe_taps.size > 1

    @property
    def _output_peak_v(self) -> float:
        """Largest magnitude of the per-UI output, before the Tx noise: what normalizes the DDJ's transitions."""
        if self.tx_ffe.is_lut or self.dpd_on or not self.equal_levels:
            return self._dsp_peak_v()
        peak = float(abs(self.amplitude_v) * np.abs(self.ffe_taps).sum())
        return float(np.max(np.abs(self.dac.convert([-peak, peak]).y))) if self.dac_on else peak

    def _dsp_peak_v(self) -> float:
        """The DSP's largest output after the DAC, over every output its FFE can give: the taps' extremes, or every 2D LUT entry."""
        if self.tx_ffe.is_lut:
            y = self.tx_ffe.table.values.ravel()
        else:
            lev = self.mapper.levels_v
            y = np.array([np.sum(np.where(self.ffe_taps >= 0, lev[-1], lev[0]) * self.ffe_taps),
                          np.sum(np.where(self.ffe_taps >= 0, lev[0], lev[-1]) * self.ffe_taps)])
        d = self.dpd.table(y) if self.dpd_on else y
        peak = float(np.max(np.abs(d)))
        return float(np.max(np.abs(self.dac.convert([-peak, peak]).y))) if self.dac_on else peak

    @property
    def delay_samples(self) -> int:
        """Delay of the jittered hold: ceil(``max_offset_ui`` M) samples with jitter, 0 without (class notes, "The hold's delay").

        With the default ``max_offset_ui`` of 0.5 it is half a UI, 8 samples at 16 per UI: a sampler placed on the link with the
        jitter off takes its samples half a UI early once the jitter is on, unless its phase adds this.
        """
        return int(np.ceil(self.max_offset_ui * self.timebase.samples_per_ui)) if self.has_jitter else 0

    def _edge_response(self, f_hz):
        n = np.arange(self.edge.taps.size)
        return np.exp(-2j * np.pi * np.asarray(f_hz)[:, None] * n[None, :] * self.timebase.dt_s) @ self.edge.taps

    def symbol_response(self) -> np.ndarray:
        """The waveform of one symbol of level 1 (no noise, no jitter): FFE, hold, edge, delay."""
        m = self.timebase.samples_per_ui
        up = np.zeros((self.ffe_taps.size - 1) * m + 1)
        up[::m] = self.ffe_taps
        h = np.r_[np.zeros(self.delay_samples), np.convolve(np.convolve(up, np.ones(m)), self.edge.taps)]
        return np.zeros_like(h) if self.disabled else h

    # linear view
    def stages(self) -> tuple:
        voltage = tuple(n for n in self.noise if n.quantity == "voltage")
        timing = tuple(n for n in self.noise if n.quantity == "timing")
        dsp = ()                                                                         # declared; the filter's code runs them
        if self.tx_ffe.is_lut:
            dsp += (Filter("dpd ffe", form=self.tx_ffe.table),)
        if self.dpd_on:
            dsp += (dataclasses.replace(self.dpd.curve(), forward=None),)
        pre = (Source("precoder", what="symbols"),) if self.precodes else ()                 # run by the filter's code too
        return (*pre, Source("symbols", what="symbols"), Source("tx noise", declares=voltage),    # all drawn by the code
                Source("tx jitter", what="jitter", declares=timing),                     # of the next stage
                *dsp, Filter("ffe and edge", self.forward, h=self._h), self.curve_stage())

    def _linear(self, f_hz) -> LinearView:
        f_hz = np.asarray(f_hz, dtype=float)
        h_t = self.symbol_response()
        n = np.arange(h_t.size)
        h = np.exp(-2j * np.pi * f_hz[:, None] * n[None, :] * self.timebase.dt_s) @ h_t
        return LinearView(f_hz=f_hz, h=h, noise=self.noise,
                          note="per-symbol response: input is one level per UI at the symbol rate")

    # process view
    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        if timebase != self.timebase:
            raise ValueError(f"{self.name}: built for {self.timebase}, run uses {timebase}")
        m = timebase.samples_per_ui
        n_ffe = (self.ffe_taps.size - 1) * (m if self._ffe_on_waveform else 1)
        state = {"ffe": self.tx_ffe.new_state() if self.tx_ffe.is_lut else np.zeros(n_ffe), "edge": np.zeros(self.edge.taps.size - 1)}
        state["noise"] = white_noise_new(self.tx_noise_rms_v, rng) if self.has_tx_noise else None
        state["noise_delay"] = np.zeros(self.delay_samples)
        if self.precodes:
            state["precoder"] = self.precoder.init_state(timebase, rng)
        if self.has_jitter:
            state["hold"] = jittered_hold_new(timebase.samples_per_ui, self.max_offset_ui, self.jitter_mode)
            state["jitter"] = jitter_new(1 / timebase.ui_s, rng, rj_rms_ui=self.jitter_rj_ui, dd_ui=self.jitter_dd_ui,
                                         sources=self.jitter_sources, **NS.jitter_keywords(self.jitter_extra))
            state["ddj"] = tx_ddj_new(self.ddj_ui) if self.ddj_ui else None
        return state

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if self.disabled:
            return self._forward_disabled(chunk, state)
        symbols = None
        if chunk.kind == "symbols":
            symbols = np.asarray(chunk.values, dtype=np.int64)
            if self.precodes:
                state = {**state}
                symbols, state["precoder"] = self.precoder.run(symbols, state["precoder"])
            levels = self.mapper.levels_of(symbols)
        elif chunk.kind == "samples":
            if self.precodes:
                raise ValueError(f"{self.name}: its precoder precodes symbols, and a samples chunk holds levels: give it symbols")
            levels = np.asarray(chunk.values, dtype=float)
            if self.tx_ffe.is_lut:
                symbols = level_indices(levels, self.mapper.levels_v)
        else:
            raise ValueError(f"{self.name} takes a symbols or samples chunk, not {chunk.kind}")
        st = dict(state)
        m = self.timebase.samples_per_ui
        observables = {}
        noise = None
        fir = fir_stream if self.tap_mask is None else fir_sparse
        if st["noise"] is not None:
            st["noise"], noise = noise_read(st["noise"], levels.size)
        if self.has_jitter:
            st["jitter"], tau = noise_read(st["jitter"], levels.size)
        if self._ffe_on_waveform:
            # COM's model: each symbol's whole FFE pulse moves; the FFE acts on the jittered hold
            tau = np.clip(tau, -self.max_offset_ui, self.max_offset_ui)
            held, st["hold"] = jittered_hold_chunk(st["hold"], levels, tau)
            ffe = fir(self.ffe_taps, held, step=m, state=st["ffe"])
            held, st["ffe"] = ffe.y, ffe.state
            if noise is not None:                       # Tx noise after the FFE, not jittered, same delay
                noise_w = np.r_[st["noise_delay"], hold_upsample(noise, m)]
                held, st["noise_delay"] = held + noise_w[: held.size], noise_w[held.size:]
        else:
            y, st["ffe"] = self.tx_ffe.run(levels, symbols, st["ffe"])
            if self.dpd_on:
                y = self.dpd.table(y)
            if self.dac_on:
                q = self.dac.convert(y)
                y = q.y
                observables["dac_clipped"] = int(np.count_nonzero(q.clipped))
            if self.has_jitter:
                if st["ddj"] is not None:               # from what the driver sees, before the Tx noise
                    peak = self._output_peak_v
                    ddj = tx_ddj_chunk(st["ddj"], y / peak if peak else y)
                    st["ddj"], tau = ddj.state, tau + ddj.tau_ui
                tau = np.clip(tau, -self.max_offset_ui, self.max_offset_ui)
            if noise is not None:
                y = y + noise
            if self.has_jitter:
                held, st["hold"] = jittered_hold_chunk(st["hold"], y, tau)
            else:
                held = hold_upsample(y, m)
        if self.edge.taps.size > 1:
            wave, st["edge"] = lfilter(self.edge.taps, [1.0], held, zi=st["edge"])
        else:
            wave = self.edge.taps[0] * held
        out = Chunk(values=wave, start=chunk.start * m, timebase=self.timebase, kind="waveform", unit="V")
        return ProcessResult(out=out, state=st, consumed=chunk.n, observables=observables)

    def _forward_disabled(self, chunk: Chunk, state) -> ProcessResult:
        """The disabled transmitter: a constant 0 V for the chunk's UIs, its state as it was (nothing of its own is drawn)."""
        if chunk.kind not in ("symbols", "samples"):
            raise ValueError(f"{self.name} takes a symbols or samples chunk, not {chunk.kind}")
        m = self.timebase.samples_per_ui
        out = Chunk(values=np.zeros(chunk.n * m), start=chunk.start * m, timebase=self.timebase, kind="waveform", unit="V")
        return ProcessResult(out=out, state=state, consumed=chunk.n, observables={"dac_clipped": 0} if self.dac_on else {})
