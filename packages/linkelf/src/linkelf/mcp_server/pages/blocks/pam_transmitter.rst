PamTransmitter
==============

:class:`~linkelf.blocks.transmitter.PamTransmitter` is in ``linkelf.blocks.transmitter``.

What it models
--------------

The transmitter of a link on the engine grid: PAM symbols in, a waveform out. It is the first block of the
through path, and of each aggressor path.

It is the reference transmitter, assembled from the transmit DSP's blocks: the level table, a
:doc:`PamMapper <pam_mapper>` built from ``n_levels``, ``amplitude_v`` and ``levels``; the Tx FFE, a :doc:`TxFfe <tx_ffe>` (``ffe``,
or one built from ``ffe_taps``), whose form is ``"taps"`` or the DPD FFE's ``"2d_lut"``; an optional :doc:`memoryless DPD
<memoryless_dpd>` (``dpd``); an optional :doc:`DAC <tx_dac>`. With none of them given it is today's transmitter, to the last bit.

Signal order inside the block: symbols to levels, Tx FFE in the symbol domain, an optional memoryless DPD, an optional
:doc:`DAC <tx_dac>`, Tx noise, the hold of one UI (with Tx jitter if there is any, and delayed by half a UI with or without it),
the edge filter. An optional driver DDJ reads the per-UI output after the DAC and before the Tx noise. With
``jitter_point="symbol"`` and more than one FFE tap the order changes: levels, jittered hold, FFE on the waveform grid, Tx noise,
edge filter. In pulse mode that is the jitter model of Eq. (93A-28), in which each symbol's whole FFE pulse moves.

Model and equations
-------------------

Levels, with :math:`s_k` the symbol and :math:`L` = ``n_levels``:

.. math::

   a_k = A_v \, \mathrm{pam\_levels}(L)[s_k], \qquad \text{equally spaced from } -A_v \text{ to } A_v.

Tx FFE, IEEE 802.3 Eq. (93A-21) written in the symbol domain:

.. math::

   y_k = \sum_i c_i \, a_{k-i}.

The block takes any taps. The rule of 93A.1.4.2 that sets the cursor tap from the others, and its minimum, belong
to the search, not to the block.

**Floating banks**: ``ffe_taps`` is one flat line, and ``floating_banks`` and ``n_fixed`` say which of its taps may be
non-zero, as on :doc:`SymbolFFE <symbol_ffe>`, by the same :func:`~linkelf.core.signal.dsp.taps.tap_mask`. The standard has no banks on the Tx FFE, so
this is a design parameter with no reference in the standard. Given, they are used as they are; not given, there are none. A bank
is a sparse FIR (:func:`~linkelf.core.signal.dsp.taps.fir_sparse`) and changes nothing else in the order above: a far tap of :math:`-r` is the
pre-emphasis of a reflection :math:`r` at that distance, as if the levels had been filtered by hand.

The hold is the pulse of Eq. (93A-23), :math:`X(f) = A_t T_b \, \mathrm{sinc}(f T_b)`. The edge filter is an FIR of
unit DC gain (:func:`~linkelf.core.signal.sources.stimulus.edge_filter`): none, a linear ramp, the Gaussian of Eq. (93A-46),
or the exponential settling of one time constant, a converter's or a driver's output node,

.. math::

   H_t(f) = \exp\!\left(-2 \left(\frac{\pi f T_r}{1.6832}\right)^2\right),

whose step rises from 20 % to 80 % in :math:`T_r`.

Tx noise is white per symbol and held for the UI, added after the FFE, with variance

.. math::

   \sigma^2 = A_v^2 \, 10^{-\mathrm{SNR_{TX}}/10} \quad (\text{"peak"}), \qquad
   \sigma^2 = A_v^2 \, \sigma_X^2 \, 10^{-\mathrm{SNR_{TX}}/10} \quad (\text{"signal"}),

with :math:`\sigma_X^2 = (L^2 - 1) / (3 (L - 1)^2)`, Eq. (93A-29). Eq. (93A-30) defines the noise at the slicer from
the cursor alone. This block places it at the Tx output, as the draft Annex 178A does, so it passes the whole
pulse.

Tx jitter gives each UI an offset :math:`\tau_k` in UI: Gaussian ``jitter_rj_ui``, dual-Dirac ``jitter_dd_ui``, the
levels of ``jitter_extra`` and the spectra of ``jitter_sources`` (:func:`~linkelf.core.noise.streams.jitter_new`), clipped to
``max_offset_ui``.
``jitter_mode="edge"``, the default, moves the transition into UI k by :math:`\tau_k`, as a driver on a jittered
clock does. ``"pulse"`` moves symbol k's one-UI pulse by :math:`\tau_k`, the model behind Eq. (93A-28) and (93A-32): the
standard's per-symbol model of the jitter's voltage noise, not a transmitter's, which a sheet's reference link, a clause's pattern
generator and the NRZ reference design state so that their figures stay the standard's.

**What each mode is on the edges.** In ``"edge"`` mode :math:`\tau_k` is the time error of the transition into UI k, so a jitter
measured on the output's edges (J_RMS, J3u, an even-odd jitter) returns what was given. In ``"pulse"`` mode a crossing between
symbols of levels :math:`a_{k-1}` and :math:`a_k` moves by

.. math::

   \frac{a_k \tau_k - a_{k-1} \tau_{k-1}}{a_k - a_{k-1}},

the mean of the two offsets only for a symmetric transition (NRZ, and PAM4's 0-3 and 1-2). A white random jitter of :math:`\sigma`
then reads 0.707 :math:`\sigma` on NRZ edges and 0.71 to 1.58 :math:`\sigma` on PAM4 by transition; an even-odd offset moves no
symmetric edge and twice its value on a transition between an outer PAM4 level and its neighbour. Pulse mode passes an edge's
jitter at frequency f by :math:`|\cos(\pi f / f_b)|`, so the two modes are the same waveform for jitter slow against the symbol
rate (a low-frequency sinusoid, a shaped spectrum) and differ most for a white per-UI jitter. Pulse mode is the model of the
standard's voltage-noise term; jitter defined on edges, a :class:`~linkelf.core.noise.jitter.DutyCycle` or a driver's ``ddj_ui``,
is described by edge mode, and a time-domain run with a pulse-mode transmitter given one warns, as the transmitter
characterization does for any jitter read on a pulse-mode transmitter's edges.

**Offsets beyond the limit, and between samples.** An offset beyond ``max_offset_ui`` is clipped there: the observable
``"jitter_clipped"`` counts the UIs clipped in a chunk and a time-domain run warns once with their number and fraction (a Gaussian of
0.25 UI RMS loses 4.6 % of its offsets at the default 0.5 UI). An offset that falls between two samples is placed by a
linear blend of the two whole-sample shifts, so the jitter's noise is coarse at few samples per UI: a run with jitter under 32 samples
per UI warns with an estimate of the error on its own link, and every run with jitter notes it in its provenance (:mod:`linkelf.core.analysis.sampling`).

The driver DDJ adds
:math:`\mathrm{sign}(x_k) \sum_i c_i x_{k-i}`, with :math:`x_j` the normalized transition into UI j
(:func:`~linkelf.core.signal.sources.stimulus.tx_ddj_new`). The output is delayed by :math:`\lceil` ``max_offset_ui`` M
:math:`\rceil` samples, with jitter or without (:attr:`~linkelf.blocks.transmitter.PamTransmitter.delay_samples`).

**Two levels of jitter.** ``jitter_rj_ui`` and ``jitter_dd_ui`` are the lumped level, the standard's sigma_RJ and A_DD; ``jitter_extra``
and ``jitter_sources`` are the mechanisms. Both are supported and every level the block holds is applied, so a ``jitter_dd_ui`` beside a
duty-cycle distortion, the skew of interleaved lanes, a bounded jitter or periodic tones, which a dual-Dirac lumps, warns when the
block is built: a
:class:`~linkelf.blocks.transmitter.JitterDoubleCountWarning` naming the block, its A_DD and those sources (:doc:`/guide/objects`, "Jitter at two levels"). Nothing is refused and nothing applied changes. A jitter tolerance test's sinusoid
beside the transmitter's own A_DD is the test's applied stress, and the builders that add it do not warn.

**The hold's delay.** The hold delays the whole waveform by :math:`\lceil` ``max_offset_ui`` M :math:`\rceil` samples so that no
offset moves a symbol before its UI: with the default ``max_offset_ui`` of 0.5, half a UI, 16 samples at 32 per UI. The delay is
the same with jitter or without, so turning a transmitter's jitter on or off moves no sampler's instant: a phase
searched with the jitter off stays right with it on. A sampler's phase counts from the transmitter's start, and both engines take
the delay as the block states it (the walk's sampling instant subtracts it). The system's builders (the reference links of
:mod:`linkelf.system`, :func:`~linkelf.system.build.build_link` of a design profile among them) place their samplers from the
transmitter they build, its delay included. A sampler placed by hand, its ``phase_samples`` given and the block put on a link with
:meth:`~linkelf.blocks.link.Link.chain` or :meth:`~linkelf.blocks.link.Link.replace`, which place nothing, must include this half-UI
hold: add :attr:`~linkelf.blocks.transmitter.PamTransmitter.delay_samples` to the phase, or read the phase from
:meth:`~linkelf.blocks.transmitter.PamTransmitter.symbol_response`, which holds the delay; a phase stated for an undelayed hold
samples half a UI early, with the jitter on or off. ``max_offset_ui``
is a parameter, not a setting,
so no setting moves it.

Equations 93A-21, 93A-23, 93A-28 to 93A-30, 93A-32 and 93A-46 were read against the text of Annex 93A.
Annex 178A is a draft and is not available to check against.

Knobs
-----

.. block-knobs: PamTransmitter

.. list-table::
   :header-rows: 1
   :widths: 16 8 14 22 40

   * - Field
     - Unit
     - Default
     - Range
     - Meaning
   * - ``name``
     - —
     - required
     - unique in the link
     - Block name. Names seed the random streams.
   * - ``timebase``
     - —
     - required
     - :class:`~linkelf.core.types.TimeBase`
     - The engine grid. A run on another grid is refused.
   * - ``n_levels``
     - —
     - ``4``
     - tests use 2 and 4
     - PAM levels L. Every block of its lane that holds levels has the same. :func:`~linkelf.system.config.configure` refuses a lane whose blocks disagree on it.
   * - ``amplitude_v``
     - V
     - ``1.0``
     - not checked
     - Peak level :math:`A_v`. A negative one negates the levels: the link inverts at the transmitter (or a modulator that
       inverts is put right); the receiver corrects an inverting link's polarity in every engine and says so, see
       :doc:`DecisionFeedback <decision_feedback>`.
   * - ``ffe_taps``
     - —
     - ``(1.0,)``
     - any real taps
     - Tx FFE. Tap ``n_pre`` as the cursor delays the data by ``n_pre`` UI.
   * - ``edge``
     - —
     - ``None``
     - :class:`~linkelf.core.signal.sources.stimulus.EdgeFilter`
     - Transition model. None becomes ``edge_filter()``, the ideal hold. The transmitter's own edge lives here:
       a port's ``edge`` is a sheet's reference link's, and a lane with both warns
       (:class:`~linkelf.blocks.analog.TxFrontEndDoubleCountWarning`), as an edge right before a driver that is its output stage.
   * - ``snr_tx_db``
     - dB
     - ``None``
     - ``inf`` keeps the stream and adds nothing
     - SNR_TX. None: no Tx noise stream.
   * - ``snr_tx_reference``
     - —
     - ``'peak'``
     - ``"peak"``, ``"signal"``
     - Reference of ``snr_tx_db``, see Noise.
   * - ``noise_rms_v``
     - V
     - ``None``
     - 0 keeps the stream and adds nothing
     - Tx noise as its RMS per symbol. It replaces the level of ``snr_tx_db``.
   * - ``jitter_rj_ui``
     - UI
     - ``0.0``
     - not checked
     - Random jitter, RMS.
   * - ``jitter_dd_ui``
     - UI
     - ``0.0``
     - not checked
     - Dual-Dirac jitter, plus or minus this value.
   * - ``jitter_mode``
     - —
     - ``'edge'``
     - ``"edge"``, ``"pulse"``
     - What an offset moves: ``"edge"`` the transition into its UI, as a driver on a jittered clock does (the default); ``"pulse"`` the symbol's whole pulse, the standard's per-symbol model. Checked when the block has jitter.
   * - ``jitter_point``
     - —
     - ``'output'``
     - ``"output"``, ``"symbol"``
     - ``"output"``: each UI of the FFE output. ``"symbol"``: each symbol's whole FFE pulse, the model of Eq. (93A-28).
       The two are equal without Tx FFE.
   * - ``max_offset_ui``
     - UI
     - ``0.5``
     - finite, not negative; above 1 allowed
     - Clip of the offsets, and the hold's delay, with jitter or without. ``observables["jitter_clipped"]`` counts
       the clipped UIs.
   * - ``jitter_extra``
     - —
     - ``()``
     - :class:`~linkelf.core.noise.jitter.DutyCycle`, :class:`~linkelf.core.noise.jitter.LaneSkew`,
       :class:`~linkelf.core.noise.jitter.BoundedJitter`, :class:`~linkelf.core.noise.jitter.PeriodicJitter`
     - More clock jitter. The skew of an interleaved DAC's lanes is here, as a ``LaneSkew``. A
       :class:`~linkelf.core.noise.jitter.FrequencyOffset` or
       :class:`~linkelf.core.noise.jitter.SpreadSpectrum` is refused: it belongs to the receiver's clock.
   * - ``ddj_ui``
     - UI
     - ``()``
     - refused with ``jitter_point="symbol"`` and more than one FFE tap
     - Coefficients :math:`c_1 \dots c_N` of the driver DDJ.
   * - ``dac``
     - —
     - ``None``
     - :class:`~linkelf.blocks.transmitter.TxDac` on the same grid; refused like ``ddj_ui``
     - The DAC between the FFE and the hold, with its part's level errors and its lanes' offsets and gains.
   * - ``floating_banks``
     - UI
     - ``()``
     - sorted on input, no overlap, inside ``ffe_taps``
     - Banks of taps, each ``(start, length)``, ``start`` an index into ``ffe_taps``. None: no banks, and nothing selects them.
   * - ``n_fixed``
     - UI
     - ``None``
     - 0 to the first bank's start
     - Length of the fixed part of ``ffe_taps``. None: everything before the first bank, or every tap with no banks.
   * - ``levels``
     - —
     - ``None``
     - ``n_levels`` increasing levels, normalized to the peak
     - The level table (:doc:`PamMapper <pam_mapper>`). None: equally spaced, today's.
   * - ``ffe``
     - —
     - ``None``
     - :doc:`TxFfe <tx_ffe>` on the same grid
     - The Tx FFE as a block: taps, the DPD FFE's 2D LUT, or bypassed. Given, ``ffe_taps``, ``floating_banks`` and ``n_fixed`` are its
       own (a 2D LUT's linear part), set there; a 2D LUT is refused with ``jitter_point="symbol"`` and jitter.
   * - ``dpd``
     - —
     - ``None``
     - :doc:`MemorylessDpd <memoryless_dpd>` on the same grid
     - The memoryless DPD (1D LUT) between the FFE and the DAC; refused like a 2D LUT.
   * - ``jitter_sources``
     - —
     - ``()``
     - timing :class:`~linkelf.core.types.NoiseSource`
     - Shaped phase noise of the transmitter's clock, such as a Tx PLL's profile
       (:meth:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile.timing_source`): a one-sided PSD from 0 to :math:`f_b / 2`, or
       a distribution, each on its own stream.
   * - ``precoder``
     - —
     - ``None``
     - :doc:`TxPrecoder <precoding>` on the same grid
     - The lane's 1/(1+D) mod 4 precoder on the symbols, before the level table (P802.3dj D3.3 176.7.1.2). None, or not enabled:
       today's numbers to the last bit. Enabled, it takes symbols only.
   * - ``disabled``
     - —
     - ``False``
     - bool
     - The transmitter disabled (IEEE Std 802.3-2022 93.7.6 and 93.7.7; 802.3ck-2022 162.8.2, 162.8.6 and 162.8.7; P802.3dj D3.3
       179.8.7): a constant 0 V, no Tx noise or quantization, nothing declared; chunks and delay as when enabled. False: today's
       numbers to the last bit (:func:`~linkelf.system.tx_voltage.transmitter_disabled`).
   * - ``noise``
     - —
     - derived
     - —
     - The sources it declares, see Noise.
   * - ``tap_mask``
     - —
     - derived
     - —
     - Which taps may be non-zero, None with no banks (:func:`~linkelf.core.signal.dsp.taps.tap_mask`).
   * - ``mapper``
     - —
     - derived
     - —
     - Its :doc:`PamMapper <pam_mapper>`, from ``n_levels``, ``amplitude_v`` and ``levels``.
   * - ``tx_ffe``
     - —
     - derived
     - —
     - Its :doc:`TxFfe <tx_ffe>`: ``ffe``, or one built from ``ffe_taps``.

Noise
-----

The block declares its sources in ``noise`` and realizes them itself in the process view. Names and units:

- ``<name>.tx_noise``: voltage, with ``snr_tx_db`` or ``noise_rms_v`` given. One-sided PSD
  :math:`\sigma^2 \, (2 / f_b) \, \mathrm{sinc}^2(f / f_b) \, |E(f)|^2`, with E the edge filter.
- ``<dac name>.quantization``: voltage, with a working DAC, the same shape at LSB²/12 and, with ``errors``, the level errors'
  variance.
- ``<name>.rj``: timing, white to :math:`f_b / 2`.
- ``<name>.dd``: timing, a distribution at plus and minus ``jitter_dd_ui``.
- ``<name>.dcd``, ``<name>.skew``, ``<name>.buj``, ``<name>.pj``: timing, one per entry of ``jitter_extra``, numbered from the
  second of a kind on.
- each entry of ``jitter_sources``, under its own ``source_id``: shaped phase noise, realized by
  :func:`~linkelf.core.noise.streams.jitter_new` at one value per UI, and added to the rest in variance.

:func:`~linkelf.blocks.noise.place_noise` treats the block as two nodes. A per-UI voltage declaration at
``Node(tx, "output")`` sets ``noise_rms_v`` and clears ``snr_tx_db``. Timing declarations at
``Node(tx, "clock")`` set the jitter fields. ``snr_tx_db=inf`` and ``noise_rms_v=0`` keep the block's noise stream
and add nothing, so a run with the noise switched off keeps the seeded streams of a run with it on.

``snr_tx_reference`` defaults to ``"peak"``, as :func:`~linkelf.core.noise.devices.tx_noise_rms_v` does: Eq. (93A-30) has
:math:`h^{(0)}(t_s)^2` and no :math:`\sigma_X^2`. Eq. (93A-30) was read against the standard's text. ``"signal"`` is sheet parameter
``S_tn_w_AM = 1``, which multiplies by :math:`\sigma_X^2`.

Engine views
------------

**Time-domain engine (process view).** Input: a ``"symbols"`` chunk (indices) or a ``"samples"`` chunk (levels, one
per UI, used as given). Output: a ``"waveform"`` chunk in V from sample ``chunk.start * M``. Observables:
``"dac_clipped"`` with a working DAC, and ``"jitter_clipped"`` with jitter, the UIs whose offset was clipped at ``max_offset_ui``.

**Statistical engine, on a sheet.** A sheet's link reaches the engine as the sheet's setup, which :func:`~linkelf.system.lower.lower`
makes from the link. A setting the mapping table (:mod:`linkelf.system.table`) binds to a sheet's parameter is read
from the block: ``n_levels`` as ``L``, ``amplitude_v`` as ``A_v`` (an aggressor's as ``A_fe`` or ``A_ne``). The FFE's taps are the
search's own. Every other setting is compared with the transmitter the sheet's reference link holds, and one that differs is refused,
naming the block, the setting and both values; the noise and jitter that :func:`~linkelf.system.config.configure`'s noise placement
set from the profile's declared noise are the profile's and are not compared. The last column says what the engine does
with each setting on a sheet and on a link, and names the sheet's parameter that plays the same role.

**Statistical engine, on a link.** Amplitude, FFE, hold and edge shape the pulse. ``noise_rms_v`` and ``snr_tx_db`` join the per-UI output after the FFE, the DPD and the DAC, as in the time domain, so they go through the pulse with no FFE at the cursor's phase. ``jitter_rj_ui`` and ``jitter_dd_ui`` go, in pulse mode, through its slope; in edge mode through the transmitter's own kernel, the step response at each edge, the random offsets by their correlation and the bounded ones by their exact law per edge, with the error ratio read given the symbols (the notes of :mod:`~linkelf.engines.statistical.walk`, "A transmitter's jitter"), and under a sequence detector through the slope, which a walk warns of (:class:`~linkelf.engines.statistical.walk.EdgeJitterSlopeWarning`). Each spectrum of ``jitter_sources`` is integrated from 0 to :math:`f_b / 2` through a clock recovery's error transfer :math:`|1 - H|^2` (unity with none) and adds to the random jitter, and each tone of ``jitter_extra`` adds :math:`|1 - H(f)| A` to the dual-Dirac amplitude (:func:`~linkelf.engines.statistical.walk.clock_jitter`), its peak; the error ratio reads the largest such tone by its arcsine law over its phase, in pulse mode through the moved pulses and in edge mode through the kernel. DDJ and a working DAC are not on a pulse, so a walk warns. In edge mode a duty-cycle distortion and a bounded jitter of ``jitter_extra`` are taken by the kernel's exact law per edge. Where the hold moves each symbol's pulse (``jitter_mode="pulse"``, the symbol point or one tap) a duty-cycle distortion and a bounded jitter of ``jitter_extra`` are taken by the moved pulses (:func:`~linkelf.core.analysis.jitter_to_voltage.moved_pulse_eyes`), each symbol's pulse read where its offset puts it, a duty-cycle distortion's two UIs as two eyes whose mixture, their mean error ratio, is the figure; a pulse-mode link's bit error ratio (:func:`~linkelf.system.link_analysis.walk_ber`) reads the dual-Dirac that way too, COM keeping the annex's term, and a bang-bang clock recovery's curve moves the symbols' pulses at its edges. Elsewhere the other extra levels warn. A link whose curves are not linear is refused, and the time domain moves each symbol, or each transition, by its own offset as ``jitter_mode`` says.

**Linear view.** The DTFT of :meth:`~linkelf.blocks.transmitter.PamTransmitter.symbol_response`: FFE, hold, edge and the hold's delay, per unit
level, with the noise sources above. No engine calls it today; tests do.

**Two-port view.** None. To give the output an impedance, follow it with a :class:`~linkelf.blocks.network.TxPort`.

.. list-table::
   :header-rows: 1
   :widths: 22 30 24 24

   * - Setting
     - ``process``
     - ``linear()``
     - Statistical engine
   * - ``n_levels``
     - Level grid.
     - Not in h.
     - Read from the block as ``L``.
   * - ``amplitude_v``
     - Scales the levels.
     - Not in h: h is per unit level.
     - Read from the block as ``A_v`` (an aggressor's as ``A_fe``, ``A_ne``).
   * - ``ffe_taps``
     - FFE, or FFE on the jittered hold.
     - In h.
     - The search's own, over ``c(i)``.
   * - ``edge``
     - Edge FIR.
     - In h and in the noise shape.
     - On a link, shapes the pulse. On a sheet, refused when it is not the reference's ideal hold: the sheet's ``T_r`` is on the
       channel's Tx die.
   * - ``snr_tx_db``, ``snr_tx_reference``
     - Level of the noise stream.
     - Source ``<name>.tx_noise``.
     - On a link, the noise through the pulse at the cursor's phase. On a sheet, refused when given (the run takes its own
       ``SNR_TX``, ``S_tn_w_AM``); ``snr_tx_reference`` does nothing with no SNR.
   * - ``noise_rms_v``
     - Level of the noise stream.
     - Source ``<name>.tx_noise``.
     - On a link, as ``snr_tx_db``. On a sheet, refused when given (the run takes its own ``SNR_TX``, a noise referred to the
       pulse's peak, not volts per symbol).
   * - ``jitter_rj_ui``, ``jitter_dd_ui``
     - Moves pulses or edges.
     - Timing sources, delay in h.
     - On a link, in edge mode through the transmitter's kernel, the step at each edge; in pulse mode through the
       slope of the pulse. On a sheet, refused when given: the run takes its own ``sigma_RJ`` and ``A_DD``, one jitter at the
       sampling instant, not a clock's of the link.
   * - ``jitter_mode``, ``jitter_point``
     - Choose what moves.
     - No effect.
     - On a link, taken as the block holds them: edge mode through the transmitter's kernel at either point, pulse mode by the
       pulse's slope and the moved pulses; under a sequence detector the slope term, warned. On a sheet, nothing
       with no jitter; with jitter, refused beside it.
   * - ``max_offset_ui``
     - Clip and delay.
     - Delay in h, with jitter or without.
     - On a link, no counterpart: the walk does not clip the jitter. On a sheet, nothing with no jitter; with jitter, refused
       beside it.
   * - ``jitter_extra``
     - Adds to the offsets.
     - Timing sources.
     - On a link: tones through :math:`|1 - H|` into ``A_DD`` at their peak, the error ratio reading the largest by its arcsine
       law; a duty-cycle distortion and a bounded jitter by the kernel's exact law in edge mode, by the
       moved pulses where the hold moves each symbol (``jitter_mode="pulse"`` with the symbol point or one tap), its
       two UIs as two eyes, the figure their mean error ratio; otherwise a warning. A ``LaneSkew`` of M lanes exactly: each lane's
       symbols by their own pulse, the figure the mean over the lanes' phases. On a sheet, refused when given.
   * - ``jitter_sources``
     - Adds to the offsets, each source on its own stream.
     - Timing sources.
     - On a link: each spectrum through :math:`|1 - H|^2` into ``sigma_RJ``. On a sheet, refused when given.
   * - ``ddj_ui``
     - Adds to the offsets.
     - Delay in h only.
     - On a link, not on a pulse: the walk warns. On a sheet, refused when given (only a time-domain run reads it).
   * - ``dac``
     - Quantizes the per-UI output.
     - Quantization source; h times the lanes' mean gain.
     - On a link, its quantization noise with the Tx noise, and a warning that its steps are not on a pulse; its lanes' gains and
       offsets exactly, the figure the mean over the lanes' phases (:doc:`tx_dac`). On a sheet, one that converts is refused; a through
       is not.
   * - ``floating_banks``, ``n_fixed``
     - A sparse FFE; refused taps in a gap.
     - No effect: the taps are in h.
     - On a link, the taps as they are. On a sheet, refused when given, as the Tx FFE's (``ffe.floating_banks``, ``ffe.n_fixed``):
       the standard has no banks on the Tx FFE.
   * - ``levels``
     - Maps the symbols.
     - None (h is per unit of level).
     - On a link: the interference over the table's levels, the figure side by side. On a sheet, refused: the run's levels are
       equally spaced, with its own ``R_LM``.
   * - ``ffe``, ``dpd``
     - Run the 2D LUT, the 1D LUT.
     - The FFE's linear part.
     - On a link: a DPD, or a 2D LUT that is not linear, is a curve that is not linear, so the link is refused and runs in the time
       domain. On a sheet, a DPD that acts, or a 2D LUT that is not linear, is refused; the Tx FFE's other settings
       are compared (``ffe.<field>``).
   * - ``precoder``
     - Precodes the symbols before their levels.
     - None (precoded random symbols are as random).
     - On a link: taken as off when enabled, with a warning: the margin exact, error ratios at the detector, no decoded
       one. On a sheet, taken as off with the same warning: a sheet's parameters hold no precoding.
   * - ``disabled``
     - A constant 0 V, nothing drawn.
     - h zero, no sources.
     - On a link: no signal (a disabled transmitter is measured by :func:`~linkelf.system.tx_voltage.run_tx_voltage_check`). On a
       sheet, refused (only a time-domain run reads it).

Loop and modes
--------------

Its Tx FFE's taps and banks are given, by hand or by an optimization engine: Tx FFE training over the link is not built, and
closed-loop mode refuses a route with a setting other than timing, gain, taps or setting. Its memoryless DPD and its DPD FFE's
table are set by a :doc:`DpdAdaptation <dpd_adaptation>` between runs, or Fixed, through the routes ``"dpd"`` and ``"ffe"``.

Relation to the standard
------------------------

The standard has no time-domain transmitter. The same quantities appear as sheet parameters ``L``, ``A_v``, ``A_fe``, ``A_ne``,
``c(-4)`` to ``c(1)``, ``T_r``, ``SNR_TX``, ``S_tn_w_AM``, ``sigma_RJ``, ``A_DD``, and in the standard as the transmitter equalizer of
93A.1.4.2, the amplitudes of 93A.1.5, the noise and jitter of 93A.1.6, and the edge filter of Eq. (93A-46), which this block follows.
``R_LM`` is the level table's default with a mismatch (:doc:`PamMapper <pam_mapper>`, ``rlm``); :doc:`TxDriver <tx_driver>` has one
too. No standard defines a level table, a memoryless DPD or a DPD FFE.

Verification switches (``chan-ht-one-pass``, ``noise-sndr-ref-whole-ui``, ``noise-jitter-wrap-row``). All are on the
same quantities on the statistical side, not on this block.

Validation
----------

Unit tests:

- 29 tests: levels, FFE, hold, edges, jittered hold.
- 29 tests: duty cycle, bounded, periodic, DDJ, frequency offset.
- 26 tests: the DAC inside the transmitter.
- 60 tests: chunk-size independence, linear view against the
  process view's impulse response.
- Tests: the hold's delay, half a UI with jitter or without, so a
  settings change that turns the jitter on or off moves nothing under a sampler.
- Tests: edge mode the default, the standard's per-symbol term
  stated where a figure is the standard's, and the hold's delay with jitter or without.

Saved results:

- 26 of 26 cases. Gaussian edge against Eq. (93A-46), largest
  error 2.5e-9 up to :math:`f_b` (limit 1e-8). Step 20-80 % time against :math:`T_r`, 3.1e-5 relative. Pulse-mode
  jitter variance against Eq. (93A-28), 0.66 % to 1.05 % off (limits 3 % and 6 %).
- 19 of 19 cases. Time interval error of each transition
  against the clock's offset, 3.6e-12 UI. DDJ with an FFE against a hand calculation, 1.1e-12 UI.
- gate 1, noiseless stream against the statistical engine's
  operators, 2.4e-14 of the peak at worst, on 13 cases. Physical mode: Tx noise RMS at the slicer over the
  statistical value is 1.005 to 1.007 on the 9 cases the statistical engine evaluates with the Annex 178A
  spectra, and 1.10 to 1.82 on the 4 it evaluates with Eq. (93A-30), which counts the cursor only.
- 19 of 19 cases. A tap of -r on a reflection r takes it out and leaves
  :math:`-r^2` at twice the distance, to 1e-12. It gives the samples of the same taps at the receiver, to 8.9e-16 V, and the waveform
  of levels filtered by hand.

Not modelled
------------

The block's docstring has no list of its own. From the code:

- level mismatch (it has ideal levels; :doc:`TxDriver <tx_driver>` moves them);
- output impedance and return loss, unless a :class:`~linkelf.blocks.network.TxPort` follows it;
- compression and other nonlinearity;
- a Tx PLL's jitter transfer: jitter is given per UI, not produced by a clock block;
- Tx FFE training over the link;
- the linear jitter of the statistical model, which adds the slope times the offset instead of moving the pulse;
- FFE tap resolution: the taps are ideal numbers.

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import PamTransmitter
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
>>> tx = PamTransmitter("tx", tb, amplitude_v=0.4, ffe_taps=(-0.1, 0.8, -0.1), snr_tx_db=33.0,
...                     snr_tx_reference="peak", jitter_rj_ui=0.01)
>>> state = tx.init_state(tb, np.random.default_rng(0))
>>> r = tx.process(Chunk(np.array([3, 0, 3, 1]), 0, tb, "symbols", ""), state)
>>> r.out.kind, r.out.n, r.out.unit, tx.delay_samples
('waveform', 64, 'V', 8)
>>> [s.source_id for s in tx.noise]
['tx.tx_noise', 'tx.rj']

A bank of one tap, 5 UI out, on a plain symbol: one sample per UI of the waveform, after the hold's delay.

>>> tx = PamTransmitter("tx", tb, n_levels=2, ffe_taps=(1.0, 0.0, 0.0, 0.0, 0.0, -0.25), floating_banks=((5, 1),), n_fixed=1)
>>> r = tx.process(Chunk(np.r_[1.0, np.zeros(6)], 0, tb, "samples", "V"), tx.init_state(tb, None))
>>> r.out.values[tx.delay_samples::16].round(12).tolist()
[1.0, 0.0, 0.0, 0.0, 0.0, -0.25, 0.0]

Gallery: :ref:`sphx_glr_auto_examples_td_plot_tx_waveform.py`, :ref:`sphx_glr_auto_examples_td_plot_tx_jitter.py`.
