TxDac
=====

:class:`~linkelf.blocks.transmitter.TxDac` is in ``linkelf.blocks.transmitter``.

What it models
--------------

The transmitter's DAC on one value per UI: saturation at plus and minus a full scale, and a uniform quantizer. The
transmit chain is digital FFE, DAC, driver. The FFE lives inside :doc:`PamTransmitter <pam_transmitter>`, so a
transmitter takes its DAC as ``PamTransmitter(dac=TxDac(...))`` and applies it between the FFE and the hold. On
its own it works on any ``"samples"`` chunk.

Model and equations
-------------------

With full scale F and N bits, as the ADC has them, and no clip backoff: a Tx DAC has no clip rule or clip
probability to set one for:

.. math::

   \mathrm{LSB} = \frac{2 F}{2^N - 1}.

Values beyond plus or minus F saturate. The quantizer is the ADC's
(:func:`~linkelf.core.signal.ams.adc.adc_quantize`) on its mid-rise grid: for integer N, :math:`2^N` levels with the outer
ones at plus and minus F and none at 0, so an exact 0 goes to +LSB / 2. A value within 1e-9 LSB of a code boundary
counts as on it and ties go up, because a digital FFE's output can sit exactly on a boundary and the rounding of
the sum must not choose the code.

``n_bits=None`` is a through: the output is the input itself, and nothing is drawn from any random stream.

**A part's static errors.** ``errors``, a :class:`~linkelf.core.signal.ams.converter.ConverterErrors`, gives the DAC what a real part
adds to the grid and keeps from sample to sample. With M interleaved lanes, UI k is converted by lane :math:`l = k \bmod M`, by the UI's
own index whatever the chunks, and the code c leaves as

.. math::

   y = g_l \, (v_c + e_{l,c} \, \mathrm{LSB}) + o_l,

with :math:`v_c` the grid's level, :math:`e_{l,c}` the level error in LSB (the INL of each of the :math:`2^N` levels, one row or one per
lane; a whole N only), and :math:`g_l`, :math:`o_l` the lane's gain and offset, at the output. They are given, or drawn as the part's
own: :func:`~linkelf.core.signal.ams.converter.drawn_lanes` from an RMS offset and gain, and
:func:`~linkelf.core.signal.ams.converter.unit_element_inl` from the mismatch s of its unit elements, whose mid-scale error has the
standard deviation :math:`s \sqrt{2^N - 1} / 2`. A drawn part is the same for the same seed, whatever the run's.

What they do to a sine of amplitude A at f: the offsets leave tones at the multiples of :math:`f_b / M` that hold their variance about
their mean, the gains images at :math:`\pm f + m f_b / M` that leave the SNDR :math:`\bar g^2 / \mathrm{var}(g)`, and the timing skew of
the lanes the SNDR :math:`1 / ((2 \pi f)^2 \, \mathrm{var}(\tau))`. :func:`~linkelf.core.analysis.converter_test.sine_test` and
:func:`~linkelf.core.analysis.converter_test.level_test` read them from the DAC's samples and levels.

**Its noise, aperture jitter and settling** are the transmitter's that holds it, each given once there:

- output noise: ``noise_rms_v``, white per UI, added after the DAC and held for the UI;
- the aperture jitter of its clock: ``jitter_rj_ui`` and ``jitter_sources``, which move the edges;
- the timing skew of its lanes: a :class:`~linkelf.core.noise.jitter.LaneSkew` in ``jitter_extra``, one offset per lane, the lanes' mean
  taken out;
- its output's settling: the transmitter's ``edge``, :func:`~linkelf.core.signal.sources.stimulus.edge_filter` with ``"exponential"`` for
  one time constant :math:`\tau` (``rise_time_s`` is :math:`\tau \ln 4`), which leaves :math:`e^{-T / \tau}` of each step at the end of
  its UI.

No standard defines a Tx DAC. The LSB formula is the one the proposed Annex 178A text gives for
the receiver's ADC.

Knobs
-----

.. block-knobs: TxDac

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
     - Block name.
   * - ``timebase``
     - —
     - required
     - :class:`~linkelf.core.types.TimeBase`
     - A transmitter refuses a DAC built for another grid.
   * - ``n_bits``
     - bits
     - ``None``
     - above 1, may be fractional
     - Bits N. None: a true bypass.
   * - ``full_scale_v``
     - V
     - ``None``
     - positive; required with ``n_bits``
     - Full scale F at the FFE output.
   * - ``errors``
     - —
     - ``None``
     - :class:`~linkelf.core.signal.ams.converter.ConverterErrors`; level errors need a whole ``n_bits``, one per level
     - The part's level errors and its lanes' offsets and gains. None, or a part with no error: the ideal DAC, to the bit.
   * - ``noise``
     - —
     - derived
     - —
     - The quantization source, empty when bypassed.
   * - ``quantizer``
     - —
     - derived
     - —
     - The :class:`~linkelf.core.signal.ams.adc.Adc` it uses, None when bypassed.

Noise
-----

It declares one voltage source, ``<name>.quantization``, flat from 0 to :math:`f_b / 2`, with total variance
LSB²/12, and with ``errors`` the level errors' variance about each lane's mean over the levels, through the lanes' gains
(:attr:`~linkelf.blocks.transmitter.TxDac.quantization_v2`). The source is the linear view's estimate. The process view draws
nothing: its error is the quantizer's own, a function of the input.

Inside a transmitter the same source is declared by the transmitter, shaped by the hold and the edge
filter. Tx noise joins after the DAC, so it is not quantized.

Engine views
------------

**Time-domain engine (process view).** On its own: a ``"samples"`` chunk in and out, observable ``"dac_clipped"``,
the number of saturated values. Inside a transmitter, ``convert`` runs on the FFE output and the transmitter
reports ``"dac_clipped"``. The engine sums it in ``values["dac"]``, as saturated UIs against UIs.

**Statistical engine, on a sheet.** A sheet's link reaches the engine as the sheet's setup, which :func:`~linkelf.system.lower.lower`
makes from the link, and a sheet's parameters hold no DAC: a transmitter whose DAC converts differs from the sheet's reference
transmitter, and a DAC on its own on the link is not a block of the sheet's, so :func:`~linkelf.system.lower.lower` refuses either,
naming it.

**Statistical engine, on a link.** A walk takes the DAC by its linear view: its quantization noise, LSB² / 12 per
symbol, added to the transmitter's Tx noise in variance, both joining the per-UI output after the Tx FFE and before the hold, so both
reach the decision through the pulse with no Tx FFE. Its warnings say so, and the steps themselves, an error fixed by each output of
the transmit DSP, are not on a pulse. Against the error a time-domain run makes, through a pulse the noise holds within about 12 %
where the transmit DSP gives the DAC some fifty distinct outputs or more (53 from PAM4 through a Tx FFE of three unequal taps, 299
through five); with fewer (NRZ, PAM4 with no Tx FFE or with equal side taps, 28) the error is a fixed one per output, anywhere from
0 (each on a step) to about 1.5 times LSB² / 12, and the walk warns, naming the count. Clipping is not on a pulse either: the walk warns when the transmit
DSP's outputs reach past the full scale. The time domain runs the block itself, steps and clipping included.

A part's lanes make the link periodic in M UIs, and the walk reads it so: each lane's symbols by their own pulse, every tap of the Tx
FFE through the lane of the UI it leaves in, and the lanes' offsets as a shift at the decision, the PDF and the error ratio the mean over
the phases. A level error is a fixed error of its level, not a noise: the walk takes its variance beside LSB² / 12 and its mean as the
lane's offset, and warns that the pattern, which outputs meet which error, is not held. A walk judged by sides (a level table or set
thresholds), on a sequence detector or with a sheet's parameters refuses a link whose lanes differ; the time domain runs it.

**Linear view.** A through (h = 1, with ``errors`` the lanes' mean gain) with the quantization source, valid while the input does
not saturate. A walk takes the
source (above); no engine calls the view itself, tests do.

**Two-port view.** None.

.. list-table::
   :header-rows: 1
   :widths: 22 30 24 24

   * - Setting
     - ``process``
     - ``linear()``
     - Statistical engine
   * - ``n_bits``
     - Sets the LSB, or bypasses.
     - Level of the source.
     - On a sheet, a DAC that converts is refused, a transmitter's or one on its own; ``n_bits=None``, a through, is not. On a link,
       a walk takes the quantization noise the linear view declares, LSB² / 12 per symbol, with the Tx noise, and warns that the
       steps are not on a pulse (and when the transmit DSP gives the DAC fewer than fifty values).
   * - ``full_scale_v``
     - Saturation and LSB.
     - Level of the source.
     - As ``n_bits``: on a sheet refused with a DAC that converts; on a link, the LSB of the noise a walk takes, and a warning when
       the transmit DSP's outputs reach past it (the clipping is not on a pulse).
   * - ``errors``
     - Each level's error, then the lane's gain and offset, by the UI's index.
     - The lanes' mean gain; the level errors' variance in the source.
     - On a sheet, refused as a DAC that converts is. On a link, the lanes' gains and offsets exactly, the level errors by their variance
       and their mean, with a warning.

Loop and modes
--------------

No loop drives it.

Relation to the standard
------------------------

The standard defines no Tx DAC. The quantizer function is shared with :doc:`AdcQuantizer <adc_quantizer>`, whose LSB is the proposed
Annex 178A text's, which applies it only at the receiver.

Validation
----------

Unit tests:

- 26 tests: LSB and saturation known answers, the shared quantizer, rounding of
  the input does not choose the code, chunk-size independence, a bypassed DAC gives the same bits as none, its place
  between the FFE and the hold, the DDJ reads the output after it.
- Tests: the part's errors against closed forms (an ideal sine's 6.02 N + 1.76 dB, the offsets' tones, the
  gains' images, a drawn part's mid-scale error over 3,000 parts), off to the bit, chunks, the spec, refusals, the settling.
- Tests: the lanes' pulses in the walk against the transmitter's own waveform, sample by sample,
  and the walk's error ratio against the time domain's count.
- 60 tests: the block contract, with and without a DAC.

The quantizer itself has them, in
27 of 27 cases.

Not modelled
------------

From the docstring: glitches, a settling that depends on the step's size, tap resolution (the FFE taps are ideal numbers, and
only the sum of the taps goes through the DAC), output impedance. A lane's own bandwidth is not modelled either: the settling is one for
every lane.

Also: a conversion rate other than one value per UI, a clock of its own (it has no jitter; the transmitter's
jitter acts after it), the mid-tread grid (the ADC has one, this block does not take ``mode``), and any
quantization error model beyond the flat source in the linear view.

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import PamTransmitter, TxDac
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
>>> dac = TxDac("dac", tb, n_bits=2, full_scale_v=1.5)
>>> r = dac.process(Chunk(np.array([-2.0, 0.2, 0.99]), 3, tb, "samples", "V"), None)
>>> r.out.values.tolist(), r.out.start, r.observables["dac_clipped"]
([-1.5, 0.5, 0.5], 3, 1)
>>> tx = PamTransmitter("tx", tb, ffe_taps=(-0.1, 0.8, -0.1), dac=TxDac("dac", tb, n_bits=6, full_scale_v=1.0))
>>> tx.dac_on, [s.source_id for s in tx.noise]
(True, ['dac.quantization'])

A drawn part of four lanes, its gains spread by 1 %, read with a coherent sine: the SNDR is the mean gain squared over the gains'
variance.

>>> from linkelf.core.analysis.converter_test import sine_test
>>> from linkelf.core.signal.ams.converter import drawn_lanes
>>> part = drawn_lanes(4, gain_rms=0.01, seed=1)
>>> x = np.sin(2 * np.pi * 127 * np.arange(4096) / 4096)
>>> y = TxDac("dac", tb, errors=part).process(Chunk(x, 0, tb, "samples", "V"), None).out.values
>>> want = 10 * np.log10(np.mean(part.gains) ** 2 / np.var(part.gains))
>>> bool(abs(sine_test(y, 127).sndr_db - want) < 1e-9)
True
