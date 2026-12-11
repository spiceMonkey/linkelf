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
LSB²/12 (:attr:`~linkelf.blocks.transmitter.TxDac.quantization_v2`). The source is the linear view's estimate. The process view draws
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
DSP's outputs reach past the full scale. The pattern path runs the block itself, steps and clipping included.

**Linear view.** A through (h = 1) with the quantization source, valid while the input does not saturate. A walk takes the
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
- 60 tests: the block contract, with and without a DAC.

The quantizer itself has them, in
27 of 27 cases.

Not modelled
------------

From the docstring: INL and DNL, glitches, finite settling, tap resolution (the FFE taps are ideal numbers, and
only the sum of the taps goes through the DAC), output impedance.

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
