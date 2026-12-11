AdcQuantizer
============

:class:`~linkelf.blocks.receiver.AdcQuantizer` is in ``linkelf.blocks.receiver``.

What it models
--------------

The receiver's ADC on the sampler output: a full scale, saturation at a clip level at or below it, and a uniform quantizer of
noise-equivalent bits, placed before the Rx FFE. A :doc:`Vga <vga>` in front of it sets how large the signal is at that range.

Model and equations
-------------------

With :math:`N_{qb}` = ``n_bits``, the full scale F = ``full_scale_v`` and a backoff b = ``clip_backoff_db``, the two settings are
independent: F sets the range and the LSB, and the clip level CL sets where the input saturates:

.. math::

   \mathrm{LSB} = \frac{2 F}{2^{N_{qb}} - 1}, \qquad CL = F \, 10^{-b / 20} \le F.

Inputs beyond plus or minus CL saturate, and the saturated value is then quantized, so the output stops in the code that holds
CL. By default b = 0 and CL = F. :math:`N_{qb}` need not be an integer. ``"mid-rise"``, the default, has levels at
:math:`(k + 1/2)` LSB and none at 0; for integer :math:`N_{qb}` that is :math:`2^{N_{qb}}` levels with the outer ones at plus
and minus F. ``"mid-tread"`` has levels at k LSB within plus and minus F. Ties go up. Without saturation the error lies in
plus or minus LSB / 2, with variance LSB²/12.

With a backoff the codes above CL go unused: the quantization noise stays that of F while the signal stops at CL. That is the
cost of keeping the converter's rails off the signal.

These are the proposed Annex 178A's 178A-X1, X2 and X8, from the attachment to comment #243 on P802.3dj D2.0 (a public
task-force document), where CL is one number and b = 0. That text is a draft and defines the noise,
not a circuit. It is not available to check against, so it was not read against a licensed copy. The backoff is LinkElf's own
setting, not in that text.

``full_scale_v`` is a voltage at this block's input. Behind a VGA of realized gain g, the same ADC seen from the VGA's input
has full scale ``full_scale_v`` / g and clip level CL / g. Give the volts of the circuit, or a level from a rule
(:func:`~linkelf.core.analysis.clipping.adc_clip_level`).

Knobs
-----

.. block-knobs: AdcQuantizer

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
     - The engine grid.
   * - ``n_bits``
     - bits
     - required
     - above 1, may be fractional; None is a through
     - Noise-equivalent bits :math:`N_{qb}`.
   * - ``full_scale_v``
     - V
     - ``None``
     - positive; required with ``n_bits``; no default range
     - Full scale F at this block's input: the range and the LSB.
   * - ``clip_backoff_db``
     - dB
     - ``0.0``
     - at least 0
     - Where the input saturates: at F :math:`10^{-b/20}`. 0 is at the full scale, where the proposed text's range and clip level are one number.
   * - ``mode``
     - —
     - ``'mid-rise'``
     - ``"mid-rise"``, ``"mid-tread"``
     - Level grid.
   * - ``noise``
     - —
     - derived
     - —
     - The quantization source, empty for a through.
   * - ``adc``
     - —
     - derived
     - —
     - The :class:`~linkelf.core.signal.ams.adc.Adc`, None for a through.

Noise
-----

It declares one voltage source, ``<name>.quantization``, flat from 0 to :math:`f_b / 2`, with total variance LSB²/12. That is the
linear view's estimate. The process view draws nothing: its error is the quantizer's own, a function of the input.

Engine views
------------

**Time-domain engine (process view).** A ``"samples"`` chunk in and out. Observable ``"clipped"``, the number of samples beyond
the clip level, summed by the engine in ``values["adc"]``. ``n_bits=None`` is a through with the same block name, so a run with
and without the ADC keeps the same seeded streams in every other block.

**Statistical engine, on a sheet.** A sheet's link reaches the engine as the sheet's setup, which :func:`~linkelf.system.lower.lower`
makes from the link, and an ADC after the sampler and before the Rx FFE is the sheet's: ``n_bits`` reaches the setup as ``N_qb`` (a
through, ``n_bits=None``, as 0), and its full scale and backoff are the profile's ``adc_full_scale_v`` and ``adc_clip_backoff_db``,
which :func:`~linkelf.system.config.configure` holds equal to the block's. An ADC that quantizes where the profile
names no ``adc_full_scale_v`` is refused, naming it, since the sheet's run then quantizes at the range of its rule, not at the block's;
so is one out of that place, and one that quantizes with ``mode="mid-tread"`` (the ADC the sheet's chain stands for is
``"mid-rise"``; the sheet's run takes a uniform error of one LSB). The setup reads ``P_qc``
from the sheet and the range from the :class:`~linkelf.core.signal.ams.adc.AdcChain` the design profile names. By default the clip level follows the rule per candidate
and only sets the LSB: nothing saturates there. With ``adc_full_scale_v`` the range is given, and ``adc_clip_backoff_db`` puts
the clip level below it. With ``adc_clipping="tail"`` the saturation error at the clip level is added as a noise source, an
additive white Gaussian estimate. The quantization noise comes from the full scale and
goes through the Rx FFE as a PSD (``S_qn``) and as a PDF. The reported clip probability, ``peak_clip`` and the warning use the
clip level. The reported probability is the at-the-ADC form: the pulse at the ADC with Gaussian noise of the RMS
before the Rx FFE, which matches the clips counted in the time domain. The clip rule keeps its own form, so a run's slicer margin does not move.

**Statistical engine, on a link.** A walk of a linear link takes its quantization noise, LSB^2/12, as a source at the slicer, in the
sigma terms. Nothing clips: a clip is a nonlinearity, which a pulse does not hold.

**Statistical engine, on a link taken by its patterns** (a link whose curves are not all linear). The ADC is a through
in the noiseless pass, and its error is taken by its own distribution: uniform on plus or minus LSB / 2 per sample, independent from
sample to sample, summed by the Rx FFE after it, one error per tap weighted by its tap (a DFE carries none). Each decision's error
ratio takes that bounded sum beside its Gaussian, and each level's PDF is convolved with it
(:func:`~linkelf.core.analysis.patterns.pattern_error_probability`, :func:`~linkelf.core.analysis.slicer_noise.quantization_noise_pdf`);
the declared source is left out of the Gaussian. A Gaussian of LSB²/12 has tails that a quantizer's bounded error does not: where the
ADC's error is a large part of the noise it overstated the error ratio. Nothing clips here either.

A profile's ``adc_full_scale_v`` and ``adc_clip_backoff_db`` bind the time-domain link: an
:class:`~linkelf.blocks.receiver.AdcQuantizer` with another value is refused.

**Linear view.** A through (h = 1) with the quantization source (178A-X0, X1 in the draft), valid while the input does not
saturate. No engine calls it today; tests do.

**Two-port view.** None.

.. list-table::
   :header-rows: 1
   :widths: 22 30 24 24

   * - Setting
     - ``process``
     - ``linear()``
     - Statistical engine
   * - ``n_bits``
     - Sets the LSB, or a through.
     - Level of the source.
     - On a sheet, read from the block as ``N_qb`` (0 for a through). On a link, the LSB of the quantization source.
   * - ``full_scale_v``
     - The LSB, the level grid, and the clip level through the backoff.
     - Level of the source.
     - On a sheet, the profile's ``adc_full_scale_v``, held equal to it; with none named, an ADC that quantizes is refused (the
       run takes its rule's range). On a link, the LSB.
   * - ``clip_backoff_db``
     - Where the input saturates and what ``"clipped"`` counts.
     - No effect.
     - On a sheet, the profile's ``adc_clip_backoff_db``, held equal to it. On a link, no effect: nothing clips.
   * - ``mode``
     - Level grid.
     - No effect.
     - On a sheet, ``"mid-tread"`` on an ADC that quantizes is refused; a through's does nothing. On a sheet and on a link the
       engine takes a uniform error of one LSB.

Loop and modes
--------------

No loop drives it. :doc:`GainControl <gain_control>` observes the level at its input and, for the ``"clip"`` detector,
takes its clip level as the threshold.

Relation to the standard
------------------------

Annex 93A has no ADC. The draft Annex 178A defines the noise of one, as above, and the sheet parameters are ``N_qb``, ``P_qc`` and
``Clip Method``. The statistical engine's default rule has the same LSB and does not saturate the signal: it is backoff 0, with the
clip level at the full scale here. That level is ``-CDF^-1(P_qc)``, probability P_qc on the lower tail alone, which is twice the
proposed text's P_qc / 2 per side; :func:`~linkelf.core.analysis.clipping.adc_clip_level` gives both.

Verification switches (``noise-qn-not-rxffe``, ``noise-qn-cursor-skip``, ``noise-qn-stretched-uniform``). All are
on how the statistical engine carries the noise. The realized ADC has none of them.

Validation
----------

Unit tests:

- 14 tests: the quantizer, the clip rules.
- 8 tests: an ADC and an MLSE detector in a run.
- 25 tests: the chain in the statistical engine.
- 60 tests: the block contract, mid-rise and fractional mid-tread.

Saved results:

- 27 of 27 cases. On PAM4 with noise, at :math:`N_{qb}` 6 and 6.5, mid-rise and
  mid-tread, 2^21 samples: error variance against LSB²/12 within 1.8 standard errors, uniform by Kolmogorov-Smirnov (p at
  least 0.34), correlation with the input within 3.6 standard errors. Counted clip fractions inside their 99.9 % intervals for
  both the ``com`` and the ``178a`` rule, at P_qc 1e-3 to 1e-5.
- the backed-off case, 6 dB at a clip probability of 1e-3 on 2^24 UI. The
  at-the-ADC form at the clip level gives 1.00e-3, inside the counted 99.9 % interval (16934 clips). sigma_c from the PDF is 0.74 %
  from the measured one. The quantization error RMS is 0.18 % from that of the full scale's LSB, twice that of an LSB taken from
  the clip level, and 32 of the 64 codes are used.
- physical mode, 6 cases with an ADC. Quantization noise RMS at the slicer over the
  statistical value 0.998 to 1.001. Change of the slicer margin from the ADC, time domain against statistical, within 0.03 dB, -0.52 to -0.97
  dB. Nothing clipped at P_qc = 1e-7 in those runs.

Not modelled
------------

ADC timing skew, INL and DNL, interleaving.

One converter is modelled: one quantizer, with one full scale, clip level and level grid, takes every sample at
the one sampling phase of the :doc:`Sampler <sampler>` before it. A time-interleaved ADC cannot be expressed: there is no lane
count, and no lane's own gain, offset, timing skew or bandwidth, so neither engine shows interleaving spurs or a lane's calibration
residual. P802.3dj D3.3 states the reference receiver's converter as noise only: :math:`N_{qb}` and :math:`P_{qc}` of Table 178A-9
set a uniform quantization noise (178A.1.7.6), and the annex names no interleaving. So :math:`N_{qb}` stands for every impairment of
the converter, interleaving included, as a lower count of noise-equivalent bits. The one stand-in for a two-way interleaver's timing
skew is the sampler's :class:`~linkelf.core.noise.jitter.DutyCycle` jitter level, the alternation of a half-rate clock: the
time-domain engine draws it, and the statistical walk leaves it out and says so in its warnings.

Also: a real ADC's noise beyond the quantizer (``n_bits`` are noise-equivalent bits, so that noise is folded into them), a
sampling aperture, metastability, and a conversion latency: ``latency_samples`` stays 0.

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import AdcQuantizer
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
>>> adc = AdcQuantizer("adc", tb, n_bits=2, full_scale_v=1.5)
>>> r = adc.process(Chunk(np.array([-2.0, -0.2, 0.0, 0.2, 0.99, 1.7]), 0, tb, "samples", "V"), None)
>>> r.out.values.tolist(), r.observables["clipped"]
([-1.5, -0.5, 0.5, 0.5, 0.5, 1.5], 2)
>>> backed = AdcQuantizer("adc", tb, n_bits=2, full_scale_v=1.5, clip_backoff_db=6.0)      # saturates near 0.75 V
>>> r = backed.process(Chunk(np.array([-2.0, 0.2, 1.7]), 0, tb, "samples", "V"), None)
>>> r.out.values.tolist(), r.observables["clipped"], backed.adc.lsb_v
([-0.5, 0.5, 0.5], 2, 1.0)
>>> AdcQuantizer("adc", tb, n_bits=None).noise
()

Gallery: :ref:`sphx_glr_auto_examples_td_plot_adc_quantizer.py`,
:ref:`sphx_glr_auto_examples_noise_plot_quantization_noise_pdf.py`.
