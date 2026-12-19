NoiseAdder
==========

:class:`~linkelf.blocks.noise.NoiseAdder` and :func:`~linkelf.blocks.noise.place_noise` are in ``linkelf.blocks.noise``.

What it models
--------------

Realized voltage noise, added to a waveform on the engine grid or to samples at one value per UI. It can stand anywhere
on a path. Normally it is not built by hand: :func:`~linkelf.blocks.noise.place_noise` turns noise declarations into a link with
an adder at each node where voltage sources join. Standard and physical noise are two sets of declarations, not two
engine modes.

Model and equations
-------------------

Each source is a :class:`~linkelf.core.types.NoiseSource`: a one-sided PSD in V²/Hz, or a distribution in V. A spectrum
gives Gaussian noise of that PSD through a shaping FIR of ``n_fft`` samples (:func:`~linkelf.core.noise.streams.noise_source_stream`,
:func:`~linkelf.core.noise.streams.gaussian_noise_new`). A distribution alone gives independent draws per sample. The adder
adds the sum of its streams:

.. math::

   y[n] = x[n] + \sum_i v_i[n].

With ``coherence``, a matrix with one row per source, the white inputs of the Gaussian sources are correlated
(:func:`~linkelf.core.noise.streams.correlated_noise_new`). The block itself is not a standard's definition. The declarations
are: see :func:`~linkelf.profiles.noise.annex_93a_noise` (Eq. (93A-30) and (93A-35), the two at the slicer) and
:func:`~linkelf.profiles.noise.annex_178a_noise` (draft Annex 178A, at the physical points).

Knobs
-----

.. block-knobs: NoiseAdder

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
     - Block name. Names seed the streams, so a bench that compares runs keeps them.
   * - ``noise``
     - —
     - required
     - voltage sources; timing is refused
     - The sources. Empty: a through that keeps its place in the link.
   * - ``timebase``
     - —
     - required
     - :class:`~linkelf.core.types.TimeBase`
     - The engine grid.
   * - ``kind``
     - —
     - ``'waveform'``
     - ``"waveform"``, ``"samples"``
     - ``"waveform"``: streams at 1 / dt. ``"samples"``: at the symbol rate.
   * - ``n_fft``
     - samples
     - ``4096``
     - positive integer
     - Shaping-filter length.
   * - ``coherence``
     - —
     - ``None``
     - one row per source; Gaussian sources only
     - Correlation of the sources' white inputs. None: independent.

Noise
-----

This block is the noise: ``noise`` is what it declares and what it realizes. What the placement does with a declaration:

- **Voltage at a block's input or output** (``shaping="chain"``): one adder per node, inserted before the block (input) or
  after it (output). The blocks downstream shape the noise as they shape the signal. Aggressors that join before the same
  block are added after the noise. Default name ``noise@<label>``.
- **Per-UI voltage at a transmitter's output**: the transmitter's own noise, ``noise_rms_v``, with no adder. Several
  sources add in variance.
- **The slicer** (``shaping`` ``"unity"`` or a declared filter): a ``"samples"`` adder, white per UI with the source's
  slicer RMS. The correlation between UIs is not modelled, as in the standard's slicer-referred noise.
- **Timing at a clock** (``Node(block, "clock")``): no adder. The block's jitter fields are set to the declared values.
- **Input-referred** sources of a block in ``transfers`` are referred to its output. Current sources must be. The noise then does
  not pass through the block: its density is multiplied by the magnitude squared of the block's own response and a stream of
  that shape is added after the block, so the block's pole shapes it but a transfer curve on the block does not act on it (a
  :doc:`Tia <tia>`'s input-referred noise is that of its small-signal gain, not compressed with the signal).
- **Coherence** between sources at one node is realized. Between sources at different nodes it is an error.

The placement finds the slicer as the first decision block after the sampler, a :doc:`DecisionFeedback <decision_feedback>`
or an :doc:`MlseDetector <mlse_detector>`. An :doc:`AdcQuantizer <adc_quantizer>` and a :doc:`SymbolFFE <symbol_ffe>` stay
upstream of the adder, bypassed or not, so a slicer source goes through neither. A link with no decision block takes the
adder before its last block.

A noise node inside a network section is refused: a section is one transfer function.

Engine views
------------

**Time-domain engine (process view).** A chunk of its ``kind`` in and out, with the noise added at absolute indices. No
sources: the chunk passes through. A ``"waveform"`` source reaches the decision through the :doc:`Sampler <sampler>`, which reads
the waveform between its samples by interpolation, the noise with it. A noise white up to half the sample rate keeps all of its
variance at a grid sample and less between them: 0.641 at half a sample and 0.776 over an instant anywhere between samples, as a
clock recovery or the jitter spreads it (cubic; 0.5 and 0.667 linear; the Sampler's page gives the factor against the instant
and for narrower bands). A noise flat to :math:`f_b / 2` keeps all but 2e-4 of it at 8 samples per UI, wherever the instant falls.

**Statistical engine, on a sheet.** A sheet's link reaches the engine as the sheet's setup, which :func:`~linkelf.system.lower.lower`
makes from the link, and the setup evaluates the standard's noise definitions from the parameters of a COM config sheet, ``SNR_TX``,
``eta_0``, ``AC_CM_RMS`` and so on. A noise adder that :func:`~linkelf.system.config.configure`'s noise placement put on the link is
the profile's declared noise and is let through; one given with the link is not the sheet's, and is refused, naming it. Which definitions it uses follows the receiver
(:func:`~linkelf.engines.statistical.engine.statistical_noise_definitions`), and the provenance warns when a profile's
``noise_placement`` differs. Physical noise declarations apply to the time-domain engine only.

**Statistical engine, on a link.** Each source goes to the decision through the Filters after it, as a spectrum: :func:`~linkelf.blocks.paths.carried_psd`. A source on samples is at the slicer. A walk takes a ``"waveform"`` source's whole variance at the decision, wherever the sampler's instant falls between grid samples, so a source white to half the sample rate reads up to 1 / 0.641 of the time domain's variance (1.25 times its RMS) on a link sampled half-way between samples. A noise meant as white at the decision is band-limited, flat to :math:`f_b / 2` or so, or given at the slicer (``kind="samples"``), and then the engines agree.

**Linear view.** A through (h = 1) that declares the sources. No engine calls it today; tests do.

**Two-port view.** None. An adder ends a network section.

.. list-table::
   :header-rows: 1
   :widths: 22 30 24 24

   * - Setting
     - ``process``
     - ``linear()``
     - Statistical engine
   * - ``noise``
     - One stream per source.
     - The sources.
     - On a sheet, an adder configure's noise placement put there is the profile's declared noise and is let through, and the run
       takes the standard's noise from the sheet's parameters, not these sources; an adder given with the link is refused. On a link,
       each source carried as a spectrum through the Filters after it to the decision.
   * - ``kind``, ``n_fft``
     - Rate and shaping length.
     - No effect.
     - On a sheet, as for ``noise``. On a link, ``kind`` says where the source is (a ``"samples"`` adder at the slicer, which no
       interpolation cuts in either engine); ``n_fft`` has no effect.
   * - ``coherence``
     - Correlated streams.
     - No effect.
     - On a sheet, as for ``noise``. On a link, the sources join as one spectrum, sum_ij C_ij sqrt(S_i S_j), as the time domain
       correlates their streams: two of one density fully correlated four times one, anticorrelated none.

Loop and modes
--------------

No loop drives it.

Relation to the standard
------------------------

The standard's noise is a distribution (93A.1.7.2), so nothing is realized. Its sources correspond to the transmitter's ``SNR_TX`` and
the receiver's ``eta_0`` of Table 93A-1, and to the sheet parameters ``AC_CM_RMS`` and ``sigma_bn``, the second with its calibration
noise. Gaussian truncation by ``Noise_Crest_Factor`` has no counterpart here: realized noise is not truncated.

Verification switches (``noise-eta0-shape-squared``, ``noise-hp-sigma-no-sqrt``, ``noise-ctle-first-element``). All
are on the same sources in the statistical engine, not on this block.

Validation
----------

Unit tests:

- 11 tests: the streams.
- 10 tests: declarations to a link.
- 13 tests: the declarations.
- 63 tests: the
  block contract.

Saved results:

- 15 of 15 cases. Variance of white noise at 1.1 standard errors at
  2^21 samples. Coloured noise, variance against the PSD's integral 4.1e-4 relative, worst Welch bin at 2.8 standard
  errors, 41 random reads equal to one read bit for bit. Noise at its origin against the slicer-referred value: Rx noise
  0.19 % (178A-15), Tx noise 0.16 % (178A-17), calibration noise 0.26 % (93A-48), injected noise 0.064 % (178A-24).
- physical mode, Rx noise RMS at the slicer over the statistical value
  is 0.996 to 1.002 on 12 of 13 cases. The other is 0.84 on ``cov_c2m_fvlms``.

Not modelled
------------

The docstring has no list. From the code and the placement's notes:

- current noise in the adder: a current source needs its block's transfer to become a voltage;
- timing noise: it goes to a sampler or a transmitter;
- correlation between UIs of a slicer source;
- correlation between sources at different nodes;
- noise of a network section;
- non-Gaussian correlated sources: coherence needs spectra.

Example
-------

>>> import numpy as np
>>> from linkelf.core.noise import declarations as NS
>>> from linkelf.core.operators.distributions import pam_levels
>>> from linkelf.core.types import Chunk, NoiseSource, TimeBase
>>> from linkelf.blocks import ConvolutionFIR, DecisionFeedback, Link, NoiseAdder, PamTransmitter, Sampler, place_noise
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
>>> src = NoiseSource.voltage("rx", f_hz=[0.0, 0.5 / tb.dt_s], psd_v2_per_hz=[2 * 0.01**2 * tb.dt_s] * 2)
>>> adder = NoiseAdder("n", (src,), tb, n_fft=256)
>>> r = adder.process(Chunk(np.zeros(200000), 0, tb), adder.init_state(tb, np.random.default_rng(1)))
>>> round(float(np.std(r.out.values)), 3)
0.01

Placement, on a link with no ADC:

>>> link = Link.chain(PamTransmitter("tx", tb), ConvolutionFIR("ch", [1.0], tb), Sampler("smp", tb, phase_samples=8),
...                   DecisionFeedback("dfe", pam_levels(4), tb))
>>> decl = NS.NoiseDeclaration("slc", "voltage", NS.RmsAtNode(0.01), NS.Node.slicer(), shaping="unity")
>>> place_noise(link, [decl]).link.through
('tx', 'ch', 'smp', 'noise@slicer', 'dfe')

Gallery: :ref:`sphx_glr_auto_examples_td_plot_noise_declarations.py`, :ref:`sphx_glr_auto_examples_td_plot_noise_at_origin.py`.
