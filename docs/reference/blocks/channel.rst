Channel: ConvolutionFIR and RationalFilter
==========================================

:class:`~linkelf.blocks.linear.ConvolutionFIR`, :class:`~linkelf.blocks.linear.RationalFilter` and :class:`~linkelf.blocks.linear.SampleDelay` are in ``linkelf.blocks.linear``.

What it models
--------------

The linear blocks on the waveform grid. :class:`~linkelf.blocks.linear.ConvolutionFIR` is a long FIR, normally a channel's impulse
response, and sits between the transmitter and the receiver. :class:`~linkelf.blocks.linear.RationalFilter` is an analog rational filter
run as discrete sections: a CTLE, a Butterworth or a Bessel-Thomson receiver filter. :class:`~linkelf.blocks.linear.SampleDelay` is a delay
of a whole number of entries, used for example to put an aggressor at the phase the statistical engine assumes.

An impulse response from measured S-parameters is what a :doc:`network section <networks>` makes and runs
through a :class:`~linkelf.blocks.linear.ConvolutionFIR` of its own. Use a bare :class:`~linkelf.blocks.linear.ConvolutionFIR` for a response that is already an
impulse response. The bench passes it the statistical engine's ``uneq_imp_response``, which already holds the
packages, the terminations and the Tx and Rx filters.

Model and equations
-------------------

:class:`~linkelf.blocks.linear.ConvolutionFIR`, with h the taps at spacing ``timebase.dt_s``, filtered by overlap-save:

.. math::

   y[n] = \sum_k h[k] \, x[n - k].

:class:`~linkelf.blocks.linear.RationalFilter` takes one :class:`~linkelf.core.operators.filters.Zpk` or a cascade of them and discretizes each
(:func:`~linkelf.core.operators.sampled_filters.discretize_zpk`). The default ``"bilinear"`` gives exactly
:func:`~linkelf.core.operators.filters.zpk_to_sos`, the sections the statistical engine filters sampled responses with.
The other rules of its ``discretization`` are ``"prewarp"``, ``"impulse"`` and ``"zoh"``.

The filters it usually carries are defined in Annex 93A: H_r by Eq. (93A-20), the 4th-order Butterworth with the
rounded coefficients the equation prints, and H_ctf by Eq. (93A-22). Their product with the path's transfer
function is Eq. (93A-19), read against the standard's text.

Knobs
-----

ConvolutionFIR
~~~~~~~~~~~~~~

.. block-knobs: ConvolutionFIR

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
   * - ``taps``
     - per sample
     - required
     - real, flattened
     - Impulse-response samples at ``dt_s``, so that y is the taps convolved with x on the grid.
   * - ``timebase``
     - —
     - required
     - :class:`~linkelf.core.types.TimeBase`
     - The engine grid. A run on another grid is refused.
   * - ``block_len``
     - samples
     - ``None``
     - positive integer
     - Most new samples per FFT. None: ``max(1024, taps.size)``.
   * - ``noise``
     - —
     - ``()``
     - voltage sources
     - Passed to the linear view. No engine takes it: a time-domain run does not draw it and a statistical run does not weigh
       it, and each raises a :class:`~linkelf.blocks.noise.BlockNoiseNotTakenWarning` and says so in its result's warnings.

RationalFilter
~~~~~~~~~~~~~~

.. block-knobs: RationalFilter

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
   * - ``zpk``
     - rad/s
     - required
     - one :class:`~linkelf.core.operators.filters.Zpk`, or a sequence in cascade
     - The analog filter.
   * - ``timebase``
     - —
     - required
     - :class:`~linkelf.core.types.TimeBase`
     - The engine grid. A run on another grid is refused.
   * - ``discretization``
     - —
     - ``'bilinear'``
     - ``"bilinear"``, ``"prewarp"``, ``"impulse"``, ``"zoh"``
     - Discretization.
   * - ``f_match_hz``
     - Hz
     - ``None``
     - below fs / 2
     - ``"prewarp"`` only: the frequency at which the response is exact.
   * - ``noise``
     - —
     - ``()``
     - voltage sources
     - Passed to the linear view. No engine takes it: a time-domain run does not draw it and a statistical run does not weigh
       it, and each raises a :class:`~linkelf.blocks.noise.BlockNoiseNotTakenWarning` and says so in its result's warnings.
   * - ``sos``
     - —
     - derived
     - —
     - The second-order sections.

SampleDelay
~~~~~~~~~~~

.. block-knobs: SampleDelay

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
   * - ``n``
     - entries
     - required
     - whole, not negative
     - The delay: samples of a waveform, or UIs of a samples chunk.
   * - ``timebase``
     - —
     - required
     - :class:`~linkelf.core.types.TimeBase`
     - The engine grid.
   * - ``kind``
     - —
     - ``'waveform'``
     - ``"waveform"``, ``"samples"``
     - What it takes.
   * - ``noise``
     - —
     - ``()``
     - voltage sources
     - Passed to the linear view. No engine takes it: a time-domain run does not draw it and a statistical run does not weigh
       it, and each raises a :class:`~linkelf.blocks.noise.BlockNoiseNotTakenWarning` and says so in its result's warnings.

SlowCorner
~~~~~~~~~~

.. block-knobs: SlowCorner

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
   * - ``coupling``
     - —
     - required
     - :class:`~linkelf.blocks.linear.AcCoupling`
     - The capacitor, the load and :math:`|H(0)|`.
   * - ``timebase``
     - —
     - required
     - :class:`~linkelf.core.types.TimeBase`
     - The engine grid.
   * - ``noise``
     - —
     - ``()``
     - voltage sources
     - Passed to the linear view. No engine takes it: a time-domain run does not draw it and a statistical run does not weigh
       it, and each raises a :class:`~linkelf.blocks.noise.BlockNoiseNotTakenWarning` and says so in its result's warnings.

Noise
-----

None of them adds noise. Each has a ``noise`` field that goes to the linear view; the process view reads
nothing from it. To realize noise at a channel's output, declare it at that node
(:func:`~linkelf.blocks.noise.place_noise`) or put a :doc:`NoiseAdder <noise_adder>` there.

Engine views
------------

**Time-domain engine (process view).** A ``"waveform"`` chunk in and out, any other kind refused. All memory is in
the state, so the result does not depend on the chunk size. :class:`~linkelf.blocks.linear.SampleDelay` also takes ``"samples"``.

**Statistical engine, on a sheet.** A sheet's link reaches the engine as the sheet's setup, which :func:`~linkelf.system.lower.lower`
makes from the link; the setup builds its responses from the parameters of the COM config sheet (``engines/statistical/channels.py``,
``chain.py``), with the same kernels: :func:`~linkelf.core.operators.filters.zpk_to_sos` and
:func:`~linkelf.core.operators.filters.sos_chunk`. These blocks are not the sheet's, so a sheet's link that holds one is refused,
naming it; a bypassed one counts for none.

**Statistical engine, on a link.** :class:`~linkelf.blocks.linear.ConvolutionFIR` and :class:`~linkelf.blocks.linear.RationalFilter` shape the pulse, each by its sampled form, and the spectrum of a source before them, the rational one by its analytical H(f). A rational filter's sampled form there is the block's own sections, what the time domain runs, whatever its ``discretization`` (the pulse the same as the time domain's to 1e-15 of its peak with every rule); a spectrum takes the analytical H(f), within the rule's error of the sections up to the noise's band. A :class:`~linkelf.blocks.linear.SampleDelay` on a crosstalk path is skipped: a crosstalk path is read at its own phase. A :class:`~linkelf.blocks.linear.SlowCorner` is longer than any pulse, so it is a noise term: its wander on random symbols.

**Linear view.** Exactly the frequency response of the process view: the DTFT of the taps, or of the discrete
sections, with a note that states the discretization error against the analog response. No engine calls it
today; tests do.

**Two-port view.** None: these blocks have one input and one output, and reflections are not in them.

.. list-table::
   :header-rows: 1
   :widths: 22 30 24 24

   * - Setting
     - ``process``
     - ``linear()``
     - Statistical engine
   * - ``taps``
     - The FIR.
     - The DTFT of the taps.
     - On a sheet, the block is refused, whatever its taps (the sheet's channel is a :doc:`PackagedChannel <packaged_channel>`). On a link,
       the FIR on the pulse.
   * - ``block_len``
     - FFT size only; the result does not change.
     - No effect.
     - On a sheet, the block is refused. On a link, no effect.
   * - ``zpk``
     - The sections.
     - Their response.
     - On a sheet, the block is refused. On a link, the pulse through its sections and a source's spectrum through H(f).
   * - ``discretization``, ``f_match_hz``
     - Discretization.
     - Discretization, and the note.
     - On a sheet, the block is refused. On a link, the pulse through the block's own sections, by its rule, as the time domain runs
       them (a :doc:`Ctle <ctle>` the same way); a source's spectrum through the analytical H(f).
   * - ``n``, ``kind`` (delay)
     - The delay.
     - A linear phase.
     - On a sheet, a delay on the through path is refused; on a crosstalk path it is the reference link's, its ``n`` the search's own
       and its ``kind`` compared. On a link, a delay on the through path delays the pulse against ``phase_samples``, one after
       the sampler (``kind="samples"``) changes nothing, and one on a crosstalk path is skipped.

Loop and modes
--------------

No loop drives them. :doc:`Ctle <ctle>` is the block with a setting and a loop; it runs a
:class:`~linkelf.blocks.linear.RationalFilter` inside.

Relation to the standard
------------------------

:class:`~linkelf.blocks.linear.ConvolutionFIR` stands for the channel's unequalized impulse response, the part of the pulse
response of 93A.1.5 that comes from the path. The filters correspond to H_r (93A.1.4.1) and H_ctf (93A.1.4.3). Sheet parameter
``f_r`` and the ``Butterworth``, ``Bessel_Thomson`` and ``Raised_Cosine`` options set them. The raised-cosine band limit is
frequency-only and has no process view, so no block offers it.

H_r uses the rounded coefficients Eq. (93A-20) prints. A CTLE setting with no second pole has :math:`f_{p2}` infinite.

Validation
----------

Unit tests:

- 60 tests: chunk-size independence; linear view against the
  DFT of the process view's impulse response, to 1e-9.
- 3 tests: the contract on the example FIR.
- 61 tests: the discretization methods.

Saved results:

- 16 of 16 cases. At 32 samples per UI, up to :math:`f_b`, the
  bilinear CTLE is within 0.0087 dB and 0.16 degrees of the analog response; the impulse-invariant Butterworth
  within 1.1e-5 dB and the impulse-invariant Bessel-Thomson within 1.7e-4 dB. Tx hold, channel FIR and CTLE in 31 random
  blocks against the statistical engine's pulse: 1.9e-15 of the peak.
- gate 1, 13 of 13 cases, 2.4e-14 of the peak at worst.

Not modelled
------------

The docstrings have no list. From the code:

- reflections between two FIR blocks: a response is one-way, which is why S-parameter blocks form
  :doc:`network sections <networks>`;
- a response that changes during a run;
- complex taps;
- the frequency-only raised-cosine band limit, which has no process view;
- noise of a lossy channel.

Example
-------

>>> import numpy as np
>>> from linkelf.core.operators.filters import butterworth_zpk
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import ConvolutionFIR, RationalFilter, SampleDelay
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
>>> ch = ConvolutionFIR("channel", [0.5, 0.25, 0.25], tb)
>>> r = ch.process(Chunk(np.r_[1.0, 0.0, 0.0, 0.0], 0, tb), ch.init_state(tb, None))
>>> r.out.values.round(12).tolist()
[0.5, 0.25, 0.25, 0.0]
>>> rx = RationalFilter("rx", butterworth_zpk(0.75 / tb.ui_s, 4), tb)
>>> round(float(abs(rx.linear([0.0]).h[0])), 9)
1.0
>>> d = SampleDelay("d", 2, tb)
>>> d.process(Chunk(np.array([1.0, 2.0, 3.0]), 0, tb), d.init_state(tb, None)).out.values.tolist()
[0.0, 0.0, 1.0]

Gallery: :ref:`sphx_glr_auto_examples_td_plot_ctle_discretization.py`.
