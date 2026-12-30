How the time domain runs a link
===============================

LinkElf's two engines take one description of a link. The statistical engine judges a link whose curves are all linear: it reads
each block's filter into the link's pulse response and its noise into spectra, and gives the distribution at the slicer. A curve
that is not linear, a modulator's transmission, a photodiode's square law, a driver's compression, has no pulse response: the
output for two symbols together is not the sum of the outputs for each. So every link with such a curve runs in the time-domain
engine (:class:`~linkelf.engines.timedomain.engine.TimeDomainEngine`), and the statistical engine refuses it, its message naming the
curved blocks and the time-domain engine. The optical links, the reference designs among them, are such links.

This page says what a time-domain run does with a link, from the symbols to the count, and what sets how far its figures can be
read. The example (:ref:`sphx_glr_auto_examples_guide_plot_guide_time_domain.py`) runs a PAM4 link whose driver compresses, plots
one stretch of the waveform before the driver, after its filter and after its curve, and counts the link's errors.

.. raw:: html

   <pre class="mermaid">
   flowchart LR
     S["Symbols&lt;br/&gt;Stimulus, seed"] --> T["Transmitter&lt;br/&gt;levels, FFE, hold, jitter"]
     T --> B1["Each block in turn&lt;br/&gt;its filter, then its curve"]
     N["Noise streams&lt;br/&gt;drawn where each block puts them"] --> B1
     B1 --> R["Receiver&lt;br/&gt;CTLE, sampler, ADC, FFE, DFE or MLSE"]
     R --> D["Decisions"]
     D --> C["Count&lt;br/&gt;errors after the delay,&lt;br/&gt;99 % interval"]
     S --> C
   </pre>

Symbols to a waveform
---------------------

A run is given a pattern (:class:`~linkelf.core.types.Stimulus`: random symbols, a PRBS, or symbols given), a number of symbols and
one seed, from which the symbols and every block's random streams are drawn, so a run is reproduced from the link and the seed. The
signal is a sampled waveform, ``samples_per_ui`` samples a UI (the link's :class:`~linkelf.core.types.TimeBase`, 32 by default).

The transmitter (:class:`~linkelf.blocks.transmitter.PamTransmitter`) turns each symbol into its level (``amplitude_v`` times the
PAM levels, or a level table), applies its FFE, its DPD and its DAC where it has them, adds its own noise per UI, and holds each value
for the UI, through an edge filter where it has one, the hold delayed by half a UI with jitter or without. Its
jitter moves the held waveform, each UI by its own offset. In ``jitter_mode="edge"``, the default, each transition
moves by its offset, as a driver's edges do, so a jitter measured on the output's edges returns what was given; in ``"pulse"``
each symbol's whole pulse moves, the standard's per-symbol model of the jitter's voltage noise, whose crossings then move by a mix
of their neighbours' offsets. A sheet's reference link and a clause's pattern generator state pulse mode, so their figures stay
the standard's; the NRZ reference design states edge mode (:doc:`jitter`). An offset between two samples is
placed by a blend of the two whole-sample shifts, which is where the samples per UI enter the jitter's accuracy (below).

One block: its filter, then its curve
-------------------------------------

Every block lists its path as ordered stages (:mod:`linkelf.blocks.stages`), and the engine runs them in that order on each chunk of
the waveform: a filter, a response with memory, on the sampled waveform; then the block's transfer curve
(:class:`~linkelf.blocks.stages.TransferCurve`), sample by sample, with no memory. An analog block's curve is the identity unless a
characterized curve replaces it (:meth:`Block.with_curve <linkelf.blocks.base.Block.with_curve>`); an optical device's curve is its
physics. Because the curve acts on the signal as it arrives, with its noise and the interference of the symbols before it, a
compression bends the outer levels and the noise riding on them together, as the device does. A block's memory stays in its state
from chunk to chunk, so a result does not depend on how the run is cut into chunks.

The curve acts at the grid's rate, with no oversampling before it: the harmonics it makes above half the sample rate fold back into
the band. For the 100G pluggable's driver (a tanh at 2 % distortion at the full swing, after its 45 GHz response) nothing folds below
the symbol rate at 32 samples per UI; a hard limiter, or a curve on a waveform that fills the band, folds more (:doc:`objects`, "What
a time-domain run holds").

Adjacent blocks described by S-parameters run as one network section, built once from their cascade
(:doc:`sparameter_sections`); loops (a clock recovery, a Live adaptation) send settings back up the chain with a delay, in
``mode="closed_loop"``.

Noise
-----

Each noise is drawn as a stream where its block puts it, so what follows shapes it as it shapes the signal, and every curve after it
acts on it:

- a transmitter's noise per UI, added before its hold, and its jitter, as above;
- a laser's RIN and phase noise on its optical field, which the modulator's filter, a fiber's dispersion and the photodiode turn into
  intensity noise as they act on the field (:doc:`/blocks/cw_laser`);
- a photodiode's shot noise, drawn from its own unfiltered current, so it follows the light, and passed through the diode's pole with
  the signal (:doc:`/blocks/photodetector`);
- a block's input-referred noise, a TIA's or a CTLE's, referred to the block's output through the block's own response and added
  there as a shaped stream (:doc:`/blocks/tia`);
- noise a profile declares at a point of the link, which :func:`~linkelf.system.config.configure` places
  (:func:`~linkelf.blocks.noise.place_noise`);
- a sampler's jitter, and a clock recovery's own wander when its loop runs.

The receiver and the count
--------------------------

The receiver's blocks run as the rest: a CTLE (:class:`~linkelf.blocks.analog.Ctle`), a sampler
(:class:`~linkelf.blocks.receiver.Sampler`) that reads the waveform at its phase, or at a clock recovery's
(:class:`~linkelf.blocks.clock.digital.DigitalCdr`, routed to it, in closed-loop mode), an ADC
(:class:`~linkelf.blocks.receiver.AdcQuantizer`), an FFE (:class:`~linkelf.blocks.receiver.SymbolFFE`), and the block that decides:
a slicer with or without a DFE (:class:`~linkelf.blocks.receiver.DecisionFeedback`) or a sequence detector
(:class:`~linkelf.blocks.receiver.MlseDetector`). A DFE feeds back its own decisions, so its errors propagate as a receiver's do.

An analog DFE (:class:`~linkelf.blocks.analog_dfe.AnalogDfe`, :doc:`/blocks/analog_dfe`) subtracts its feedback at a summer right
after the sampler. Its parameters are behavioural:

- the feedback's delay and the summer's settling, which leave part of each tap on later post-cursors;
- a loop-unrolled first tap;
- a tap DAC;
- the summer's noise and linear range.

The run takes the feedback from the sampler's own jittered edges. A clock recovery that reads edges reads them on the summer, with
the feedback at the edge instant. A fixed solve (:class:`~linkelf.engines.adapters.EqualizerAdaptation`) finds taps that make up the
settling. At its defaults the block is the DSP DFE, to the bit.

The decisions are counted against the symbols sent. The run finds the delay that pairs them (``values["delay_ui"]``: decision k plus
the delay is that of symbol k) by a search over the latency the link's own delays imply, and leaves out the first ``skip_ui`` symbols
(by default 1,000, or the link's settling where the run knows it: a training schedule, a clock recovery's lock, a slow corner). The
result holds ``values["errors"]`` (:class:`~linkelf.core.analysis.measure.ErrorCount`: the symbols and bits counted and their
errors), the ratios ``ser`` and ``ber``, and ``values["error_clustering"]``, how the errors come in bursts. A count of independent
errors has a binomial interval; a DFE, a sequence detector or a precoder makes bursts, and
:func:`~linkelf.core.analysis.measure.clustered_interval` widens the interval by the count's own dispersion
(:func:`~linkelf.core.analysis.measure.count_dispersion`). The figures LinkElf reports are counted with their two-sided 99 %
interval.

A run with few errors, or none, cannot measure how they cluster. A verdict from fewer than 20 error events on a link whose errors
propagate takes the dispersion of the link itself, where that is larger
(:func:`~linkelf.core.analysis.measure.verdict_dispersion`): :class:`~linkelf.engines.timedomain.error_propagation.PropagationFloor`
runs the same link with noise added ahead of its decisions until it errs by the hundreds and measures it there. It costs a few runs of
60,000 symbols, and nothing on a link whose errors are independent. An error-free pass then needs that many times more symbols.

What sets the accuracy
----------------------

- **The samples per UI.** 32 by default. A transmitter's or a sampler's jitter is placed between samples by a blend, whose error
  falls three- to fourfold for each doubling of the rate; a run on a link that carries jitter below 32 samples per UI warns, with an
  estimate of what the grid costs. Rational filters run by the bilinear transform: one pole at half the symbol rate
  is within 0.004 dB of its analog gain up to half the symbol rate at 32. The optical reference designs run at 32.
- **The number of errors counted.** A ratio read from a count is as good as its errors: with 10 errors the 99 % interval runs from
  0.37 to 2.1 times the count's ratio, with 100 from 0.76 to 1.29, with 1,000 from 0.92 to 1.08. A figure meant as a ratio is
  counted to at least 100 errors; a lower ratio needs proportionally more symbols, and a target such as 1e-12 is beyond any count.
- **A count with no error** proves only a bound. It is stated as such: "0 errors in 1,000,000 bits, BER below 4.6e-6 at 99 %"
  (the one-sided bound, -ln(0.01) / n, that the verdict against a target takes), never as a ratio below the count. The bound is that of independent errors: where errors come in bursts it is optimistic, and a
  pass from few error events is read as "no error in n bits" (:doc:`objects`).
- **The settling.** A loop's lock, a DFE's or a clock recovery's training, an AC coupling's time constant: the symbols before the
  link settles are not counted (``skip_ui``), and a run whose settling is longer than half of it warns.
- **Seeds.** Two runs of different seeds are two draws of the same link; a figure compared between settings is compared on the same
  symbols and noise (the same seed) where the difference between the settings is what is wanted.

What a run drops (jitter clipped at a block's ``max_offset_ui``, a network section's cut tail, a noise no process view draws) it says
in its warnings; :doc:`objects` has the list and its record.

Optical links
-------------

An optical link runs the same way, with an optical field between the modulator and the photodiode: the transmitter drives a
modulator (an :class:`~linkelf.blocks.optical.Eml`, which holds its laser, or a :class:`~linkelf.blocks.optical.MachZehnder` fed by a
:class:`~linkelf.blocks.optical.CwLaser` on a side chain, ``feeds={"mzm.carrier": [laser]}``), whose transmission is its curve; a
fiber (:class:`~linkelf.blocks.optical.SingleModeFiber`) acts on the field, its dispersion before any square law; the photodiode
(:class:`~linkelf.blocks.optical.Photodetector`) takes the square law and adds its shot noise; then a TIA and the receiver. Every
optical block observes the power at its optical port, from which :mod:`linkelf.core.analysis.optical.measure` reads the OMA, the
extinction ratio and the eye. The receiver's sensitivity and the power margin of an optical link are counted the same way
(:func:`~linkelf.system.link_analysis.optical_sensitivity`): the received power is moved until the counted ratio is the target. The
reference designs' pages say how each one is judged: :doc:`nrz_optical_link`, :doc:`pam4_pluggable`, :doc:`siph_pluggable`, and
:doc:`optical_link` builds one link of blocks.

Further
-------

- Function pages: :doc:`/api/engines.timedomain.engine`, :doc:`/api/blocks.base`, :doc:`/api/blocks.stages`,
  :doc:`/api/blocks.transmitter`, :doc:`/api/blocks.receiver`, :doc:`/api/core.analysis.measure`.
- Examples: :ref:`sphx_glr_auto_examples_guide_plot_guide_time_domain.py`,
  :ref:`sphx_glr_auto_examples_guide_plot_guide_optical_link.py`.
- :doc:`objects` (the main objects, and what a time-domain run holds), :doc:`/blocks/index` (a page per block, with what each engine
  takes of it).
