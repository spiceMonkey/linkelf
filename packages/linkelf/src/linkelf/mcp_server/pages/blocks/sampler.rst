Sampler
=======

:class:`~linkelf.blocks.receiver.Sampler` is in ``linkelf.blocks.receiver``. Its loop block is :doc:`ClockRecovery <clock_recovery>`.

What it models
--------------

The sampling instant of the receiver: it turns the waveform into ``"samples"``, one per UI. It stands after the analog
front end and before the ADC and the equalizers. Jitter stays a timing quantity until here, where its own seeded stream
moves each sampling instant. With a CDR it takes the phase from the loop, and with ``edge_samples`` it takes a second
sample half a UI earlier, for a bang-bang detector.

Model and equations
-------------------

UI k is sampled at

.. math::

   t_k = k M + p + M \tau_k \quad \text{(samples)},

with M samples per UI, p = ``phase_samples`` counted from the start of the run, and :math:`\tau_k` the offset in UI: the
CDR's phase when there is one, plus this clock's random, dual-Dirac, ``jitter_extra`` and ``jitter_sources`` jitter, clipped to plus
or minus ``max_offset_ui``, or with ``offset_wrap`` wrapped modulo one UI into [-1/2, 1/2). Between grid samples it interpolates, by a 4-point Lagrange cubic or linearly. An integer instant
with no offset returns a grid sample exactly.

**Two levels of jitter.** ``jitter_rj_ui`` and ``jitter_dd_ui`` are the lumped level, the specification's view; ``jitter_extra``
and ``jitter_sources`` are the mechanisms. Both are supported and every level the block holds is applied, so a ``jitter_dd_ui`` beside a
duty-cycle distortion, a bounded jitter or periodic tones, which a dual-Dirac lumps, warns when the block is built: a
:class:`~linkelf.blocks.transmitter.JitterDoubleCountWarning` naming the block, its A_DD and those sources (:doc:`/guide/objects`, "Jitter at two levels"). A frequency offset, a spread spectrum and ``jitter_sources`` do not warn, and nothing
is refused or changes.

The interpolation is a filter on what the waveform holds between its samples, noise included. A noise white up to half the
sample rate (independent from sample to sample) keeps the sum of the squared weights of its variance, which depends on where the
instant falls between two samples:

.. list-table::
   :header-rows: 1
   :widths: 40 10 10 10 10 10 20

   * - Noise, ``interp``
     - 0
     - 1/8
     - 1/4
     - 3/8
     - 1/2
     - Spread evenly
   * - White to :math:`f_s / 2`, ``"cubic"``
     - 1
     - 0.871
     - 0.752
     - 0.670
     - 0.641
     - 0.776
   * - White to :math:`f_s / 2`, ``"linear"``
     - 1
     - 0.781
     - 0.625
     - 0.531
     - 0.5
     - 0.667
   * - Flat to :math:`f_s / 4`, ``"cubic"``
     - 1
     - 0.982
     - 0.966
     - 0.956
     - 0.952
     - 0.970
   * - Flat to :math:`f_b`, 8 samples per UI, ``"cubic"``
     - 1
     - 0.999
     - 0.998
     - 0.997
     - 0.997
     - 0.998
   * - Flat to :math:`f_b / 2`, 8 samples per UI, ``"cubic"``
     - 1
     - 1.000
     - 1.000
     - 1.000
     - 1.000
     - 1.000

The columns are the instant's fraction of a sample (the table is symmetric about a half), and the last is the mean over an
instant anywhere between samples, as a clock recovery's phase or the jitter spreads it. Time-domain runs of 100,000 UI through a
:doc:`NoiseAdder <noise_adder>` give these to within 0.6 %, the spread of a variance read on 100,000 samples. The statistical
engine takes a noise's whole variance at the decision (it reads the pulse between samples, not the noise), so on a link whose
noise is white to half the sample rate the two engines differ by this factor: at half a sample, the time domain's noise RMS is
0.80 of the walk's. A noise meant as white at the decision should be band-limited, flat to :math:`f_b / 2` or so, or given at the
slicer, a ``"samples"`` adder.

The statistical engine fixes the sampling time by the Mueller-Mueller condition, Eq. (93A-25),
:math:`h(t_s - T_b) = h(t_s + T_b) - h(t_s) b(1)`, read against the standard's text, or by a search. ``phase_samples`` is where
such a time goes in. It includes every delay before the sampler, so the cursor of the pulse response and any Tx jitter
delay.

Knobs
-----

.. block-knobs: Sampler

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
   * - ``phase_samples``
     - samples
     - required
     - not negative, may be fractional; at least M / 2 with ``edge_samples``
     - Sampling instant of UI 0, from the start of the run.
   * - ``interp``
     - —
     - ``'cubic'``
     - ``"cubic"``, ``"linear"``
     - Interpolation between grid samples.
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
   * - ``max_offset_ui``
     - UI
     - ``0.5``
     - not negative
     - Clip of the total offset. ``observables["clipped"]`` counts the clipped UIs.
   * - ``jitter_extra``
     - —
     - ``()``
     - :class:`~linkelf.core.noise.jitter.DutyCycle`, :class:`~linkelf.core.noise.jitter.BoundedJitter`,
       :class:`~linkelf.core.noise.jitter.PeriodicJitter`, :class:`~linkelf.core.noise.jitter.FrequencyOffset`,
       :class:`~linkelf.core.noise.jitter.SpreadSpectrum`
     - More clock jitter, as declared. A frequency offset and spread spectrum are drifts: the time domain moves the
       sampling instant by their phase, the statistical view declares no distribution for them.
   * - ``jitter_sources``
     - —
     - ``()``
     - timing :class:`~linkelf.core.types.NoiseSource`
     - Shaped phase noise: a one-sided PSD from 0 to :math:`f_b / 2`, or a distribution, each on its own stream.
   * - ``timing_input``
     - —
     - ``False``
     - needs a CDR and closed-loop mode
     - The sampling phase comes from :doc:`ClockRecovery <clock_recovery>`.
   * - ``edge_samples``
     - —
     - ``False``
     - needed for ``detector="bb"``
     - A second phase half a UI before each data sample.
   * - ``offset_wrap``
     - —
     - ``False``
     - ``max_offset_ui`` at least 0.5
     - The offset wraps modulo one UI into [-1/2, 1/2), as a phase rotator's does, in place of the clip: each UI is sampled within
       its own UI, and a loop that runs away slips whole cycles, counted in ``observables["slips"]`` and the run's loop report
       (``slips_ui``) with a warning. An edge row of its own takes the same whole UIs, then its clip.
   * - ``track_bandwidth_hz``
     - Hz
     - ``None``
     - between 0 and half the sample rate
     - The track-and-hold's bandwidth, one pole: one value, or one per interleaved lane, UI k sampled by lane k mod M. None: no pole.
       The statistical walk takes each lane's own pulse and noise. The edge samples do not go through it.
   * - ``noise``
     - —
     - derived
     - —
     - The sources it declares, see Noise.

Noise
-----

It declares timing sources in ``noise``, and realizes them itself in the process view:

- ``<name>.rj``: white to :math:`f_b / 2`.
- ``<name>.dd``: a distribution at plus and minus ``jitter_dd_ui``.
- ``<name>.dcd``, ``<name>.buj``, ``<name>.pj``: one per entry of ``jitter_extra``, numbered from the second of a kind on.
- each entry of ``jitter_sources``, under its own ``source_id``: shaped phase noise, realized by
  :func:`~linkelf.core.noise.streams.jitter_new` at one value per UI, and added to the rest in variance.

A frequency offset is a drift, not noise, and declares no source.:func:`~linkelf.blocks.noise.place_noise` sets the
level fields from timing declarations at ``Node(sampler, "clock")``. Random sources add in variance, and more than one dual-Dirac
source at a clock is refused. ``jitter_sources`` is set on the block: the placement takes a level at a clock, not a spectrum. Voltage
noise is not this block's; declared at its output, it joins as a ``"samples"`` adder.

Engine views
------------

**Time-domain engine (process view).** A ``"waveform"`` chunk in, a ``"samples"`` chunk out, with ``out.start`` the first
UI completed. Observables: ``"clipped"``, ``"timing"`` (``(first_ui, offsets)``) when the phase moves, and ``"edges"``
(``(first_ui, values)``) with ``edge_samples``; with ``offset_wrap``, ``"slips"`` (``(first_ui, steps)``, each UI's whole-UI step,
+1 or -1 where the offset crossed half a UI), which the engine gathers into a loop's ``slips_ui`` rows and a warning. With ``timing_input=True`` it emits a UI only once it has that UI's phase. A
:class:`~linkelf.blocks.base.Probe` in ``record`` keeps ``"timing"`` and ``"edges"`` in ``values["observed"]``. Since
``phase_samples`` counts from the start of the run, a phase past the link's own delay makes UI k decide a later symbol than k: the
run's ``delay_ui`` is then below 0 (decision k + ``delay_ui`` is that of symbol k), and the engine's count searches that far back
(:func:`~linkelf.core.analysis.measure.symbol_delay`'s ``min_delay``), so it counts each decision against the symbol it decides.

**Statistical engine, on a sheet.** A sheet's link reaches the engine as the sheet's setup, which :func:`~linkelf.system.lower.lower`
makes from the link, and the sampler is the sheet's; a sheet's link without one is refused. Its ``phase_samples`` is the search's
own: the search picks ``t_s`` itself (within ``sample_adjustment``, by ``ts_anchor``) and evaluates the pulse at that sample, on a
grid of M samples per UI, so it has no interpolation, and :func:`~linkelf.system.run.run_system` gives the phase it chose as the
block's (``result.settings``). Its jitter is the sheet's ``sigma_RJ`` and ``A_DD`` through the slope of the pulse, one source, so a
sampler's jitter and a transmitter's are not separate there; the bench's reading is Tx jitter (``jitter_point="symbol"``), which is
the slope of the pulse with Tx FFE. Every other setting is compared with the sampler the sheet's reference link holds (no jitter,
cubic interpolation, a fixed phase) and one that differs is refused, naming the block, the setting and both values: its jitter
(``jitter_rj_ui``, ``jitter_dd_ui``, ``jitter_extra``, ``jitter_sources``; the sheet's ``sigma_RJ`` and ``A_DD`` are not a clock's
of the link), ``interp``, ``timing_input``, ``edge_samples``, and ``max_offset_ui`` where the sampler has jitter or a
timing input (without, it reaches nowhere, and is not compared). Jitter that :func:`~linkelf.system.config.configure`'s noise
placement set from the profile's declared noise is the profile's and is not compared.

**Statistical engine, on a link.** ``phase_samples`` is the sampling instant: between grid samples the walk reads the pulse that much
later by cubic interpolation, whatever ``interp`` says, and takes a noise's whole variance, as Model and equations
says; with a clock recovery the instant is the loop's lock point instead (:doc:`ClockRecovery <clock_recovery>`). Its jitter adds to the transmitter's, through the pulse's slope: each spectrum of ``jitter_sources`` integrated from 0 to :math:`f_b / 2` through a clock recovery's error transfer :math:`|1 - H|^2` (unity with none) into the random jitter, and each tone of ``jitter_extra`` through :math:`|1 - H(f)|` into the dual-Dirac amplitude (:func:`~linkelf.engines.statistical.walk.clock_jitter`). A frequency offset and spread spectrum are drifts a clock recovery follows (:func:`~linkelf.engines.statistical.walk.clock_rotation`); on a link with no clock recovery nothing follows them, the walk samples at ``phase_samples``, and it warns, naming the sampler and the levels' types; the values are the same as without them. Duty-cycle distortion and bounded jitter in ``jitter_extra`` are not on a pulse, as a transmitter's are not, so a walk warns, naming the sampler and the levels' types; the values are the same as without them. A phase-noise profile whose points leave more than a tenth of that variance to the rule beyond them is named in the run's warnings.

**Linear view.** A through (h = 1) that declares the timing sources. Its note says that the statistical engine samples the
pulse at its own cursor. No engine calls it today; tests do.

**Two-port view.** None. A sampler ends a network section.

.. list-table::
   :header-rows: 1
   :widths: 22 30 24 24

   * - Setting
     - ``process``
     - ``linear()``
     - Statistical engine
   * - ``phase_samples``
     - The instant of UI 0.
     - No effect.
     - On a sheet, the search's own: it finds ``t_s`` itself, given back as the block's. On a link, the sampling instant, between
       grid samples by cubic interpolation of the pulse.
   * - ``interp``
     - Interpolation.
     - No effect.
     - On a sheet, refused when it is not ``"cubic"`` (only a time-domain run reads it). On a link, no effect: the walk reads the
       pulse between samples by cubic interpolation either way, and no noise is interpolated.
   * - ``jitter_rj_ui``, ``jitter_dd_ui``
     - Own seeded stream, on each instant.
     - Timing sources.
     - On a sheet, refused when given (the run takes its own ``sigma_RJ``, ``A_DD``), unless configure's noise placement set them.
       On a link, through the slope of the pulse, with the transmitter's.
   * - ``jitter_extra``
     - Adds to the offsets.
     - Timing sources, except a frequency offset.
     - On a link: tones through :math:`|1 - H|` into ``A_DD``; a duty-cycle distortion and a bounded jitter by the moved pulses:
       the sampling instant shifted, a duty-cycle distortion's two UIs as two eyes, the figure their mean error ratio,
       and at a bang-bang detector's edges a dual-Dirac standing for them (a warning where levels are read side by side, with a
       sequence detector); a drift with no clock recovery to follow it (a warning). On a sheet, refused
       when given.
   * - ``jitter_sources``
     - Adds to the offsets, each source on its own stream.
     - Timing sources.
     - On a link: each spectrum through :math:`|1 - H|^2` into ``sigma_RJ``. On a sheet, refused when given.
   * - ``max_offset_ui``
     - Clip, and how far it reads ahead.
     - No effect.
     - On a link, no counterpart: the walk does not clip the jitter. On a sheet, refused when it differs and the sampler has jitter
       or a timing input.
   * - ``timing_input``, ``edge_samples``
     - CDR phase, second phase.
     - No effect.
     - On a link, no effect: a clock recovery's lock is the walk's own (:doc:`ClockRecovery <clock_recovery>`), and with none the
       walk samples at ``phase_samples``. On a sheet, refused when set.

Loop and modes
--------------

Driven by :doc:`ClockRecovery <clock_recovery>`, through ``link.add_route("cdr", "sampler", "timing", latency_ui)``:

- **Off**: no CDR. The clock is ideal at the nominal phase, plus any jitter it was given.
- **Fixed**: ``phase_samples`` given, held, the simple form of the loop.
- **Live**: ``timing_input=True`` and closed-loop mode. The sampler adds its own clock jitter to the CDR's phase. A clock
  recovery whose clock path skews its edge sampler (:doc:`DigitalCdr <digital_cdr>`'s ``clock_path``) hands a timing
  of two rows, the data samples' and the edge samples'; the sampler's own jitter goes on both.

There is no ``mode`` field: a CDR's mode is whether the block has one, and
:attr:`~linkelf.blocks.clock.digital.DigitalCdr.start_ui` and :attr:`~linkelf.blocks.clock.digital.DigitalCdr.freeze_ui` are its
schedule.

Relation to the standard
------------------------

The sampling time ``t_s`` of Eq. (93A-25), in step b) of 93A.1.6, with the sheet options ``ts_anchor``, ``sample_adjustment`` and
``CDR``. Sheet parameter ``M`` is the grid.

Verification switches (``eq-mm-post-cursor-floor``, ``eq-mm-bmax``, ``noise-jitter-wrap-row``). The first two are on
how the statistical engine finds ``t_s`` and the third on its jitter response, not on this block.

Validation
----------

Unit tests:

- 13 tests: integer phase returns grid samples, offsets on a sine within the
  interpolation bound, chunks equal one call, rest before the run, bad timing refused.
- 29 tests: the jitter levels on a clock, a frequency offset.
- 60 tests: chunk-size independence, with and without edge samples.

Shaped phase noise: the sampling instants read off a ramp have a one-pole
spectrum's closed-form RMS and its PSD, within 5 standard errors of a Welch estimate across a range of 300 to 1.

Saved results: 9 of 9 cases. Integer phase, exact. Sine sampled at random
offsets of plus or minus 0.4 UI, largest error 0.9998 of the Lagrange bound, for both orders. With jitter, 81 random chunks
equal one call bit for bit. The chain from the Tx through a 150 mm trace and the CTLE to the sampler at the pulse peak,
against the statistical pulse at its cursor: 8.1e-15 of the peak. 19 of 19
cases; receiver frequency offset 300 ppm, slope error 0.

Not modelled
------------

The docstring has no list. From the code:

- an aperture: a sample is an instant of the waveform, with no sampling filter or kickback;
- a lane's own random jitter: the lanes of an interleaved sampler differ in their timing
  (:class:`~linkelf.core.noise.jitter.LaneSkew` in ``jitter_extra``, which both engines take) and in ``track_bandwidth_hz``, and share
  the clock's jitter, which is the converter's aperture jitter;
- jitter that depends on the signal;
- phase noise above :math:`f_b / 2`, which a stream at one value per UI cannot hold: a spectrum stops there rather than folding;
- a clock block that owns its spectrum: ``jitter_sources`` is given, not derived from a PLL (a PLL's output phase noise comes as a
  :class:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile`);
- in the time domain, a spectrum's shape below the jitter shaper's first bin :math:`f_b / 4096`: a run warns when more than a tenth
  of its variance lies there (:func:`~linkelf.core.noise.phase_noise.shaper_note`);
- the sampler's own noise: voltage noise needs a declaration.

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import Sampler
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=4)
>>> smp = Sampler("smp", tb, phase_samples=1)
>>> r = smp.process(Chunk(np.arange(12.0), 0, tb), smp.init_state(tb, np.random.default_rng(0)))
>>> r.out.kind, r.out.start, r.out.values.tolist()
('samples', 0, [1.0, 5.0, 9.0])
>>> [s.source_id for s in Sampler("smp", tb, phase_samples=1, jitter_rj_ui=0.01, jitter_dd_ui=0.02).noise]
['smp.rj', 'smp.dd']

Gallery: :ref:`sphx_glr_auto_examples_td_plot_sampler_dfe.py` shows the functions underneath.
