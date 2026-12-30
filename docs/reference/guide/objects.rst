The main objects
================

A link is made of blocks, given one by one or built from a profile by :func:`~linkelf.system.build.build_link`;
:func:`~linkelf.system.config.configure` puts the profiles' values on it; an engine runs the result through
:func:`~linkelf.system.run.run_system`, with an optimizer when the settings are to be searched, or by the search a design profile
holds; the generic analyses of :mod:`linkelf.system.link_analysis` read a link's sensitivity and its clock recovery; and the builders
of :mod:`linkelf.system` run links against a clause and give results that a compliance report gathers.

.. raw:: html

   <pre class="mermaid">
   flowchart LR
     B["Blocks&lt;br/&gt;stages, settings"] --> L["Link&lt;br/&gt;Link.chain, feeds, aggressors"]
     S["Standard profile&lt;br/&gt;catalog_profile, clause data"] --> C["configure"]
     D["Design profile&lt;br/&gt;design_profile"] --> C
     S --> BL["build_link&lt;br/&gt;corner, part, variants"]
     D --> BL
     BL --> L
     L --> C
     C --> K["ConfiguredLink"]
     K --> R["run_system&lt;br/&gt;engine, optimizer, objective"]
     R --> Y["SystemResult&lt;br/&gt;values, budget, provenance,&lt;br/&gt;settings, link"]
     L --> U["Builders&lt;br/&gt;linkelf.system"]
     S --> U
     U --> P["compliance_report&lt;br/&gt;JSON and HTML"]
     Y -->|margin_run| P
   </pre>

A block
-------

A block is one thing modelled, a :class:`~linkelf.blocks.base.Block`: a transmitter, an S-parameter network, a CTLE, a laser, a
sampler, a DFE. It lists its path as ordered :mod:`stages <linkelf.blocks.stages>` of four kinds, which is all an engine needs to know
of it: a ``Filter`` (a response with memory), a ``TransferCurve`` (output as a function of input; the identity on an analog block unless
a characterized curve replaces it, the device's own curve on an optical block), a ``Source`` (symbols, noise, jitter or light) and a
``Decision`` (the sampling instant, the slice, the loops). Its settings are knobs, ``knobs()``, ``settings()`` and ``with_settings()``,
which a run, a profile or a search may change; what can be read of it are its observables and probes. Each block says what it takes
and gives, a voltage, a current or an optical field, and a link refuses a connection across domains when it is built.
:doc:`/blocks/index` has a page per block.

Jitter at two levels
~~~~~~~~~~~~~~~~~~~~

A clock, a :doc:`PamTransmitter </blocks/pam_transmitter>` or a :doc:`Sampler </blocks/sampler>`, takes its jitter at either of two
levels, and both are supported. The lumped level is the specification's view, the one IEEE Std 802.3 and Annex 93A state a
transmitter's jitter in: a random jitter, RMS (``jitter_rj_ui``, sigma_RJ), and a dual-Dirac jitter (``jitter_dd_ui``, A_DD). The
level of the mechanisms is the timing sources of :mod:`linkelf.core.noise.jitter` in the block's ``jitter_extra`` (a duty-cycle
distortion, a bounded jitter, periodic tones, and at a sampler a frequency offset or a spread-spectrum sweep) and the timing spectra of
its ``jitter_sources``, such as a clock's phase noise. Every level a block holds is applied: the time domain draws each, and the
statistical engine takes each its path reads and says in a run's warnings which it leaves out. A dual-Dirac is a fit to the bounded
jitter that does not depend on the data, mostly a duty-cycle distortion and periodic jitter, so a block given both a ``jitter_dd_ui``
and one of those mechanisms may count the same jitter twice. It warns once when it is built, a
:class:`~linkelf.blocks.transmitter.JitterDoubleCountWarning` that names the block, its A_DD and the sources, and nothing else changes:
keep one level, ``jitter_dd_ui`` at 0 with the mechanisms, or the lumped term without them. Python shows the
warning at the line of one's own code that built the block, once per line. A random jitter beside either level, a frequency offset, a
spread spectrum and ``jitter_sources`` do not warn. The sinusoid a jitter tolerance or stressed-input test adds to its transmitter
beside the transmitter's own A_DD is the test's applied stress, not the device's jitter counted twice, so the builders that add one do
not warn (:func:`~linkelf.system.rx_jitter_tolerance.case_transmitter`, :func:`~linkelf.engines.timedomain.jtol.sj_runner`, and a
link's own :func:`~linkelf.system.link_analysis.link_jitter_tolerance` and
:func:`~linkelf.system.link_analysis.link_jitter_transfer`).

A link
------

A :class:`~linkelf.blocks.link.Link` is a small graph of named blocks: the through path in signal order
(:meth:`Link.chain <linkelf.blocks.link.Link.chain>`), crosstalk aggressor paths that join it at a named block
(:meth:`~linkelf.blocks.link.Link.add_aggressor`), and side chains into a block's second input, such as a modulator's carrier from a
laser (``Link.chain(..., feeds={"mzm.carrier": [laser]})``); a side chain may also carry an aggressor's own symbols
(:meth:`~linkelf.blocks.link.Link.add_feed`'s ``symbols_of``), so a neighbour's modulator on the victim's light runs on the
neighbour's data. A link is data: a setting changed with keys ``"block.knob"``
(:meth:`~linkelf.blocks.link.Link.with_settings`), a block inserted, removed or replaced, the whole written out as JSON and read back
(:meth:`~linkelf.blocks.link.Link.to_spec`). Adjacent S-parameter blocks cascade into one network section before anything converts.

``configure`` and a configured link
-----------------------------------

:func:`~linkelf.system.config.configure` takes a link and any number of profiles, combined left to right, and gives a
:class:`~linkelf.system.config.ConfiguredLink`: copies of the blocks with the profiles' values, the declared noise placed,
the gain controls that are not Live settled, and the setting space a search may try. Its ``record`` says what changed and lists what
acted on nothing. A block built with another value than a profile's is a conflict, refused unless ``on_conflict="replace"``.
:func:`~linkelf.system.config.at_settings` gives the same configuration at other settings. An engine runs a configured link and reads
no profile.

Profiles
--------

Standards and designs are profiles: declarative data, not code (:class:`~linkelf.profiles.base.Profile`). A *standard profile* holds a
standard's values with their sources: one read from a COM config sheet by :func:`~linkelf.profiles.catalog.catalog_profile`, every value
with its cell, or one of a clause's profiles held as data (its transmit table, its limits, its test cases, under
``packages/linkelf/src/linkelf/profiles/data/``). A *design profile* (:func:`~linkelf.profiles.design.design_profile`) holds a circuit's
own values, limits and noise. :meth:`Profile.apply <linkelf.profiles.base.Profile.apply>` puts one over another: values replaced, limits
narrowed to their overlap, an empty overlap refused. A profile names parameters, never a block's knobs: the mapping table
(:mod:`linkelf.system.table`) takes each name to its knob, and a knob set directly is ``configure(..., settings=...)``, which is not a
profile. A value may name data held beside the profiles: a design's laser RIN and linewidth each take a number or the name of a
spectrum in :mod:`linkelf.profiles.laser_noise` (:doc:`laser_noise`).

A profile also says how its link is built. :func:`~linkelf.system.build.build_link` builds the link a profile describes: a standard's
sheet its reference link (:func:`~linkelf.system.reference.reference_link`, on the channel files given), a design profile by the
builder it names (:attr:`Profile.builder <linkelf.profiles.base.Profile.builder>`, a name, as its values are data), and a profile
that holds a link's spec (``link_spec``, :meth:`Link.to_spec <linkelf.blocks.link.Link.to_spec>`) from that spec. A design may be
built at a corner (``corner=``), as a part of the whole (``part="transmitter"``, the transmitter alone to its light, for TDECQ) and
with variants (``tx_jitter=False``, ``channels=ChannelFiles(...)``, ...); :func:`~linkelf.system.build.build_options` lists what a
profile takes, and any other keyword is refused with that list. A design's link is then configured with the same profile and run
like any other, ``run_system(configure(build_link(profile), profile), engine)``: the guide's pages on the reference designs
(:doc:`nrz_link`, :doc:`nrz_optical_link`, :doc:`pam4_pluggable`) run it in full.

An engine and ``run_system``
----------------------------

Both engines are an :class:`~linkelf.engines.base.Engine`. :func:`~linkelf.system.run.run_system` runs a configured link on one of
them. With no optimizer it evaluates the settings the blocks hold (:class:`~linkelf.engines.base.NoSearch`), unless the link's profile
is a design's that holds a search of its own (its receiver's, as the reference designs do): then it runs that search and reports
against the profile's target, its result's ``verdict``, ``target`` and ``search`` filled, and ``NoSearch(settings)`` runs it at
the settings given instead. Otherwise a search happens only when one is passed: :class:`~linkelf.engines.base.GridSearch` (every listed point, or every point the setting space
permits), :class:`~linkelf.engines.base.BayesianSearch` (a few points, chosen as it goes; its result is labelled an estimate) or
:class:`~linkelf.system.adapt.AdaptBetweenRuns` (an adapter of the link stepped between runs). What a search maximizes is an
objective: by default, in the statistical engine, the slicer margin at the detector error ratio each candidate's distribution at the
slicer leaves, the signal over the noise and interference there in dB (the figure of Equation (93A-1);
:class:`~linkelf.engines.statistical.objective.Margin`), and in the time domain the counted bit error ratio
(:class:`~linkelf.engines.timedomain.objective.Ber`).

The result is a :class:`~linkelf.system.run.SystemResult`: ``values`` (a walk's pulses, the distribution at the slicer and its CDF,
the signal and the noise and interference at the target, ``A_s`` and ``A_ni``, and the margin they give, ``margin_db``, one per package
case; a sheet's run's reports per package case; or a time-domain run's decisions and errors), ``budget`` (the noise terms at the
slicer), ``settings`` and ``link`` (what the run settled on, ready for
the next run) and ``provenance``: the engine, the profiles, the annex and its methods, the configuration's record (``config``), what
the search did (``search``: the optimizer, the objective, the points evaluated, whether the result is an estimate), and its
``warnings``. A warning there is part of the answer: an edited link, a refused reading, a setting the
run left out or a figure read coarser than the text asks is said there, and only there, for these are not raised as Python warnings
(:doc:`warnings` says how the two kinds are filtered and shown).
So is what a run takes at a value a block holds, or leaves out, where another run would do otherwise: an adapter a
sheet's run or a walk does not run (the sheet's search, or the blocks' held values, set what it would), a block that waits for a
loop's settings with no loop to send them, a crosstalk path with no transmitter, a TIA's noise that configure was not given to place,
a clock recovery the time domain does not run for want of its timing route, a data-aided DFE fed other symbols than it decides, and
a bang-bang loop whose curve may not hold where the eye is closed. Nothing computed changes with them.
:class:`~linkelf.engines.base.Provenance` says what each field holds and which run fills it.

The generic analyses
--------------------

Each takes a configured link and an engine, whatever profile built it, and reads what it needs from the link's blocks and its
profile (:mod:`linkelf.system.link_analysis`):

- :func:`~linkelf.system.link_analysis.optical_sensitivity`: an optical link's receiver sensitivity (OMA and average power at the
  target) and power margin, the light taken down before the photodiode until the bit error ratio is the profile's target;
- :func:`~linkelf.system.link_analysis.link_jitter_transfer` and :func:`~linkelf.system.link_analysis.link_jitter_tolerance`: the
  jitter transfer through a link's clock recovery, and the sinusoidal jitter it tolerates at its target against the mask its profile
  holds (``jtol_mask``; ``mask=`` otherwise);
- :func:`~linkelf.system.link_analysis.walk_ber`: a link's bit error ratio at its sampling instant, from a walk (NRZ, PAM4, PAM8);
- :func:`~linkelf.system.tdecq.run_tdecq`: a transmitter's TDECQ, on ``build_link(profile, part="transmitter")``.

The standard's text
-------------------

The statistical engine follows the standard's text where it specifies the computation, and LinkElf's documented choices where it
leaves a step open; a function's page cites the clause and equation it follows. The engine is benchmarked against the IEEE 802.3
COM reference code (:doc:`/introduction`); the forms of the few steps that code takes otherwise belong to that benchmark, not to a
study.

The statistical engine's ways in
--------------------------------

- **A sheet's link.** A link built from a whole config sheet (:func:`~linkelf.system.reference.reference_link`) goes through
  :func:`~linkelf.system.lower.lower` to the sheet's evaluator, which reads the sheet's ranges and solves what no block gives (the
  receiver's taps at each candidate). :class:`~linkelf.engines.base.GridSearch` over every point the sheet permits is the search of
  IEEE 802.3 93A.1.6. :doc:`sheet_link` is this way.
- **The pulse walk.** Any other link whose transfer curves are all linear is walked through its blocks' stages at the settings they
  hold (:func:`~linkelf.engines.statistical.walk.walk`): its pulse, the noise spectra of its sources and its jitter, to the PDF at the
  slicer and what is read from it. A walk evaluates the taps a block holds; it does not solve them. :doc:`block_link` is this way.
- **Not a link with a curve that is not linear.** A modulator's transmission, a photodiode's square law or a driver's compression
  has no pulse response, so the statistical engine refuses such a link (``NotImplementedError``), its message naming the curved
  blocks and the time-domain engine, which runs it (:doc:`time_domain`). Every optical link is such a link
  (:doc:`optical_link`).

When to use the time domain
---------------------------

The time-domain engine (:class:`~linkelf.engines.timedomain.engine.TimeDomainEngine`) runs symbols through every block's code, chunk by
chunk, and counts errors. It is the engine for what a probability and a spectrum cannot hold: loops in closed-loop mode (a clock
recovery loop, Live adaptation of the gain, the CTLE, the equalizers or the DPD), a deterministic tone such as a sinusoidal interferer,
a sequence (MLSE) detector's own decisions and error events (a walk of a link that holds one gives the figure of the MLSD reference
receiver of the draft 178A.1.10 instead, in the physical noise definitions), a precoded lane's decoded error ratio, and the captures the measurement
builders read (TDECQ, the transmitter characterization, the receiver tests), and every link with a curve that is not linear, an
optical link among them (:doc:`time_domain` says how it runs one). On a linear link the statistical engine is the one for low error
ratios, which a count of symbols cannot reach, and for fast searches.
A loop's acquisition is the time domain's alone too: the statistical engine reads a clock recovery at its lock, steady state (a
bang-bang loop on its detector's curve with the loop's own decisions, and under a drift on its orbit, the periodic state of its own
update recursion), so its start (``phase0_ui``) and a training schedule on the transmitted symbols (``train_ui``) change only how a time-domain run reaches the lock (:doc:`/blocks/clock_recovery`).

What a time-domain run holds, and what it says
----------------------------------------------

A time-domain result is a count on a sampled waveform, and four things set how far it can be read. Each is stated in the result,
and a run warns in ``provenance.warnings`` where one of them costs more than a stated limit.

- **The count's window.** Errors are counted from ``skip_ui`` on. Its default is 1,000 UI, or the link's settling where the run can
  know it and it is longer (a training schedule's length, five time constants of a clock recovery's lock or of a slow corner, a
  shaped noise or jitter stream's ramp-in), at most half the run; ``values["counted_from_ui"]`` is the first symbol counted and
  the provenance says what the default waited for. It does not follow the chunk size. A Live adaptation's convergence is not
  known before the run: give ``skip_ui`` for it. A stream shaped by a filter of F taps starts from an empty filter and gives its
  full variance from its F-th value on: a ``jitter_sources`` table on a transmitter or a sampler, read once per UI, over its
  first 4,096 UI at the default filter, a waveform's noise over 4,096 samples. A ``skip_ui`` given shorter than the longest such
  ramp raises a :class:`~linkelf.core.noise.streams.StreamRampWarning`.
  The decisions are aligned with the symbols sent by a search over the latency, which reaches as far as the link's own delays
  imply (a long section, a fiber, the equalizers' taps); a run whose decisions barely follow the symbols says so, since a delay
  that was not found looks like a closed eye.
- **The interval.** A count of independent errors has a binomial interval (:func:`~linkelf.core.analysis.measure.binomial_interval`).
  A DFE, a sequence detector or a precoder makes errors in bursts, and a count of bursts holds less than its number: at a
  dispersion of 2.9 (the variance over the mean of the errors counted) a nominal 95 % binomial interval holds the true ratio in
  76 % of runs. A run reports its own ``values["error_clustering"]`` (:class:`~linkelf.core.analysis.measure.ErrorClustering`: the
  error events and the dispersion), :func:`~linkelf.core.analysis.measure.clustered_interval` widens the interval by it (95 % in
  the same runs), and every check that says "proven" (a receiver test's BER, an error-ratio verdict, the reference designs'
  time-domain figures) takes the widened one. The jitter tolerance's stopping rule takes it on request
  (``sj_runner(..., clustered=True)``). A run needs error events to measure its dispersion, so a verdict from fewer than
  20 of them, or from an error-free run, takes the link's own where that is larger, measured where the same link errs often
  (:class:`~linkelf.engines.timedomain.error_propagation.PropagationFloor`), and an error-free pass needs that many times more
  symbols. Taken as independent, errors at the limit in bursts of 2 on average would pass so with probability 0.10 (0.25 with bursts
  of 3.3) against the nominal 0.01. A link whose errors cannot propagate (a slicer, a DFE given the symbols sent) keeps D = 1 and runs
  nothing more.
- **The samples per UI.** The engine's default is 32. A transmitter's jitter moves each symbol by an offset that falls between
  two samples, placed by a linear blend of the two whole-sample shifts, and a sampler reads between samples by its interpolator.
  The blend's error is set by the pulse's curvature against its slope where it is read, not by the rise time alone:
  :func:`~linkelf.core.analysis.sampling.hold_jitter_error` estimates it on the link's own pulse, as each sample's error over the
  jitter's noise and over the cursor, and the run notes it in its provenance. Against the exact waveform of a Gaussian edge and
  one pole (edges of 0.15 to 0.6 UI, jitter of 0.01 and 0.05 UI RMS, both modes) each sample's error at the eye's centre was 0.2 to
  1.1 % of the cursor at 8 samples per UI, 0.09 to 0.33 % at 16, 0.03 to 0.07 % at 32 and 0.009 to 0.016 % at 64; the estimate was
  within 0.86 to 1.01 of that on edges of 0.3 UI and slower, and as low as half of it on the sharpest edge at the larger jitter.
  Under 32 samples per UI a run whose link carries transmitter or
  sampler jitter warns, with the estimate and the setting to change. Rational filters run by the bilinear transform with no
  prewarping (the CTLE prewarps at :math:`f_b / 2`): one pole at 0.5 :math:`f_b` is within 0.057 dB of its analog gain up to
  :math:`f_b / 2` at 8 samples per UI, 0.014 dB at 16 and 0.004 dB at 32 (:class:`~linkelf.blocks.linear.RationalFilter`).
- **Curves and noise.** A transfer curve that is not linear acts on each sample at the grid's rate, with no oversampling before
  it and no filter after it, so the harmonics it makes above half the sample rate fold back into the band. For a tanh at the 100G
  pluggable's driver point (2 % THD at the full swing, after a 45 GHz Bessel-Thomson response) the products that fold back below
  :math:`f_b` are 5e-6 of the outer level at 8 samples per UI, 9e-8 at 16 and none at 32, far under what the grid costs the
  driver's own filter (0.9 %, 0.2 % and 0.04 % against 64 samples per UI); a hard limiter, or a curve on a waveform that fills
  the band, folds more. A block's input-referred noise does not pass through the block: its density is referred to the
  block's output through the block's own response and a shaped stream is added there, so the block's pole shapes it but its
  curve does not compress it (:doc:`/blocks/tia`). A photodiode's shot noise is drawn from the unfiltered current and passes the
  diode's pole with the signal (:doc:`/blocks/photodetector`).

What a run drops it says: jitter clipped at a block's ``max_offset_ui`` (with the UIs clipped), jitter defined on edges given to a
pulse-mode transmitter, a network section whose cut drops a tail above 0.05 of its pulse's cursor, a noise a block declares and no
process view draws, a ``Stimulus.seed`` (a run's one seed is ``run(seed=...)``), and a count on a number of levels that is not a
power of two, refused before the run.
