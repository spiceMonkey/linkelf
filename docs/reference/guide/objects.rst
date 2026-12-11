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
laser (``Link.chain(..., feeds={"mzm.carrier": [laser]})``). A link is data: a setting changed with keys ``"block.knob"``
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
profile.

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
run left out or a figure read coarser than the text asks is said there, and only there, for these are not raised as Python warnings.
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
- :func:`~linkelf.system.link_analysis.walk_ber`: an NRZ link's bit error ratio at its sampling instant, from a walk;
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
- **The pattern path.** A link with any other curve, a modulator's transmission, a photodiode's square law or a driver's compression,
  is taken by its symbol patterns (:func:`~linkelf.engines.statistical.patterns.pattern_walk`): a noiseless pass of the blocks over every
  pattern of a window, then each pattern's own noise. ``nonlinear="linearized"`` gives the small-signal screen instead, labelled
  approximate. :doc:`optical_link` is this way.

When to use the time domain
---------------------------

The time-domain engine (:class:`~linkelf.engines.timedomain.engine.TimeDomainEngine`) runs symbols through every block's code, chunk by
chunk, and counts errors. It is the engine for what a probability and a spectrum cannot hold: loops in closed-loop mode (a clock
recovery loop, Live adaptation of the gain, the CTLE, the equalizers or the DPD), a deterministic tone such as a sinusoidal interferer,
a sequence (MLSE) detector's own decisions and error events (a walk of a link that holds one gives the figure of the MLSD reference
receiver of the draft 178A.1.10 instead, in the physical noise definitions), a precoded lane's decoded error ratio, and the captures the measurement
builders read (TDECQ, the transmitter characterization, the receiver tests). The statistical engine is the one for low error ratios, which a count of symbols cannot reach, and for fast searches.
A loop's acquisition is the time domain's alone too: the statistical engine reads a clock recovery at its lock, steady state (a
bang-bang loop on its detector's curve with the loop's own decisions, and under a drift on its orbit, the periodic state of its own
update recursion), so its start (``phase0_ui``) and a training schedule on the transmitted symbols (``train_ui``) change only how a time-domain run reaches the lock (:doc:`/blocks/clock_recovery`).
