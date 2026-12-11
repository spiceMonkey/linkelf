Build a link from blocks
========================

A link of one's own design is built from blocks, configured, and run on either engine at the settings its blocks hold; a search is
then one more argument. The example (:ref:`sphx_glr_auto_examples_guide_plot_guide_block_link.py`) is a PAM4 link at 53.125 GBd: a
transmitter with a three-tap FFE, a 250 mm board trace, a CTLE with seven DC gains, receiver noise, a sampler and a decision block.

Build and configure
-------------------

Each block takes its name and the time grid (:class:`~linkelf.core.types.TimeBase`: the unit interval and the samples per UI), and
:meth:`Link.chain <linkelf.blocks.link.Link.chain>` connects them in signal order. A design profile gives what the run reads by name,
here the number of levels; ``configure`` gives the configured link:

.. literalinclude:: ../examples/guide/plot_guide_block_link.py
   :language: python
   :start-at: M = 16
   :end-before: # %%

The trace is an S-parameter block. A run cascades adjacent S-parameter blocks into one network section, closed by its terminations,
and converts it once (:doc:`/blocks/networks`), with the truncation its profile sets
(:func:`~linkelf.profiles.design.section_rules`, a design profile keeps the slow tail to 1e-5 of the pulse's peak, at
most 4096 UI; a standard profile, 1e-3 or its sheet's own threshold). :meth:`Link.with_sections <linkelf.blocks.link.Link.with_sections>` builds the same
sections by hand only when it is given those rules: with none it truncates as with no profile, at 1e-3, and a link that already holds
its sections runs with them. The example's last part builds the trace's section both ways; with the profile's rules its margin is the
run's to the bit:

.. literalinclude:: ../examples/guide/plot_guide_block_link.py
   :language: python
   :start-at: run_margin = run_system(
   :end-before: # %%

Both engines at the settings held
---------------------------------

``run_system(conf, StatisticalEngine())`` walks the blocks' stages at the settings they hold and gives the distribution of the noise
and interference at the slicer (``values["pdf"]`` and ``values["cdf"]``), the signal and the noise and interference at the target
(``values["A_s"]``, ``values["A_ni"]``) and the margin between them in dB (``values["margin_db"]``, the figure of Equation (93A-1)),
with the pulse at the sampler (``values["pulses"]``) and the sample it read (``values["cursor"]``). For an NRZ link
:func:`~linkelf.system.link_analysis.walk_ber` reads the bit error ratio from the walk (:doc:`nrz_link`; tutorial 2).
``run_system(conf, TimeDomainEngine(), stimulus=...,
n_symbols=...)`` runs the symbols and counts the errors (``values["errors"]``); its seed makes it repeatable. The example's two
helpers do both, and set the decision block from the walk's pulse:

.. literalinclude:: ../examples/guide/plot_guide_block_link.py
   :language: python
   :pyobject: with_slicer

The example's sampler starts one UI after the trace's delay, so that its first walk reads the pulse. A walk sampled before the
signal arrives reads a signal amplitude near zero, and its margin is near -150 dB; the PDFs' bin, 0.1 % of that amplitude, is then held
at a floor, a millionth of the pulse's peak, so the PDFs span millions of bins. Their convolutions are then taken by
FFT, and the walk still takes seconds (0.8 s on a 120 mm trace and 2.5 s on 250 mm, where the direct sums took 6.5
and 9.4 s, against a hundredth of a second at the pulse's peak). The run's ``provenance.warnings`` says that the bin was held at the floor,
how many bins the PDFs span, and asks whether the sampling instant is far from the main cursor: a walk's warnings are not raised as
Python warnings, so read them. They also say what a walk takes at a value a block holds where a time-domain run would do otherwise
(an adapter, a block waiting for a loop's settings), and what it leaves out (:doc:`objects`).

A block's taps are a setting it holds. A walk evaluates them and does not solve them (a sheet's run solves the receiver's taps at every
candidate, :doc:`sheet_link`); here they are set by zero forcing from the pulse, and an adapter of the link can set them in the time
domain (:doc:`/blocks/equalizer_adaptation`).

Search the settings
-------------------

An optimizer is passed by name, with the knobs it may move in the link's own names, ``"block.knob"``:

.. literalinclude:: ../examples/guide/plot_guide_block_link.py
   :language: python
   :start-at: phases = [
   :end-before: both("chosen, no DFE"

:class:`~linkelf.engines.base.GridSearch` evaluates every listed point, a product of the knobs' values, and keeps the first best.
:class:`~linkelf.engines.base.BayesianSearch` evaluates a few, chosen as it goes, and its record
says the result is an estimate. In the time domain the same call searches by the counted bit error ratio. The result's ``settings``
and ``link`` are what the search chose, and ``provenance.search`` what it did: the optimizer, its objective, the points evaluated.
:func:`~linkelf.system.config.at_settings` gives a configured link at any other settings, which is how the example puts the DFE's taps
on the chosen link and runs it in both engines again.

Further
-------

- Function pages: :doc:`/api/blocks.link`, :doc:`/api/blocks.base`, :doc:`/api/system.config`, :doc:`/api/system.run`,
  :doc:`/api/engines.base`, :doc:`/api/engines.statistical.walk`, :doc:`/api/engines.timedomain.engine`.
- Examples: :ref:`sphx_glr_auto_examples_guide_plot_guide_block_link.py`, :ref:`sphx_glr_auto_examples_profiles_plot_run_system.py`
  (a search over the sampling phase, grid and Bayesian), :ref:`sphx_glr_auto_examples_td_plot_td_engine.py` (crosstalk, noise and
  jitter in the time domain), :ref:`sphx_glr_auto_examples_td_plot_adaptation.py` (adaptation loops in closed-loop mode).
- Every block, with its knobs, its equations and what each engine does with it: :doc:`/blocks/index`.
