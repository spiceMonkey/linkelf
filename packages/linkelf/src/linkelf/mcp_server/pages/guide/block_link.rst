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

.. code-block:: python

   M = 16
   tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=M)
   tx = PamTransmitter("tx", tb, n_levels=4, amplitude_v=0.4, ffe_taps=(-0.08, 0.84, -0.08), jitter_rj_ui=0.01)
   trace = BoardNetwork("trace", 250.0, 100.0, [0.0, 3.8206e-4, 9.5909e-5], 5.79e-3)
   gains = np.arange(-12.0, 1.0, 2.0)                                            # seven DC gains, -12 to 0 dB
   ctle = Ctle("ctle", tb, CtleStage(21.25e9, 21.25e9, 53.125e9, tuple(gains)), index=6)
   noise = NoiseAdder("rx_noise", (NoiseSource.voltage("rx_thermal", f_hz=[0.0, 1 / tb.dt_s / 2], psd_v2_per_hz=[1e-18, 1e-18]),), tb)
   delay = trace.length_mm * trace.tau_ns_per_mm * 1e-9                         # the trace's delay, 1.45 ns
   link = Link.chain(tx, trace, ctle, noise, Sampler("sampler", tb, phase_samples=float(tx.delay_samples + round(delay / tb.dt_s) + M)),
                     DecisionFeedback("dfe", pam_levels(4), tb))
   # No clock recovery follows this transmitter's jitter, so each run says so with an UntrackedJitterWarning: the run counts all
   # of the jitter, its slow part too, as a receiver without a clock recovery would see it.
   PAM4 = design_profile("pam4", values={"n_levels": 4})
   conf = configure(link, PAM4)
   stat, td = StatisticalEngine(), TimeDomainEngine()

The trace is an S-parameter block. A run cascades adjacent S-parameter blocks into one network section, closed by its terminations,
and converts it once (:doc:`/blocks/networks`), with the truncation its profile sets
(:func:`~linkelf.profiles.design.section_rules`, a design profile keeps the slow tail to 1e-5 of the pulse's peak, at
most 4096 UI; a standard profile, 1e-3 or its sheet's own threshold). :meth:`Link.with_sections <linkelf.blocks.link.Link.with_sections>` builds the same
sections by hand only when it is given those rules: with none it truncates as with no profile, at 1e-3, and a link that already holds
its sections runs with them. The example's last part builds the trace's section both ways; with the profile's rules its margin is the
run's to the bit:

.. code-block:: python

   run_margin = run_system(best.link, stat).values["margin_db"][0]
   for name, sectioned in (("the profile's rules", best.link.link.with_sections(rules=section_rules(PAM4))),
                           ("no rules", best.link.link.with_sections())):
       cut = sectioned.blocks["trace"].truncation
       margin = run_system(configure(sectioned, PAM4), stat).values["margin_db"][0]
       print(f"with_sections, {name:20s} {cut.length_ui:6.0f} UI of response kept; margin {margin:.3f} dB (the run's: {run_margin:.3f} dB)")
       assert (margin == run_margin) == (name != "no rules")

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

.. code-block:: python

   def with_slicer(conf, n_taps=0):
       """The decision block set from the walk's pulse: its levels at the cursor, and ``n_taps`` DFE taps that cancel the first
       post-cursors (zero forcing)."""
       w = run_system(conf, stat)
       h, c = w.values["pulses"]["through"], w.values["cursor"]
       return at_settings(conf, {"dfe.levels_v": h[c] * pam_levels(4), "dfe.taps": tuple(h[c + M * np.arange(1, n_taps + 1)] / h[c])})

The example's sampler starts one UI after the trace's delay and the transmitter's hold, so that its first walk reads the pulse.
A sampler placed by hand must include the transmitter's half-UI hold (:attr:`PamTransmitter.delay_samples
<linkelf.blocks.transmitter.PamTransmitter.delay_samples>`, the same with the jitter on or off): ``Link.chain`` and
``Link.replace`` place nothing, so a phase stated for an undelayed hold samples half a UI early. A walk sampled before the
signal arrives reads a signal amplitude near zero, and its margin is near -150 dB; the PDFs' bin, 0.1 % of that amplitude, is then held
at a floor, a millionth of the pulse's peak, so the PDFs span millions of bins. Their convolutions are then taken by
FFT, and the walk still takes seconds (0.8 s on a 120 mm trace and 2.5 s on 250 mm, where the direct sums took 6.5
and 9.4 s, against a hundredth of a second at the pulse's peak). The run's ``provenance.warnings`` says that the bin was held at the floor,
how many bins the PDFs span, and asks whether the sampling instant is far from the main cursor: a walk's warnings are not raised as
Python warnings, so read them. They also say what a walk takes at a value a block holds where a time-domain run would do otherwise
(an adapter, a block waiting for a loop's settings), and what it leaves out (:doc:`objects`).

The pulse a walk reads is formed over a span, in UI from the transmitter's start, and what the link's response holds past the span
is not in the figure. The span follows the link: the walk follows the response as far as the blocks say it reaches (a delay, the
slowest time constant of each rational filter, an Rx FFE's taps after its cursor), further while the response's own decay says
more than a tenth of the tolerance lies past that, and takes the shortest span past which the
response adds to at most 0.1 % of the pulse's peak (:data:`~linkelf.blocks.paths.PULSE_TOLERANCE`;
:func:`~linkelf.blocks.paths.path_pulse`), and of the main cursor where the sampler decides. A link whose response has ended within its FIRs' own span, 64 UI at least, keeps that span;
a CTLE's shelf at f_b / 400 asks for about 400 UI, a high-pass of 128 UI for about 890, a delay of 60 UI for about 130. The result
says what was used and what it leaves (``values["spans"]``, a :class:`~linkelf.blocks.paths.PulseSpan` per path: the span, its
rule, and the sum and the RMS of the cursors past it over the main cursor), and the option ``span_ui`` sets it: a number of UI,
with a warning in ``provenance.warnings`` where that leaves more than the tolerance (the link's own span given back as a number
is the same pulse and says nothing), or ``"firs"`` for the FIRs' own span. A response that has not died out 4096 UI past the FIRs,
whether its slow tail is a rational filter's or a measured response's, is cut there and said, and so is a delay longer than what
was followed. A link
a whole sheet configured keeps the FIRs' span, as its sheet's run cuts its responses (:doc:`sheet_link`). A corner far slower than
any span (an AC coupling's) is a :class:`~linkelf.blocks.linear.SlowCorner`: a walk takes its wander as noise, by the pulse's DC sum.
A link with a curve that is not linear has no pulse: the statistical engine refuses it, and it runs in the time domain
(:doc:`time_domain`).

A walk takes a transmitter's jitter as the block holds it. A transmitter that moves its transitions (``jitter_mode="edge"``, the
default) is taken through its own kernel: each edge moves the step response, the random offsets by their correlation
from UI to UI and the bounded ones by their exact law, and the error ratio is read given the symbols, the edges nearest the
sampling instant moved exactly. One that moves each symbol's pulse (``jitter_mode="pulse"``, the standard's per-symbol model) is
taken by each symbol's own term, the pulse's slope times the symbol's offset. Under a sequence detector the walk keeps that term
for an edge-mode transmitter too, which reads low where the jitter is fast against the symbol rate (0.55 to 0.80 of a time-domain
run's jitter noise for white jitter), and raises :class:`~linkelf.engines.statistical.walk.EdgeJitterSlopeWarning`, naming the
block, with the same words in the run's ``provenance.warnings`` (:doc:`jitter`).

A block's taps are a setting it holds. A walk evaluates them and does not solve them (a sheet's run solves the receiver's taps at every
candidate, :doc:`sheet_link`); here they are set by zero forcing from the pulse, and an adapter of the link can set them in the time
domain (:doc:`/blocks/equalizer_adaptation`).

Search the settings
-------------------

An optimizer is passed by name, with the knobs it may move in the link's own names, ``"block.knob"``:

.. code-block:: python

   phases = [float(peak + k) for k in range(-M // 2, M // 2, 2)]
   best = run_system(conf, stat, optimizer=GridSearch({"ctle.index": list(range(gains.size)), "sampler.phase_samples": phases}))
   s = best.provenance.search
   print(f"{s.optimizer}: {s.evaluated} points by {s.objective}; CTLE {gains[best.settings['ctle.index']]:.0f} dB, "
         f"phase {best.settings['sampler.phase_samples'] - peak:+.0f} samples from the peak")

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
