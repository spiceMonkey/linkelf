Introduction
============

LinkElf is a workbench for the architecture of high-speed serial links, electrical and optical (intensity modulation, direct
detection). Standards are data, as profiles, not code; the ones it ships are the IEEE 802.3 PMDs at 100 Gb/s and 200 Gb/s per lane,
and other standards and rates are added the same way.

It was built to analyse a link both statistically and in the time domain, in one framework and on one description of the link, with
an accuracy that is measured rather than assumed. The statistical analysis reaches the low error ratios a link is judged at; the
time-domain analysis runs what a probability cannot hold. The accuracy is anchored on COM: the IEEE 802.3 COM reference code, which
computes the channel operating margin of Annexes 93A and 178A, is the benchmark the statistical engine is measured against, and the
two engines are measured against each other where both can count. And it is meant to be driven directly by engineers and by AI
agents alike: it is plain Python, a link and a standard are data, every result says how it was made, and a run that cannot do what
it is asked refuses and says why.

On that one model of a link it serves two kinds of work:

- **Studying a design.** A link of one's own: a transmitter, a channel, an equalizer, a clock recovery, a laser and a fiber, each with
  the values of a circuit, run on either engine and swept over its settings to see what each one buys: the distribution at the
  slicer, the eye, the error ratio, a loop's lock and the jitter it leaves.
- **Judging a PMD.** A physical medium dependent sublayer (PMD) of IEEE 802.3, a 100GBASE-KR1 backplane lane or a 200GBASE-DR4 fiber
  lane, is a list of requirements: a transmitter's levels, equalizer and jitter, a channel's loss (and, where the clause sets its
  requirement so, its channel operating margin, COM), a receiver's tolerance of interference and jitter, an optical transmitter's
  TDECQ. LinkElf holds each PMD's list as data, a builder judges each row against the clause's limit, and a compliance report
  gathers the rows into one verdict.

The ideas
---------

**A link is built from blocks.** A block is one thing modelled: a transmitter, an S-parameter network, a CTLE, a sampler, a DFE, a
laser, a fiber, a photodiode. Each declares its signal path as a few ordered stages of four kinds, a filter (a response with memory),
a transfer curve (the output as a function of the input), a source (symbols, noise, jitter or light) and a decision (the sampling
instant, the slice, the loops), and that declaration is all an engine needs to know of it. A link is a small graph of named blocks:
the through path in signal order, the crosstalk paths that join it, and side chains such as a laser feeding a modulator. A link is
data: a setting changed by name, a block replaced, the whole written to JSON and read back.

**Standards and designs are profiles.** A profile is data, not code: named parameters, each with its value and its source (a table
of a clause, a cell of a COM config sheet, a design's own reason), limits on what a search may try, and declared noise. A standard
profile holds a clause's values; a design profile holds a circuit's; one applied over the other replaces values and narrows limits.
A profile names parameters, never a block's knobs: a mapping table takes each name to the knob it sets. A profile also says how its
link is built: ``build_link(profile)`` builds a standard's reference link or a design's link, at a corner, as a part (a transmitter
alone) or with a variant; ``configure`` puts the profiles on a link and gives a configured link, with a record of what changed; and
``run_system`` runs it, by a design profile's own search where it holds one. A reference design is a profile and nothing else: no
function of the framework is named for one.

**Two parts: the framework and the profiles.** The framework (the blocks, the shared functions, the two engines and the system
tools) names no standard: its names say what a thing does, and its docstrings cite the clause a method follows. The profiles hold
the standards, their clauses and tables, the sheets' values and the designs, as data. A compliance check is one call that loads a
PMD's profile and runs the tests its list names (:doc:`guide/judge_pmd`).

**One configured link, two engines.** The same configured link runs on either engine:

- the *statistical engine* takes the link's pulse response, the spectra of its noise and its jitter to the probability density of
  the noise and interference at the slicer, by the method of IEEE 802.3 Annexes 93A and 178A for a linear link, and reads from it
  the bathtub, the eye at any probability, the bit error ratio at the slicer and the margin at a target. It reaches the low error
  ratios a link is judged at (1e-12 and below), which no count of symbols can, and it is fast, so it is also the engine for
  searches. It judges links whose curves are all linear: a link with a curve that is not, a modulator's cosine or a photodiode's
  square law, has no pulse response, and the statistical engine refuses it, naming the time-domain engine.
- the *time-domain engine* runs symbols through every block's code, chunk by chunk, with the noise drawn, and counts the errors. It
  runs what a probability cannot hold: every link with a curve that is not linear, an optical link among them, loops that close
  (clock recovery, adaptation), a loop's acquisition, a sequence detector's own decisions, a deterministic interferer, and the
  waveforms the measurement builders read (:doc:`guide/time_domain`).

**Why two engines.** Each sees what the other cannot. A distribution holds every pattern of symbols at once, each at its
probability, so the statistical engine reads a tail at 1e-15 as readily as one at 1e-3 and evaluates a setting in a fraction of a
second; but it reads a loop only at its lock, and each decision as if the decisions before it were right. The time domain runs the
receiver as it runs: a loop locks and wanders, an adapter converges, a wrong decision fed back by the DFE makes the next one likelier,
a part that is not linear takes the waveform as it is, and the jitter is measured where the decisions are made; but a count reaches
only the error ratios a run's length can, far above 1e-12. On the same configured link each checks the other where both can count,
and each answers where the other cannot.

**One declaration, read by both.** A block declares its stages once, and each engine reads that declaration its own way. The
statistical engine is fed the stages' responses as a pulse response, the sources' noise as spectra and the jitter in UI, and carries
them to the slicer. The time domain is fed streams: the symbols, the noise drawn from the same spectra and the jitter as offsets of
each instant, passed chunk by chunk through the same stages, each block's filter and then its curve. A transfer curve that is not
linear the time domain takes sample by sample, on the signal and its noise together; the statistical engine, whose pulse holds only
linear curves, leaves such a link to it. No block is written twice, so both engines run one model.

**Each engine is checked.** The statistical engine is benchmarked against the IEEE 802.3 COM reference code: run on the same sheets
and channel files, with the reference code's forms of a few steps put back for the benchmark alone, it gives the reference code's
results on 104 of 104 recorded cases, every reported field. The two engines are checked against each other on the same linear links (the statistical engine's distributions against
the time domain's counts), against closed-form answers (Gaussian noise alone, shot noise, a fiber's dispersion), and against the
standard's text, read independently of the code. The checks run before every change; each block's page says how the block was
validated and what it leaves out.

.. figure:: /auto_examples/tutorials/images/sphx_glr_plot_tutorial_2_blocks_two_engines_001.png
   :width: 100%
   :alt: The pulse at a link's sampler, and the bit error ratio against the receiver's noise from both engines

   One link of blocks in both engines, from :doc:`tutorial 2 </auto_examples/tutorials/plot_tutorial_2_blocks_two_engines>`: the
   pulse the statistical engine walks to the sampler (left), and its bit error ratio against the receiver's noise beside the time
   domain's counts with their 99 % intervals (right). Where a count can reach, the two agree; below it, only the statistical
   engine answers.

**The engine follows the standard.** The statistical engine follows the standard's text where it specifies the computation, and
LinkElf's documented choices where it leaves a step open. Its main figure is ``margin_db``, the slicer margin at the detector error
ratio: the signal over the noise and interference at the target, by the annexes' method.

**Where COM enters.** COM, the channel operating margin, enters LinkElf in three ways: as the benchmark above; as an input, since a
COM configuration sheet is one source of a standard's parameters, read into a standard profile beside the clause's own tables; and as
a clause's own requirement or method: a channel's COM where a clause sets the channel's requirement in it (Annexes 120F and 176C,
Clauses 162, 163, 178 and 179), which the compliance report judges as that standard's requirement, and the COM to which a receiver's
interference tolerance test calibrates its noise. LinkElf's own answers are the distributions, the eyes, the error ratios and the
slicer margin of a link; a user who holds a COM figure compares it with LinkElf's themselves.

Which engine for what
---------------------

.. list-table::
   :header-rows: 1
   :widths: 46 54

   * - To find
     - Use
   * - A standard's reference link from its config sheet: the distribution at the slicer, the eye, the error ratio and the slicer
       margin, the figure a channel's row takes where the clause requires COM
     - The statistical engine, with the sheet's search (:doc:`guide/sheet_link`)
   * - The distribution at the slicer, the eye or the bit error ratio of a link of blocks at its settings, or a search over them
     - The statistical engine's walk of the blocks (:doc:`guide/block_link`)
   * - The same for a link that is not linear: a modulator, a photodiode, a driver that compresses
     - The time-domain engine's count (:doc:`guide/time_domain`, :doc:`guide/optical_link`)
   * - An error count, the eye, the waveform at a stage, a loop's acquisition, adaptation that runs
     - The time-domain engine (:doc:`guide/block_link`, :doc:`guide/nrz_link`)
   * - A clock recovery's lock, jitter transfer and jitter tolerance
     - Both: the statistical engine at the loop's lock, the time domain closed loop (``link_jitter_transfer``,
       ``link_jitter_tolerance``; :doc:`guide/nrz_link`)
   * - An optical link's receiver sensitivity and power margin
     - The time-domain engine, counted (``optical_sensitivity``; :doc:`guide/nrz_optical_link`, :doc:`guide/pam4_pluggable`,
       :doc:`guide/siph_pluggable`, :doc:`guide/mrm_cpo_link`)
   * - A PMD's requirements, judged
     - The builders of :mod:`linkelf.system` and the compliance report (:doc:`guide/judge_pmd`)

What it does not do yet
-----------------------

- Common-mode signals and the common-mode requirements of the electrical PMDs are not modelled, nor the MDI's mechanical
  requirements; a compliance report marks those rows outside its scope, and marks as waiting for text the rows whose clause text
  is not at hand.
- A phase-locked loop enters as a jitter reference (its spectrum), not as a loop either engine runs.
- The statistical engine reads a loop at its lock, in its steady state; how a loop gets there (its start, a training schedule) is
  the time domain's alone.
- A walk evaluates the taps a block holds and does not solve them; a sheet's run solves the receiver's taps as the annex does, and
  an adapter adapts them in the time domain.
- What each engine does with a block, and what it refuses, is on that block's page.
- LinkElf takes Python 3.11 to 3.13. It is developed and tested on 3.13 on macOS, and runs on Windows; it is written to run on Linux
  too.

How this manual is laid out
---------------------------

- **Tutorials** (:doc:`tutorials/index`): seven lessons in order, each a script that runs when this manual is built, from a
  standard's reference link read by the statistical engine to a design profile of one's own. Each page downloads as a Jupyter
  notebook and as a Python file.
- **User guide** (:doc:`guide/index`): installing, the main objects, and one page per task, such as running a standard's sheet as
  a link, building a link from blocks, judging a PMD.
- **Building blocks** (:doc:`blocks/index`): one page per block: what it models, its equations, every knob, what each engine does
  with it, how it was validated and what it leaves out.
- **Functions**: one page per module of ``linkelf``, by layer: the core (signal, noise, analysis), I/O, blocks, engines, profiles
  and system, plots. Each function gives its syntax, its arguments, the clause and equation it implements, and examples that run
  when this manual is built.
- **Examples** (:doc:`auto_examples/index`): the gallery of every executed example, the tutorials and the guide's among them.

About the project
-----------------

LinkElf is released under the BSD 3-Clause License. It is an independent project, not affiliated with, sponsored or endorsed by
the IEEE or its 802.3 working group; IEEE is a registered trademark of The Institute of Electrical and Electronics Engineers,
Incorporated. This manual cites the standards by clause and equation and paraphrases them; it does not reproduce their text, and
checking a clause needs a copy of the standard. Values taken from IEEE P802.3dj, a draft, are cited to the draft and may change
before the standard is approved.
