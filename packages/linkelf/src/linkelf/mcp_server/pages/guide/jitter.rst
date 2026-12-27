Jitter: where each number goes
==============================

A link's jitter can be stated in many places: a lumped random or dual-Dirac figure on a clock, the mechanisms behind it (a
duty-cycle distortion, a bounded jitter, tones, a drift), a timing spectrum from a phase-noise profile or a supply, a driver's
data-dependent jitter, a crosstalk path's own transmitter. Each number is taken once, in every mode and by both engines, or the run
says that it is not: a run reports what it leaves out, or takes in another form than the block states, through its warnings. This
page says where each number goes, what each engine does with it, and what each warning means.

The transmitter's two modes
---------------------------

A transmitter's jitter moves its held waveform UI by UI, each by its own offset, in one of two ways
(:class:`~linkelf.blocks.transmitter.PamTransmitter`, ``jitter_mode``):

- **Edge** (the default): each transition moves by its own offset, as a driver on a jittered clock moves it. A jitter measured on
  the output's edges returns the one stated, and nothing moves between equal symbols.
- **Pulse**: each symbol's whole one-UI pulse moves by its own offset. This is the standard's per-symbol model of the jitter's
  voltage noise (IEEE Std 802.3 Equation (93A-28)), not what a driver does: a crossing between levels a_(k-1) and a_k moves by
  (a_k tau_k - a_(k-1) tau_(k-1)) / (a_k - a_(k-1)), so a white jitter reads 0.707 of its RMS on NRZ edges, and an edge's jitter
  at frequency f is passed by abs(cos(pi f / f_b)). A sheet's reference link and a clause's pattern generator state it, so their
  figures stay the standard's. The NRZ reference design states edge mode.

The two are one waveform for jitter slow against the symbol rate (a shaped slow timing spectrum, a low-frequency tone, a drift) and
differ for fast jitter, most for the white per-UI jitter that ``jitter_rj_ui`` and ``jitter_dd_ui`` draw. Jitter defined on
edges, a duty-cycle distortion or a driver's ``ddj_ui``, is described by edge mode.

Four rules
----------

1. **One home per jitter.** A jitter belongs to one clock and is stated once: on the transmitter
   (:class:`~linkelf.blocks.transmitter.PamTransmitter`), on the receiver's sampler (:class:`~linkelf.blocks.receiver.Sampler`), or
   on a crosstalk path's transmitter. The same figure at two levels (a dual-Dirac beside the mechanisms it lumps, a random jitter
   beside a white or profile timing source, two duty-cycle distortions), or the same input on both clocks, is warned as
   :class:`~linkelf.blocks.transmitter.JitterDoubleCountWarning`. Both are applied: the warning only says that, if they are one
   jitter, it is counted twice.
2. **One band.** A clock read once per UI sees its timing spectrum from 0 to half the symbol rate. A table that runs past it is
   folded into that band (:func:`~linkelf.core.noise.jitter.fold_to_band`): the jitter per UI keeps the whole table's variance, in
   the time domain's generators and in the walk alike. The block says how much lay above
   (:class:`~linkelf.core.noise.jitter.JitterBandWarning`).
3. **Tracking once.** With a clock recovery on the link, the jitter of both clocks goes through the loop's error transfer, once.
   A figure that is already tracked (a sheet's ``sigma_RJ`` and ``A_DD``, a transmitter characterization's J_RMS) is the jitter
   left after a reference receiver's clock recovery: give it where no loop tracks it again.
4. **A stated receiver clock.** With no clock recovery on the link, the sampler's phase is the one stated, its jitter the one stated,
   and the transmitter's jitter reaches the decision untracked, its slow part counted in full. A run says so with an
   :class:`~linkelf.core.noise.jitter.UntrackedJitterWarning` naming the transmitter (the through path's, or a crosstalk path's).
   A receiver's clock recovery always tracks, so a later release takes a jitter transfer in this mode too: one given with the
   clock, or the profile's reference clock recovery's. A figure already tracked (rule 3) is right as it is here, and the run says
   nothing of it: a sheet's ``sigma_RJ`` and ``A_DD`` on its transmitter, and a compliance builder's own runs, whose transmitter
   states the clause's stress.

Each input, each engine
-----------------------

.. list-table::
   :header-rows: 1
   :widths: 22 26 30 22

   * - Input
     - Time domain
     - Walk (statistical engine)
     - Warned when
   * - ``jitter_rj_ui``
     - drawn per UI, Gaussian
     - edge mode: through the transmitter's kernel, the step's slope at each edge with the offsets' correlation, the error ratio
       given the symbols; pulse mode: the slope term, sigma_x times the norm of the pulse's slope h_J, times the RMS
     - beside a white or profile source on the same clock
   * - ``jitter_dd_ui``
     - drawn per UI, two lines
     - edge mode: its exact law per edge, through the kernel; pulse mode: a dual-Dirac on the slope, in the interference's PDF
     - beside mechanisms it lumps, or a timing spectrum
   * - ``jitter_sources`` (a spectrum)
     - drawn with its spectrum; folded past f_b / 2
     - its variance from 0 to f_b / 2 (folded), into the random term
     - past f_b / 2; a PLL's supply held twice is refused
   * - a tone (``PeriodicJitter``)
     - drawn with its phase
     - at its peak in the walk's PDF and margin, the annexes' dual-Dirac form (not a bound: in edge mode on a one-pole link it read
       0.92 and 0.49 of the time domain's count at 1e-3 for a tone of 0.1 and 0.25 UI); the error ratio reads the largest tone a
       clock recovery leaves by its arcsine law, over its phase (both modes; 0.96 to 1.00 of the same counts); a tone on both
       clocks at one frequency, every phase given, is combined by phase
     - on both clocks without a phase (taken at the bound)
   * - ``DutyCycle``, ``BoundedJitter``
     - drawn per UI
     - edge mode: their exact law per edge, through the kernel; pulse mode: the moved pulses, at the symbols or with one tap; at
       the sampler, the moved pulses (the kernel ahead of an Rx FFE); otherwise left out
     - two duty-cycle distortions on one clock; left out
   * - a drift (``FrequencyOffset``, ``SpreadSpectrum``)
     - the sampler's phase moves
     - followed by the clock recovery; with none, left out
     - left out
   * - ``ddj_ui``
     - drawn from the levels' transitions
     - left out
     - beside a dual-Dirac; left out
   * - a crosstalk path's transmitter's jitter
     - drawn on its own clock
     - through its own pulse at the path's phase, to first order, untracked by the victim's loop
     - its drift or data-dependent jitter left out
   * - a clock recovery's ``noise``
     - not drawn
     - not weighed
     - always (:class:`~linkelf.blocks.noise.BlockNoiseNotTakenWarning`)

The walk's slope term is first order: on a short link at 32 samples per UI it reads 0.97 to 0.99 of the time domain's jitter noise
for random and dual-Dirac jitter on either clock in pulse mode. An edge-mode transmitter's jitter goes through its own kernel, the
step response at each edge, with the error ratio read given the symbols and the edges nearest the instant moved exactly
(the notes of :mod:`~linkelf.engines.statistical.walk`, "A transmitter's jitter"); an edge's random offset read exactly is read
where its dual-Dirac and a tone put the edge, one move. Under a clock recovery the transmitter's random offsets are correlated and
stay Gaussian at the unmoved instant beside the exact dual-Dirac, which reads low as the error ratio falls (on a one-pole link 0.94
of the time domain's count at 5e-9 for KR4's 0.05 UI with 0.01 UI RMS). Under a sequence detector the walk keeps the slope term,
which reads low for an edge-mode transmitter's jitter fast against the symbol rate, 0.55 to 0.80 of the time domain on the links
measured, and says so (:class:`~linkelf.engines.statistical.walk.EdgeJitterSlopeWarning`).

A tone a clock recovery leaves has one phase for every symbol: at any UI its offset follows the arcsine law of A sin, whose weight
lies at its two peaks and whose mean of an error ratio is well below the ratio at the peak. The walk's PDF and margin keep the
peak, the annexes' form, to first order through the slope; its error ratio reads the largest such tone over its phase, in pulse
mode through the moved pulses and in edge mode through the kernel, with the exact moves, and agrees with a
time-domain run's count where the peak reading lies outside it. The two readings differ in two ways at once, the peak against the
phase and the slope against the exact moves, so the peak is not a bound: pessimistic against the phase, it is optimistic where the
decided symbol falls off its pulse's peak. Where a tone dominates, judge a BER target by the error ratio, not the margin. The
error ratio reads the tone at 16 to 128 phases, as many as its swing over the noise needs: where a tone dominates at 1e-12 the law
peaks over a narrow band of phases, and 16 read it up to twice too high.

The receiver's clock
--------------------

- **Live.** A :class:`~linkelf.blocks.clock.base.ClockRecovery` on the sampler: the time domain closes the loop; the walk takes both
  clocks' jitter through the loop's error transfer at its operating point. The loop's own motion where nothing is stated (a
  Mueller-Muller loop's wander with the data, a bang-bang loop's dither where its linearized loop is unstable) is in no statistical
  path: the walk says so with a :class:`~linkelf.core.noise.jitter.JitterNotTakenWarning`. A bang-bang loop the walk finds no lock
  for is refused with what jitter its curve was read with.
- **Stated.** No clock recovery: the sampler samples at its own phase with the jitter it holds, and the transmitter's jitter
  reaches the decision with no jitter transfer (rule 4, an :class:`~linkelf.core.noise.jitter.UntrackedJitterWarning`); the stated
  mode will take a transfer. A drift moves the time domain's sampler and nothing in the walk, which says so.

Where a declaration meets a block
---------------------------------

Jitter declared through :func:`~linkelf.system.config.configure`'s ``noise`` (or a profile's) at a clock replaces the block's own
figure of the same kind: a declared random or dual-Dirac figure the block's, a declared mechanism the block's mechanisms of its kind;
the block's mechanisms of other kinds stay. Each figure and mechanism replaced is a line of the record's ``changes``.

A sheet's transmitter jitter (``sigma_RJ``, ``A_DD``) is on the transmitter of the sheet's reference link
(:func:`~linkelf.system.reference.reference_link`), as the standard's per-symbol term: each symbol's whole pulse moved by its own
offset (``jitter_mode="pulse"``, ``jitter_point="symbol"``). A time-domain run of that link, and a walk of it alone, take it from the
block; a run given the sheet's parameters takes it through the annex's slope term instead, never both. It is already tracked (rule
3). On a link whose transmitter does not hold them, a profile's ``sigma_RJ`` and ``A_DD`` reach no block: a run of the configured
link takes none of it and says so. Lowering a link to the sheet's run (:func:`~linkelf.system.lower.lower`) accepts a transmitter
that holds the sheet's figures, or none (the run then takes the sheet's), and refuses one that holds others.

Clocks from circuits
--------------------

A PLL's output profile, the clock path's supply jitter and its duty-cycle distortion (:doc:`clock_sources`) are each one input. A
PLL's oscillator supply, kept in its output profile and also given to the clock path through
:meth:`~linkelf.core.noise.pll.PllNoise.supply_couplings`, is one supply held twice: a clock given both refuses them. Leave it out
of the profile (``output_profile(exclude=("vco supply",))``) and the clock path sums it once, coherently with its buffers.

A laser's RIN, by the same rule
-------------------------------

A standard's RIN_xOMA is measured with a stated optical return loss, so it already holds the intensity noise reflected light makes.
A profile that takes it as a laser's own RIN says so in the parameter's source, by naming the figure (``RIN_xOMA``, or its own
spelling such as ``RIN17.1OMA``; :func:`~linkelf.core.noise.optical.laser.rin_from_xoma`). On a link that also reflects the light
(a :class:`~linkelf.blocks.optical.Reflections` block), :func:`~linkelf.system.config.configure` warns
(:class:`~linkelf.core.noise.optical.laser.RinDoubleCountWarning`): if the reflection is the one the figure was measured with,
its noise is counted twice.
