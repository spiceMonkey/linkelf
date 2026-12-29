"""The statistical analysis of a link: its blocks' stages, at the settings they hold.

:func:`walk` is what ``StatisticalEngine().run(conf)`` runs on a configured link. It searches nothing: a setting a
search would choose is read from its block. A block is known to it only by its stages (:mod:`linkelf.blocks.stages`):

- a **Filter** applies the block's response to the path's pulse, with the shared core functions, and to the spectra of the sources
  before it. Its analytical form is the model: the pulse takes its sampled sections and a spectrum its H(f). A rational
  filter's sections are the bilinear transform's unless its block discretizes it by another rule (a
  :class:`~linkelf.blocks.linear.RationalFilter`'s ``discretization``; a :class:`~linkelf.blocks.analog.Ctle`
  prewarped): then the block's own, what the time domain runs;
- a **Source** becomes a noise spectrum or a jitter level, carried to the decision through the Filters after it; the sources of a
  :class:`~linkelf.blocks.noise.NoiseAdder` that correlates them join as one spectrum, as the time domain draws them;
- a **TransferCurve** must be linear: a pulse does not describe a link with any other curve, so a walk refuses it, as
  :class:`~linkelf.engines.statistical.engine.StatisticalEngine` does, naming the time-domain engine, which runs such a link;
- the **Decision** stages read the pulse at the sampling instant, take the Rx FFE and the DFE as their blocks hold them, and only
  here build the PDF, from which the figure is read.

**One of each**. A walk reads one block of five kinds (:data:`READ_ONCE`): on each path its transmitter (the first block
whose Filter takes symbols) and its sampler; after the through path's sampler its Rx FFE (the first Filter of a block that holds taps)
and its slicer (the first block that decides on levels: a DFE, or a sequence detector); and on the link its clock recovery. A second of
any of them would be left out, so a walk refuses it, naming both (:func:`second_blocks`). A crosstalk path's transmitter is not a
second transmitter: each path is its own blocks and then the through path from where it joins, which is after the through path's
transmitter, so each path is counted by itself. A bypassed block is a through and counts for none. A transmitter is read as a
:class:`~linkelf.blocks.transmitter.PamTransmitter` (its levels, Tx FFE, noise and jitter): a path whose first block to take the
symbols is another, a :class:`~linkelf.blocks.analog.TxDriver` with ``kind="symbols"`` say, is refused, naming the block; a
PamTransmitter first and the driver behind it, ``kind="waveform"`` with a gain of 1, give the same waveform.

**Levels and thresholds**. A transmitter's level table that is not equally spaced, or a slicer whose thresholds are
set, takes the interference PDF over the table's levels (:func:`~linkelf.core.operators.distributions.pdf_peak_distortion`) and reads
the figure side by side: each eye's distance to its threshold over the interference and noise at the detector error ratio
(:func:`~linkelf.core.analysis.patterns.shared_pdf_margins`), the worst of them, and the error ratios at those thresholds
(:func:`~linkelf.core.analysis.patterns.shared_pdf_errors`). A side whose threshold lies at or past its level (given thresholds or a
level table that cross a level) errs with no noise at all, so it counts as closed: its margin and the figure are -inf dB, and the run's
warnings name the level, the side and how far the threshold lies past the level. With equal spacing and the midpoints
nothing of this runs, and the figure is Eq. (93A-1)'s. A sheet's R_LM is not a level table: it is the factor 93A.1.6 c) puts on A_s, every eye
alike, which a walk with the sheet's parameters (``par``) applies as the sheet's run does, reading no level table; a walk of the link
alone takes the levels its transmitter holds, with R_LM 1 (:func:`walk_parameters`).

**An inverting link**. On a link whose cursor is negative (a transmitter of negative ``amplitude_v``, a stage of
negative gain, a pair swapped) the walk reads A_s and the PDFs' widths by magnitude and a DFE's limits relative to the cursor (the
residual ISI of the physical placement holds each post-cursor over the cursor within them, Equation (93A-26)). The receiver corrects the
polarity, as a trained receiver does (IEEE P802.3dj D3.3 178B.7.7, a draft): it reads the polarity at its decision device's input (the
slicer or sequence detector, after the Rx FFE; an implied slicer of rising levels where the link has none), the pulse through the Rx FFE
at the cursor the walk takes, or, with a clock recovery, whose lock the loop finds on the corrected pulse, at the pulse's largest sample
(the main lobe it locks within half a UI of), and where its sign is against the direction of the device's levels it negates every
walked pulse, the through path's and each crosstalk path's, as the DSP reads the signal negated from the sampler's output on; the run's
warnings say so. Its DFE's feedback, its sequence detector's target and its clock recovery's detector then see the corrected pulse, and
the figure is the link's not inverted: to the bit where the inverse is a negation of the link, as a transmitter of negative amplitude is.
The cursor is read only where it is the largest of the UI-spaced samples at its phase, in magnitude, after the Rx FFE;
where another is larger the walk corrects nothing and says nothing,: its instant is then not the main lobe (a tail's
ringing, as a receiver calibration's package case walked at another package case's instant reaches), or the eye is shut by a
post-cursor larger than the cursor. A link and its inverse give the same figure
only where the cursor is dominant: where it is not, a trained receiver's correlation finds the larger sample's lag, and the time domain,
which reads that dominant lag, pairs its decisions there, while the walk keeps its own instant (on the UI-spaced pulse 1, -1.3 with a
DFE the walk corrects neither the link nor its inverse, and their figures differ).
The noise is a spectrum and a crosstalk path's interference from symbols equally likely is symmetric about 0 with symmetric levels, so
their negation changes no figure; a crosstalk transmitter's own level table that is not symmetric is negated too, as the receiver reads
it. Levels that fall are the device's to take (a slicer told the polarity): the walk corrects against them in the same way, a link that
does not invert included, and a clock recovery's detector reads the decisions on the axis where they rise, so falling levels give the
link's figure. Nothing changes on a link whose polarity agrees with its device's levels. Not served: a bang-bang loop behind an Rx
FFE whose own cursor tap is negative, which inverts after the sampler. The reading sees the inversion at the device's input and
negates every pulse at the sampler's output, so the decisions come out right, but the edge samples, which do not cross the FFE, are
then negated against them: the detector's curve is turned over, and the walk finds no lock or one where the right curve rises (the bang-bang link behind an FFE of one tap of -1 locks at +0.38 UI, COM -10.2 dB, where the link locks at +0.07 UI, -2.2 dB; an FFE that inverts its own
cursor is not a receiver's design).

**Order.** The Filters run by cost, not in signal order, as a search's scopes do: sections, then rational filters, then the hold and
the Tx FFE, because a search must not redo a CTLE per Tx FFE row. Linear stages commute, so the result is the same to rounding,
but a floating-point result is not the same to the bit: walking one case in signal order moves almost every sample, by at most
4.6e-15 of the peak, and moves the last Tx FFE span by up to 3.8e-4 of the peak, because a pulse is cut at its length.

**Noise.** A source reaches the decision in one of the two forms of the annexes (:mod:`linkelf.core.methods`): at the slicer
(Eqs. (93A-30), (93A-35)), or at physical points and through an MMSE Rx FFE's response (Annex 178A). ``placement`` says which.
In the second form the Gaussian budget takes the spectra after the Rx FFE, and the final quantizer's step, when the run's switch
``final_clip_from_input_noise`` sets it from the noise at the Rx FFE's input (IEEE P802.3dj D3.3 178A.1.9.3, Equation (178A-44), a
draft), takes them at its input, as the search does (:func:`spectra_at_rxffe_input`).

A transmitter's DAC (:class:`~linkelf.blocks.transmitter.TxDac`) is taken by its linear view: a quantization noise of
LSB^2 / 12 per symbol, added to the Tx noise in variance, both joining the per-UI output after the Tx FFE and before the hold, so both
reach the decision through the pulse with no Tx FFE. Against the error a time domain run makes, through a pulse that noise is within
about 12 % from some fifty distinct outputs of the transmit DSP (53 from PAM4 through a Tx FFE of three unequal taps, 299 through
five); with fewer (NRZ, or no Tx FFE) the error is a fixed one per output, anywhere from 0 to about 1.5 times it, and the walk's warnings
say so. The steps themselves and a DAC's clipping are not on a pulse: the walk says when the transmit DSP's outputs reach past the
full scale.

Interleaved lanes that differ (an ADC's gains and offsets, its sampler's timing skews and track bandwidths) make a link periodic. The
walk then works out every decision phase of the lanes, each Rx FFE tap through the lane that took its sample, with its own pulse, shift
and noise; the PDF, the margin and the error ratios are the means over the phases, the levels and the DFE's taps the mean link's. The
figures of each phase are in ``budget.lanes``. With lanes all equal the walk is the plain one, to the bit. Refused with a sheet's
parameters, a figure by sides, a sequence detector and a clock path of more than two phases; under a clock recovery the lock is the mean
link's, which the warnings say.

A receiver's ADC (:class:`~linkelf.blocks.receiver.AdcQuantizer`) on a link walked by its own sources is taken by its linear view too:
its declared quantization source, LSB^2 / 12 per sample, joins the receiver's noise after the sampler and reaches the decision through
the Rx FFE's taps, in the Gaussian budget. A sheet's run takes its ``N_qb`` by the annex's forms instead: a spectrum in the Rx FFE's
noise for the solve, and in the figure a uniform PDF through the Rx FFE's taps beside a Gaussian part that leaves that spectrum out
(IEEE P802.3dj D3.3 178A.1.9.3, a draft; :mod:`~linkelf.engines.statistical.noise`).

**A transmitter's jitter** reaches the figures as the annexes take it (Annex 93A, Equations (93A-28), (93A-32), (93A-41)): the
slope h_J of the pulse at the sampling instant, the random jitter a Gaussian and the dual-Dirac the peak distortion of A_DD h_J,
both with the sampler's and what a clock recovery leaves. The budget's ``timing`` holds what the moved pulses read
instead (:func:`~linkelf.core.analysis.jitter_to_voltage.moved_pulse_eyes`; :func:`~linkelf.system.link_analysis.walk_ber` reads
them): the transmitter's dual-Dirac and whether its hold moves each symbol's pulse (:func:`moves_pulses`), the clocks' duty-cycle
distortion and bounded jitter, the DFE's cancellation and the sampler's interpolation. Against a time-domain run the slope's term
holds to first order: a symbol moved within a sample reads its pulse on the chord to the neighbouring sample (the hold is linear
between samples), the side following the offset's sign; the central difference the slope takes is the mean of the two chords, exact
only in the average over the offset's sign. The curvature over the offset is left out, which at a dual-Dirac of a quarter of a UI
puts the slope's error ratio orders of magnitude low.

The slope's term is each symbol's: its pulse's slope times its own offset, the offsets independent from UI to UI. That is a
transmitter that moves each symbol's pulse (``jitter_mode="pulse"``, the standard's per-symbol model). A transmitter that moves its
transitions (``"edge"``, the block's default, as a driver on a jittered clock does) changes the waveform by the
step response's slope at each edge, the two modes the same waveform only for slow jitter: in pulse mode a crossing between symbols
of levels a_(k-1) and a_k, their offsets tau_(k-1) and tau_k, is displaced by (a_k tau_k - a_(k-1) tau_(k-1)) / (a_k - a_(k-1)),
the mean of the two offsets only for a symmetric transition (a_k = -a_(k-1): NRZ, and PAM4's 0-3 and 1-2), whose edges then carry
the offsets filtered by abs(cos(pi f / f_b)); on the other transitions it follows the levels themselves, up to 1.58 of a white
jitter's RMS between a PAM4 outer level and its neighbour (:class:`~linkelf.blocks.transmitter.PamTransmitter`, ``jitter_mode``).
The walk takes an edge-mode transmitter with jitter through its own kernel (the package's private kernels module,
``linkelf.engines.statistical._jitter_kernels``): the random offsets by their correlation through the step's slope, the bounded
ones by their exact law per edge, the error ratio given the symbols, the edges nearest the instant moved exactly, and a clock
tone's leftover read by its arcsine law, as the moved pulses read one in pulse mode. A sampler with
jitter ahead of an Rx FFE of more than one tap takes the same form, each tap's sample by its own offset. Under a sequence detector
the walk keeps the slope term, which reads low for an edge-mode transmitter's jitter fast against the symbol rate: against the time
domain with white jitter it was measured at 0.76 and 0.65 of the run's jitter noise behind one pole at 0.5 and 0.3 f_b, and 0.57 at
the output of a 3-tap Tx FFE; the audit measured 0.554 and 0.796 with a Tx FFE, so the warning states 0.55 to 0.80 and
calls the ratio the link's own. Such a walk of an edge-mode transmitter with such jitter (its RJ, its dual-Dirac, a tone above
f_b / 20, a timing source with more than 5 % of its variance above f_b / 20 or with no spectrum) raises
:class:`EdgeJitterSlopeWarning`, naming the block, and holds the same words in its result's warnings; a time-domain run moves the
transitions. A pulse-mode transmitter whose jitter moves the UIs of its Tx FFE's output (``jitter_point="output"`` with more than
one tap) is taken by the slope of the whole pulse, FFE included: 0.955 of the time domain's on the same measurement, and no warning.
A sheet's walk keeps its annex's terms whatever the mode.

**The instant.** A sampler's phase between grid samples (a setting that carries the fraction a search resolved) is read as the search reads it: the through path's pulse after the Tx FFE, before the Rx FFE, that much later
(:func:`~linkelf.engines.statistical.candidate.fractional_advance`), at the nearest grid sample (:func:`~linkelf.blocks.paths.sampling_instant`).
The crosstalk paths keep their own phases. With a clock recovery the instant is the loop's lock point, read the same way, the pulse
that much later, so the walk samples at the lock itself: a Mueller-Muller loop's, a bang-bang loop's (part
D). Until then a bang-bang loop's was the nearest grid sample, up to half a sample from its lock, where the
bit error ratio across the UI still slopes: on the NRZ reference link (the lock 0.15 and 0.41 of a sample from the grid on its two
channels) that read the error ratio with the loop closed about 5 % low against closed-loop runs, and now 0.99 to 1.01 of them.
Under the verification switch (``eq-ts-grid``), ``ts_on_grid``, the instant is the nearest grid sample for every
one, as before.

**A crosstalk path's phase**. By default the walk reads each crosstalk path at its worst phase, the phase of
largest variance, each path on its own, as Annex 93A takes every path (IEEE Std 802.3-2022 93A.1.6 g) and 93A.1.7.3: the aggressors'
phases are not known), whatever delay it holds. Asked (``crosstalk_phase="stated"``), it reads a path that holds a delay block
(:class:`~linkelf.blocks.linear.SampleDelay`) where the delay puts it, as a time-domain run samples it (:func:`stated_xt_phases`: the
through path's instant, the two transmitters' FFE main taps and jittered holds, the path's delays), and a path that holds none at its
worst; a walk given a sheet's parameters reads every path at its worst either way. A sheet's reference link at a search's choice
(:func:`~linkelf.system.reference.to_time_domain_settings`) states the search's phases, which on 99 of the 138 package cases with
crosstalk the gate walks are not the walk's own worst on its own bin,
so the default stays the annex's. The NRZ reference link's run asks for the stated phases; its builder puts each path's worst phase at
its delay, so the two readings agree on it.

**The bin** of the PDFs is :func:`~linkelf.engines.statistical.candidate.pdf_bin`'s, as a search's: 0.1 % of A_s, at most the largest
bin, and at least :data:`~linkelf.engines.statistical.candidate.PDF_BIN_FLOOR` of the walked pulse's peak, so that a sampling instant
far from the main cursor (a reference link's sampler at its neutral phase) walks in bounded memory; the walk says so in its warnings
when the floor sets the bin, with the PDFs' size. Such PDFs span millions of bins, and on such a walk the
convolutions of the budget whose sizes multiply to more than 1e10 are taken by FFT, clipped at 0 with the mass kept:
on a 120 mm trace sampled before the signal arrives the walk takes 0.77 s where the direct sum took 6.48 s (the better of two runs
each), its COM the same within 3e-14 dB. A walk with
no floor keeps the direct sums whatever their size: PDFs that large occur there too (on a receiver calibration's sheet, 1.5 million
bins by 218,000), and a figure read far down their tails sees the FFT's rounding (1e-7 dB of COM there).

**The pulse's span**. A path's pulse is formed over a span, in UI from its transmitter's start, and what its
response holds past the span is not in the figure. The span follows the link (:func:`~linkelf.blocks.paths.path_pulse`, "The
span"): the response is followed to a reach its blocks give (the delays of the blocks applied by their H(f), ln(10 / tolerance)
times the slowest time constant of each rational stage, the Tx FFE's taps), further while what lies past that, estimated from its
decay there, is more than a tenth of the tolerance, and the span is the
shortest, in whole UI from the FIRs' own (at least 64 UI), past which the UI-spaced samples of the response at their worst phase add
to at most :data:`~linkelf.blocks.paths.PULSE_TOLERANCE` of the pulse's peak, that estimate counted in. The walk then measures
what each span leaves out where it decides: at the sampler's own instant (a crosstalk path at its worst phase), through the Rx
FFE, over the main cursor there. The main cursor may be smaller than the pulse's peak, and an Rx FFE's taps after its cursor put
the response later by their span, so the span is lengthened until what the response holds past it, so measured, adds to that
tolerance of the main cursor at most; a span found and the same span given back as a number are the same pulse and the same
measure. A path whose response has ended within its FIRs'
span keeps that span and its pulse, to the bit; a slow shelf, a high-pass a few hundred UI long or a delay lengthen it (a CTLE's
shelf at f_b / 400 to about 400 UI, a high-pass of 128 UI to about 880, a delay of 60 UI to about 130), and a response too long
for :data:`~linkelf.blocks.paths.PULSE_SPAN_LIMIT_UI` is cut there and said. ``span_ui`` sets it: a number of UI, as given, with a
warning where that leaves more than the tolerance; ``"firs"``, the FIRs' own span, which says nothing of what it leaves out
unless that is as large as the pulse itself (a delay longer than the span, which folds back into it) or could not be measured
(a response that does not decay where it was followed to). **A sheet's link keeps the
FIRs' span**: a walk given a sheet's parameters, and a walk of a link a whole sheet configured (``conf.reference_options``), so that
it reads what its sheet's run reads, whose responses are cut where the sheet cuts them. The result's ``spans`` hold each path's
:class:`~linkelf.blocks.paths.PulseSpan`: the span, its rule, and what lies past it at the decision (the cursors at the sampling
phase through the Rx FFE, over the main cursor, in sum and in RMS).

**A slow corner** (:class:`~linkelf.blocks.linear.SlowCorner`) is longer than any pulse, so it is a noise term here: its wander on random
symbols, in the Gaussian budget. The corner sees each symbol by its pulse's area, so the wander is the corner's on symbols of the
levels' RMS times the DC sum of the pulse's cursors at the sampling phase (the main cursor alone reads it low on a
lossy channel, whose pulse's area is spread over many cursors, and high behind a peaking equalizer). A pattern that is not DC
balanced shows its wander only in a time-domain run.

**Precoding**. An enabled precoder or precoding decoder (P802.3dj D3.3 176.7.1.2) is taken as off
(:func:`precoding_off`), with one warning that names them (:func:`precoding_warning`): precoded symbols that are independent and
equally likely are so again, so COM, A_ni and the error ratio at the detector are those of the link with them off, to the bit. The
decoded error ratio is not given (:func:`precoding_stages` says why); a run's error ratios on such a link are the detector's, which
:meth:`StatisticalEngine.run <linkelf.engines.statistical.engine.StatisticalEngine.run>` names so. A sinusoidal interferer is still
refused (:func:`time_domain_stages`).

**A sequence detector**. A link whose slicer is an :class:`~linkelf.blocks.receiver.MlseDetector` walks as a sheet that
sets MLSE does (IEEE P802.3dj D3.3 178A.1.10, a draft): COM_DFE is that of a DFE of one tap in its place, the target's b1 (the block's
``taps`` times its ``levels_v`` against the walked cursor; 178A.1.10 sets N_b to 1), and the figure adds the modification of Equation
(178A-49) for the sequence's error events (:func:`~linkelf.engines.statistical.report.mlse_gain`), floored at COM_DFE; the result's
``mlse`` holds both and the detector error ratios. The events read the noise and residual ISI spectra at the Rx FFE's output
(178A.1.10.3), so the walk takes ``placement="physical"``, and refuses ``"slicer"``. A walk of a link alone takes Delta COM_an as the text
does when it is not given, the minimum COM limit (``pass_threshold_db``, 178A.1.10.1), and the switches of
:class:`~linkelf.core.methods.TextSwitches` for the figure the text's way (``mlse_added_gaussian_noise``, ``mlse_whatever_der``); a walk
given a sheet's parameters takes the sheet's, and a sheet that sets no MLSE is refused with a sequence detector on the link. The block's
``depth`` has no place in the figure, a probability of error events; it is the decisions' delay, which a clock recovery on the detector
takes from the wiring, the depth plus the Rx FFE's cursor, as every engine does (``decision_delay_ui`` None, the default; a declared
value that is not it is refused), and its jitter transfer takes. A Mueller-Muller loop on it locks where it does on a
DFE with the target's tap (the target's error is the slicer input of that DFE). A target of other than one tap, a level table, and a
tap at the walked instant outside 0 to 1 are refused.

**The clock.** With a :class:`~linkelf.blocks.clock.base.ClockRecovery` on the link the sampling instant is the loop's lock point, the
zero of its detector's S-curve, and random jitter is what the loop's error transfer leaves. This is a linear model: a limit cycle or a
slip exists only in a time-domain run. The loop's decisions reach it after their samples by the delay the wiring gives:
the Rx FFE's cursor between the sampler and the slicer, and a sequence detector's ``depth``, which the loop's jitter
transfer takes; a ``decision_delay_ui`` given that is not it is refused, as every engine refuses it.

**Known gaps** (part ``gaps``).
A bang-bang loop's own noise is read through the hold-averaged transfer, which leaves out the held phase's aliases
(the noise gain 2.1 % low on the clock-recovery bench, the random jitter 0.02 to 0.16 % low). A Mueller-Muller loop's
detector noise from the transmitter's jitter is left out (on the bench's ideal link with 0.03 UI at the transmitter the loop's own
jitter reads 0.00107 UI against the time domain's 0.00197; for the jitter work).

**An open finding** (part
``delta``, ``open_findings``): on the clock-recovery bench's ideal link with a bang-bang loop, the noise flat to f_b / 2 and the box's
triangle smoothed by a Gaussian of 0.15 UI, the walk's error ratio reads 10 to 12 % below the time domain's with and without a
clock path's phases (0.885 to 0.900 of it), inside the stated 15 % but outside the live run's plain 95 % interval: optimistic, its
cause not found. On the triangle itself, its kink at the data sample, the walk reads 0.60 of the time domain with no path. The NRZ
reference link, whose pulse is smooth and whose noise is the link's, agrees within the run's interval.

A Mueller-Muller loop is taken as the time domain runs it. Its detector reads the slicer's input, after the Rx FFE,
so its lock is the falling zero of its S-curve on the pulse through the Rx FFE's taps (the FFE's cursor at the sampler's sample), with
the DFE's first tap (:func:`clock_lock`), nearest the sampler's own phase; the pulse is read between its samples as the sampler reads
a waveform, by its own ``interp`` (cubic or linear), and the walk samples at the lock itself (the instant above), read
the same way. Its detector's own gain is the slope of that S-curve at the
lock, and the loop runs at its gains times that gain over ``pd_gain``, as the time-domain loop divides its detector's output by
``pd_gain``: the random jitter, a clock's spectra and tones and an interpolator's terms go through the error transfer at those gains,
and the walk's warnings give the gain, the lock and the loop's bandwidth there, and say when ``pd_gain`` is more than 10 % off the
gain (the loop then does not run at the bandwidth it was designed for, in the time domain either). The lock is the noiseless pulse's:
against the time domain's S-curve with the loop open and no jitter it is within 1e-5 to 1.2e-4 UI, inside the measurement's interval.
Jitter smears the detector's mean and moves its zero in a
run (a test case's transmitter jitter by about 2e-4 UI on the jitter tolerance builder's links, 0.02 UI of RJ on the sampler by up to
4e-4 UI on that record's links), which the walk takes in the budget, not in the lock; and the loop's own wander, its detector's output
varying with the data it does not cancel, is in no statistical path, so the random jitter at the sampling instants reads 1 to 5 %
below closed-loop runs, within 1.6 % with that wander added. A clock's timing spectra (its ``jitter_sources``, a phase-noise profile's say,
:mod:`linkelf.core.noise.phase_noise`) and its periodic tones count too (:func:`clock_jitter`): each spectrum through the loop's error
transfer into the random jitter, each tone through it into the dual-Dirac bound (and what the loop leaves of each tone into
the budget's ``timing.clock_tones``, which a physical link's bit error ratio reads as the sampling instant moved by the sinusoid,
:func:`~linkelf.system.link_analysis.moved_jitter`). Of the other levels a clock holds in ``jitter_extra``
(:mod:`linkelf.core.noise.jitter`), a receiver sampler's frequency offset and spread spectrum are drifts its clock recovery follows
(:func:`clock_rotation`; with no clock recovery on the link nothing follows them, the walk samples at the sampler's own phase, and
it says so in its warnings, naming the sampler and the levels' types). Its duty-cycle distortion and bounded jitter,
and a transmitter's where its hold moves each symbol's pulse (:func:`moves_pulses`), are taken by the moved pulses (:func:`~linkelf.core.analysis.jitter_to_voltage.moved_pulse_eyes`): a transmitter's on each symbol's own pulse, a sampler's on the
sampling instant, a duty-cycle distortion's two UIs as two eyes whose mixture, their mean error ratio, is the figure's interference
(each eye in the budget's ``timing.eyes``; IEEE Std 802.3-2022 limits a transmitter's even-odd jitter, 93.8.1.7, and gives COM no
term for it), a bounded jitter by its distribution per UI (one a filter shapes by that marginal alone, which the walk says); at a
bang-bang detector's edges a transmitter's move the symbols' pulses and a sampler's are a dual-Dirac that stands for
them (half a duty-cycle distortion's peak to peak, a bounded jitter's RMS). Against time-domain runs on the NRZ reference link's
synthetic channel, each at two amplitudes and both together on either clock, the walk reads 1.01 of the runs' error ratio on average
at the static instant, and with the loop closed about 5 % low with or without them, the loop's own offset.
Where they are not taken (a walk of a sheet's parameters, levels read side by side, a sequence detector, a transmitter that moves its
transitions or its FFE's output) the walk says so in its warnings, naming the block and the levels' types, as before,
and they change no value.

A bang-bang detector has an S-curve set by the spread of the crossings at its edge samples, so its lock point and
gain come from the walked pulse with the noise and jitter at the edges (:mod:`linkelf.core.analysis.bb_detector`), and the gain, the
residual and the loop's hunting are solved together (:func:`linkelf.core.analysis.clock_path.bb_operating_point`): the loop runs at its
gains times the detector's gain over ``pd_gain``, its own noise adds to the random jitter, and its hunting to the dual-Dirac bound at half
its peak to peak. A gain and lock point measured on the link (:func:`linkelf.engines.timedomain.s_curve.measure_s_curve`) can be given
instead (``clock=``). A transmitter's own jitter, where its hold moves each symbol's pulse (:func:`moves_pulses`; equally spaced
levels, a slicer), is on the curve as the time domain moves it: its dual-Dirac, random jitter, bounded
jitter and duty-cycle distortion move each symbol's pulse at the edge sample (``tx_offsets_ui`` of
:func:`~linkelf.core.analysis.bb_detector.bb_edge_curve`), and the jitter the curve is smoothed by, and the orbit's, is the sampler's
and the loop's alone; taken as a sampling jitter, a dual-Dirac of 0.05 UI put the NRZ reference link's lock 0.001 to 0.004 UI from
closed-loop runs, within 0.0003 UI moved.

The curve is the one the loop runs on, its own decisions: each edge's two decisions take the error ratio they have at
that offset, from the slicer's input there (the pulse through the Rx FFE at the data sample, less the DFE's feedback), the walk's noise
at the slicer with no jitter and the crosstalk there, between the slicer's thresholds, over the window of four symbols the decisions and
the edge share; a DFE fed its own decisions carries a wrong one into the next (the module notes of
:mod:`~linkelf.core.analysis.bb_detector`). On a link noisy enough to err the slope near the lock is lower than on the symbols sent,
and the loop tracks a tone less: on the noisy link of a test (26.5625 GBd PAM4, its noise flat to f_b)
the curve's slope is 3 to 4 % above the time domain's measured on the loop's own decisions, where on the symbols sent it was 5 to 11 %
above (the DFE's propagation of its errors is taken in part), so a plain clock tone's residual reads 3 to 7 % low against closed-loop
runs (6 to 9 % before).
A sequence detector's decisions, a transmitter with a level table, a link with no slicer and a given clock keep the curve on the
symbols sent (a warning says when that may matter, below).

Under a drift (a sampler's frequency offset or spread spectrum, :func:`clock_rotation`) a bang-bang loop is taken by its orbit under the
drift (:func:`~linkelf.core.analysis.clock_path.bb_orbit`), run once per walk: the loop's own update recursion on the
detector's mean output, the data's phase ramp in its argument and the interpolator (its table, or ``pi_steps_per_ui``'s rounding)
looked up inside, read over whole turns of the code. Where it holds the drift its spread, the hunting and the rounding under the drift,
joins the random jitter in place of the hunting with no drift; its mean, the loop's lag behind the drift, joins the dual-Dirac bound;
and its part locked to the interpolator's turn is the bounded term in place of the harmonic balance's (below), which takes the loop at
its lock. Against closed-loop runs on a clean NRZ link with little noise (0.005 UI of RJ, a 0.02 UI table at 1/64 UI steps) the random
term is within 2.1 % at 100, 10 and 1 ppm, where the hunting with no drift was 26 to 41 % low, and the bounded term inside the runs'
intervals; on the noisy link the random term within 0.3 % (the rounding the drift carries; 7 to 9 % low before) and the bounded term
0.4 to 2.6 % below the runs' intervals, inside at a table of 0.005 UI. The orbit is a mean field: a limit cycle it holds, a slip and
acquisition are time-domain only, and an orbit that leaves the curve (a slip) is not taken, which the walk says. A table's terms at
the code rate (an error alternating from code to code, and its sidebands) it holds as the loop applies them on average, where a run's
own noise dithers the loop across neighbouring codes and averages them: the walk reads them high, on the safe side (on the NRZ
reference link's illustrative table 1.1 to 1.9 times the runs', the tone's peak at the harmonics the loop tracks within 1.1 %).

**The phase interpolator.** A clock recovery with an ``interpolator`` (a code-to-phase table,
:class:`~linkelf.core.signal.ams.phase_interpolator.PhaseInterpolator`) adds what its table and its rounding leave at the sampling
instants (:func:`~linkelf.core.analysis.clock_path.interpolator_jitter`). The loop's phase drifts by the data's clock against the sampling
clock (:func:`clock_rotation`: the sampler's :class:`~linkelf.core.noise.jitter.FrequencyOffset`, with the other sign, and a spread
spectrum's mean); under that drift the code turns at f_rot, and the table's harmonics are tones at k f_rot through the loop's error
transfer, and the peak over a turn of what the loop leaves of them, with the table inside it, joins the dual-Dirac bound (for a
bang-bang loop the two largest tones, those of at least a tenth of the largest, at their own describing gains and dithering its
detector, the others at its operating gain). The rounding joins the random jitter for a Mueller-Muller loop: the step squared over 12
when the drift carries the code; otherwise the dither between the two codes about the lock (the table's static error there is taken up
by the loop), x (1 - x) times their step squared, at its mean over where the lock falls between them, which a link does not fix: the
steps' mean square over 6. A bang-bang loop's is in its hunting with no drift and in its orbit under a drift (see above); where
its own noise drives it (no drift, no hunting) its phase spreads over the codes while the loop holds its lock, and the rounding of
the loop's own law joins its random jitter, from the steps' RMS squared over 6 with little noise to over 12 with much
(:func:`~linkelf.core.analysis.clock_path.held_rounding_ui2`, :func:`_bb_rounding_ui2`). A spread
spectrum sweeps f_rot: the walk takes a Mueller-Muller loop's tones at the mean drift and says over what band they sweep; a bang-bang
loop's orbit takes the spread spectrum's profile. For a bang-bang loop the harmonic balance is still computed and reported (the
result's ``interpolator``): it holds the harmonics its sign detector makes of a large tone, and on a loop that does not lag the drift
it is the orbit's synchronous part within 0.1 %. A bang-bang loop whose table turns, whose largest harmonic is at or above
:data:`BB_DRIFT_HARMONIC_UI` and whose curve takes the decisions as right gets a warning that its bounded term may be low.

A Mueller-Muller loop with ``pi_steps_per_ui`` and no ``interpolator`` rounds its phase to that step, as an ideal interpolator of
that step does (``PhaseInterpolator(steps_per_ui=pi_steps_per_ui)``, which the time-domain loop matches bit for bit), so the walk
counts that rounding the same way, at the same drift and lock: the step squared over 12 when the drift carries the
code, over 6 otherwise, in the random jitter, and no tones (it has no table). A step that is not a whole fraction of the UI is
taken as it is. A bang-bang loop's ``pi_steps_per_ui`` is in its hunting with no drift and in its orbit under one, and where neither
holds (the loop's own noise drives it) its held rounding joins its random jitter, as above; a sheet's noise takes no
clock path, so nothing is added there, as for a table.

**What a walk says**. A walk takes a link's blocks at the values they hold and searches nothing, so it says in its
warnings what it takes that way where a time-domain run would do otherwise, and what it leaves out; nothing computed changes:

- a block that waits for a loop's settings (``taps_input``, ``setting_input``, ``gain_input``, a sampler's ``timing_input``) with no
  loop on the link to send them, taken at what it holds (a time-domain run refuses it);
- an adapter of the link that is Fixed or Live (:mod:`linkelf.engines.adapters`): a walk runs none and takes what its blocks hold,
  where a time-domain run settles a Fixed one at its start and steps a Live one (a gain control configure settled is on its VGA, and an
  Off adapter leaves its blocks as they are, so neither is named);
- a crosstalk path with no transmitter, taken as driven by symbols of 1 V at the peak level and the through path's levels;
- a block's declared noise that nothing placed (a :class:`~linkelf.blocks.analog.Tia`'s ``noise_a_per_rthz``: configure places it
  when given its declaration), which no run takes;
- a bang-bang loop where its curve may not hold: its error ratio at the lock,
  read from the walk's PDF there, above 2e-2 (the curve on the loop's own decisions held on the links erring up to 7.8e-3 by that
  ratio, and was 0.14 UI off on a link erring at 0.44), and a rising zero of the curve, past which the decisions' errors push the loop
  on, within six times the RMS of the jitter at the sampling instants plus the dual-Dirac term from the lock (the links where the loop
  holds put it 10.7 to 95 RMS away; on the DFE link, 3.97 RMS away, closed-loop runs run to the sampler's limit).

Examples
--------
A pulse through a one-pole channel, with noise at the slicer:

>>> import numpy as np
>>> from linkelf.blocks import ConvolutionFIR, DecisionFeedback, Link, PamTransmitter, Sampler
>>> from linkelf.core.types import TimeBase
>>> from linkelf.system import configure
>>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
>>> taps = 0.25 * 0.75 ** np.arange(64)
>>> tx = PamTransmitter("tx", tb, n_levels=2, amplitude_v=0.5)
>>> link = Link.chain(tx, ConvolutionFIR("channel", taps, tb), Sampler("sampler", tb, phase_samples=7 + tx.delay_samples),
...                   DecisionFeedback("dfe", np.array([-0.5, 0.5]), tb, taps=()))      # the sampler after the hold's delay
>>> r = walk(configure(link))
>>> r.cursor, round(float(r.A_s), 4), r.fom["t_s"]
(7, 0.4499, 8)
"""

from __future__ import annotations

import dataclasses
import math
import warnings as _warnings
from dataclasses import dataclass, field
from typing import NamedTuple

import numpy as np
from scipy import optimize

from linkelf.blocks.analog import TxDriver
from linkelf.blocks.analog_dfe import AnalogDfe, _summer_notes, _summer_place_refusal
from linkelf.blocks.link import LinkError
from linkelf.blocks.noise import _SAID_BY_THE_CALLER, _unplaced_block_noise, _unweighed_block_noise, _warn_noise_not_taken
from linkelf.blocks.receiver import AdcQuantizer, Sampler, decision_delay_refusal, wired_decision_delay
from linkelf.blocks.paths import (PULSE_TOLERANCE, Path, PulseSpan, _clock_blocks, _clock_tone_list, _in_band, _left, _phased_frequencies,
                                  _span_said, _spanned, _voltage_sources,
                                  after_sampler, before_sampler, carried_psd, clock_spectra, clock_tones, is_sampler, jitter_levels, lead_of, main_tap,
                                  nonlinear_blocks, path_stages, rational_response, receiver_spectrum, rx_ffe, sampling_instant,
                                  tap_jitter_rms_v, tap_jitter_spectrum, transmitter, tx_spectrum)
from linkelf.blocks.stages import Decision, Filter, Source
from linkelf.blocks.transmitter import PamTransmitter
from linkelf.core.methods import TextSwitches
from linkelf.core.analysis import patterns as PT
from linkelf.core.analysis import bb_detector as BB
from linkelf.core.analysis import clock_path as CP
from linkelf.core.analysis import slicer_noise as SLN
from linkelf.core.analysis import jitter_to_voltage as JV
from linkelf.core.signal.analog import filters as AF
from linkelf.core.operators import transforms as R
from linkelf.core.signal.dsp import taps as E
from linkelf.core.analysis import eye as EYE
from linkelf.core.analysis import budget as NB
from linkelf.core.operators import distributions as P
from linkelf.core.signal.dsp import cdr as CDR
from linkelf.core.noise.jitter import (BoundedJitter, DutyCycle, FrequencyOffset, JitterNotTakenWarning, LaneSkew, PeriodicJitter,
                                      SpreadSpectrum, fold_to_band, timing_distribution)
from linkelf.core.signal.ams.phase_interpolator import PhaseInterpolator, rotation_hz
from linkelf.core.noise.phase_noise import SHARE_REPORTED, spectrum_variance
from linkelf.core.parameters import Parameters
from linkelf.core.signal.ams.converter import ConverterErrors
from linkelf.engines._jitter_account import warn_sheet_jitter, warn_untracked_jitter
from linkelf.engines.base import _polarity_note
from linkelf.engines.statistical import candidate as CD
from linkelf.engines.statistical import chain
from linkelf.engines.statistical import noise as SN
from linkelf.engines.statistical import report as RP
from linkelf.engines.statistical import _jitter_kernels as JK
from linkelf.engines.statistical import _lanes as LN
from linkelf.engines.statistical._error_ratio import bit_ratio, error_ratios
from linkelf.engines.statistical._records import fvec, quirks, truth, vec
from linkelf.engines.statistical.records import Rec
from linkelf.warn import LinkElfWarning

__all__ = ["WalkResult", "walk", "walk_parameters", "clock_lock", "tracked_rj_ui", "ClockJitter", "clock_jitter",
           "by_sides", "ClockRotation", "clock_rotation", "time_domain_stages", "refuse_time_domain_stages", "precoding_stages",
           "precoding_warning", "precoding_off", "spectra_at_rxffe_input", "BB_DRIFT_HARMONIC_UI", "READ_ONCE", "second_blocks",
           "walk_refusal", "moves_pulses", "stated_xt_phases", "EdgeJitterSlopeWarning", "ClockModelWarning"]

#: the stages a statistical run cannot take, by name, with why
_TIME_DOMAIN_ONLY = {
    "interferer": "a sinusoidal interferer is a deterministic tone, not a noise spectrum",
    "loss_step": "an optical loss that steps during the run (OpticalAttenuator's step_ui) changes the link with time, "
                 "so no one pulse response describes it",
    "slice_levels_step": "a slicer whose levels step during the run (DecisionFeedback's levels_step_ui) decides on two "
                         "sets of levels, so no one slicer describes it",
}

#: the stages of an enabled precoder and precoding decoder (P802.3dj D3.3 176.7.1.2), which a statistical run takes as off,
#: with what a warning calls them
_PRECODING = {"precoder": "its precoder", "precoding decoder": "its decoder"}

#: the switches of :class:`~linkelf.core.methods.TextSwitches` a walk of a link alone takes the text's way for a sequence detector's figure
#: (178A.1.10): the added noise a Gaussian, and the gain whatever the DFE's error ratio
_MLSE_TEXT = ("mlse_added_gaussian_noise", "mlse_whatever_der")


def _path_names(link) -> list:
    """The blocks on a link's paths, each once: the side chains', the through path's, the aggressors'."""
    names = [*(n for c in link.feeds.values() for n in c), *link.through, *(n for a in link.aggressors for n in a.blocks)]
    return list(dict.fromkeys(names))


def _stages_named(link, names) -> tuple:
    return tuple((n, s.name) for n in _path_names(link) if not link.blocks[n].bypass for s in link.blocks[n].stages() if s.name in names)


def time_domain_stages(link) -> tuple:
    """The (block, stage name) pairs of a link that only a time-domain run takes: a sinusoidal interferer, an optical loss that steps
    during the run, a slicer whose levels step during the run. A bypassed block is a
    through and counts for none. An enabled precoder or decoder is not one of them: a statistical run takes it as off
    (:func:`precoding_stages`).

    Examples
    --------
    >>> from linkelf.blocks import Link, PamTransmitter, Sampler, SineInterferer
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> si = SineInterferer("si", tb, amplitude_v=0.01)
    >>> time_domain_stages(Link.chain(PamTransmitter("tx", tb), si, Sampler("smp", tb, phase_samples=4)))
    (('si', 'interferer'),)
    """
    return _stages_named(link, _TIME_DOMAIN_ONLY)


def refuse_time_domain_stages(link) -> None:
    """Raise ``NotImplementedError`` naming each stage of :func:`time_domain_stages`: a statistical run reads a probability of a
    decision error and noise spectra, which those do not have."""
    held = time_domain_stages(link)
    if held:
        raise NotImplementedError("the statistical engine reads a probability of a decision error and noise spectra, which these do "
                                  "not have: " + "; ".join(f"{n}: {_TIME_DOMAIN_ONLY[s]}" for n, s in held) + ". Run the time-domain engine")


#: the kinds of block a walk reads one of: on each path its transmitter and its sampler, after the through path's sampler its
#: Rx FFE and its slicer, and on the link its clock recovery
READ_ONCE = ("transmitter", "sampler", "Rx FFE", "slicer", "clock recovery")
#: the kinds whose name takes "an"
_AN = {"Rx FFE": "an"}


def _names(steps, test) -> list:
    """The blocks of some steps that ``test`` picks, each once, in path order."""
    return list(dict.fromkeys(s.block.name for s in steps if test(s)))


def _takes_symbols(step) -> bool:
    """The transmitter of :func:`~linkelf.blocks.paths.transmitter`: a Filter of a block that takes symbols."""
    return isinstance(step.stage, Filter) and "symbols" in step.block.input_kinds


def _holds_taps(step) -> bool:
    """The Rx FFE of :func:`~linkelf.blocks.paths.rx_ffe`: a Filter of a block that holds taps."""
    return isinstance(step.stage, Filter) and hasattr(step.block, "taps")


def _slices(step) -> bool:
    """The slicer a walk reads: a block that decides on levels, a DFE or a sequence detector."""
    return isinstance(step.stage, Decision) and step.stage.acts == "slice" and hasattr(step.block, "levels_v")


def _clocks(link) -> list:
    """The blocks with a clock recovery's Decision, in the link's order: the first is the one :func:`walk` reads."""
    return [n for n, b in link.blocks.items() if any(isinstance(s, Decision) and s.acts == "clock" for s in b.stages())]


def second_blocks(link, *, paths=None, kinds=READ_ONCE) -> tuple:
    """Each block a walk would leave out because it reads one block of its kind (:data:`READ_ONCE`).

    Parameters
    ----------
    link : Link
    paths : tuple of Path, optional
        Its paths (:func:`~linkelf.blocks.paths.path_stages`); default: worked out here.
    kinds : sequence of str, default READ_ONCE
        The kinds to look for.

    Returns
    -------
    tuple of (kind, where, first, second)
        ``where`` is the path (``"through"``, or a crosstalk path's name) or ``"link"`` for a clock recovery; ``first`` the block a walk
        reads and ``second`` one it would leave out, each second block once, in path order. Empty: one of each at most. A transmitter
        and a sampler are counted on each path by itself, so a crosstalk path's own transmitter is not a second one of the through
        path's; a bypassed block has no stages and counts for none.

    Examples
    --------
    >>> from linkelf.blocks import DecisionFeedback, Link, PamTransmitter, Sampler
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> plain = Link.chain(PamTransmitter("tx", tb, n_levels=2), Sampler("smp", tb, phase_samples=4),
    ...                    DecisionFeedback("dfe", np.array([-1.0, 1.0]), tb))
    >>> second_blocks(plain)
    ()
    >>> second_blocks(plain.insert(DecisionFeedback("dfe2", np.array([-1.0, 1.0]), tb), after="dfe"))
    (('slicer', 'through', 'dfe', 'dfe2'),)
    """
    paths = path_stages(link) if paths is None else paths
    out, seen = [], set()
    for i, p in enumerate(paths):
        found = {"transmitter": _names(p.steps, _takes_symbols), "sampler": _names(p.steps, is_sampler)}
        if i == 0:
            after = after_sampler(p)
            found.update({"Rx FFE": _names(after, _holds_taps), "slicer": _names(after, _slices)})
        for kind in kinds:
            names = found.get(kind, [])
            for n in names[1:]:
                if (kind, n) not in seen:
                    seen.add((kind, n))
                    out.append((kind, p.name, names[0], n))
    if "clock recovery" in kinds:
        clocks = _clocks(link)
        out += [("clock recovery", "link", clocks[0], n) for n in clocks[1:]]
    return tuple(out)


def _refuse_second_blocks(link, *, paths=None, kinds=READ_ONCE) -> None:
    """Raise ``NotImplementedError`` naming each pair of :func:`second_blocks`: a statistical run reads one block of each of those kinds,
    and would leave the second out."""
    held = second_blocks(link, paths=paths, kinds=kinds)
    if held:
        where = {"through": "the through path", "link": "the link"}
        raise NotImplementedError("the statistical engine reads one block of each of these kinds and would leave the second out: " + "; ".join(
            f"{first} and {second} are both {_AN.get(kind, 'a')} {kind} on {where.get(at, f'the crosstalk path {at!r}')}"
            for kind, at, first, second in held)
            + ". Take the second off the link, or run it in the time domain")


def _through(paths, link, sheet) -> tuple:
    """What a walk reads of a link's through path before any number, ``(sampler, after, rxffe, dfe, tx)``: its sampler, the steps after it,
    its Rx FFE, its slicer and its transmitter, with what it refuses there (see :func:`walk`'s Raises)."""
    if not any(is_sampler(s) for s in paths[0].steps):
        raise ValueError("a link needs a sampler to reach a decision")
    _refuse_second_blocks(link, paths=paths)                                    # one of each kind it reads
    sampler = next(s.block for s in paths[0].steps if is_sampler(s))
    after = after_sampler(paths[0])
    rxffe = rx_ffe(after)
    dfe = next((s.block for s in after if _slices(s)), None)
    tx = transmitter(before_sampler(paths[0]))
    if tx is None:
        raise ValueError("a through path needs a transmitter")
    _refuse_other_transmitter(paths)                                            # a TxDriver of symbols first, say
    ahead = sorted({s.block.name for s in before_sampler(paths[0])[: next(i for i, s in enumerate(paths[0].steps) if s.block is tx)]})
    if ahead:
        raise NotImplementedError(f"{', '.join(ahead)} before the transmitter {tx.name!r}: the statistical engine reads the transmit DSP "
                                  "from the transmitter; give it its level table, Tx FFE and memoryless DPD (PamTransmitter(levels=..., "
                                  "ffe=..., dpd=...)), and its precoder (precoder=...)")
    if dfe is not None and _detects_sequences(dfe):
        _refuse_sequence_detector(dfe, tx, sheet)
    if dfe is not None:
        _refuse_slicer_comparators(dfe)                                         # its comparators, the time domain's
    cdr = _clock(link)
    _refuse_summer(link, dfe, cdr)                                              # an analog DFE's parts that are not linear
    if cdr is not None:                                     # its decisions' delay is the wiring's
        _decisions_delay(link, sampler, dfe, cdr)
        _refuse_vote_with_edge_offset(cdr)
    return sampler, after, rxffe, dfe, tx


def _refuse_vote_with_edge_offset(cdr) -> None:
    """A clock recovery's majority vote with an edge comparator's offset of either sign, refused, before
    any warning of its settings and with a given ``clock`` too: what :func:`walk_refusal` reads, and
    :func:`_bb_clock` reads it again, for the internal pattern walk, which calls it with no :func:`_through`."""
    if cdr.phase_detector.edge_offset_v and cdr.loop_design().vote:
        raise NotImplementedError(f"{cdr.name}: a majority vote with an edge comparator's offset (edge_offset_v="
                                  f"{float(cdr.phase_detector.edge_offset_v):g} V): the offset makes the outputs of NRZ's rising and "
                                  "falling transitions alternate between their own means, and the vote's gain, law and own noise about "
                                  "them are not derived (the walk's are those of identically distributed outputs, which at U = 16 and "
                                  "0.08 V ran a narrower loop than the time domain's): run the link in the "
                                  "time domain")


def _refuse_slicer_comparators(dfe) -> None:
    """A slicer built with its comparators (offsets per interleaved group, a minimum overdrive), refused: a walk judges
    one threshold per level on the pulse's PDF, and its comparators' thresholds per group and their coin within a band are read by the
    time domain (``DecisionFeedback.comparators``)."""
    if getattr(dfe, "comparators", False):
        raise NotImplementedError(f"{dfe.name}: a slicer with its comparators' offsets or a minimum overdrive decides "
                                  "against a threshold of its own per interleaved group, and at random within the overdrive; a walk judges "
                                  "one threshold per level: run the link in the time domain")


def _refuse_summer(link, dfe, cdr) -> None:
    """An analog DFE at its system level, refused where the walk cannot take it: not right after the sampler (its
    summer is the sampler's node), a summer's linear range or its circuit's compression (not linear), and a bang-bang clock recovery,
    which reads its edges on the summer with the feedback at the edge instant, where the walk's detector curve reads the pulse before
    it."""
    refused = _summer_place_refusal(link)
    if refused:
        raise LinkError(refused)
    if not (isinstance(dfe, AnalogDfe) and dfe.summer):
        return
    if dfe.compresses:
        raise NotImplementedError(f"{dfe.name}: its summer's cursor pair compresses (circuit_compression), which is not linear"
                                  ": run the link in the time domain, or give circuit_compression=False")
    if dfe.range_in_run_v is not None:
        raise NotImplementedError(f"{dfe.name}: the summer's linear range (summer_range_v={dfe.range_in_run_v:g} V) clips the slicer's "
                                  "input, which is not linear: run the link in the time domain")
    if cdr is not None and cdr.phase_detector.edge_samples:
        raise NotImplementedError(f"{dfe.name}: an analog DFE gives {cdr.name}'s bang-bang detector its edge samples read on its summer, "
                                  "the feedback at the edge instant, and the walk's detector curve reads the pulse before the summer: run "
                                  "the link in the time domain")


def _dfe_cancels(dfe) -> np.ndarray:
    """What a decision device's feedback cancels at its post-cursors, per unit of its outer level: the taps its hardware applies
    through what each does there (the equalizer contract, an analog DFE's shares times its tap DAC's taps; the DSP
    DFE's taps as they are, to the bit)."""
    if isinstance(dfe, AnalogDfe):
        return dfe.cancels()
    return np.asarray(dfe.realized_taps() if hasattr(dfe, "realized_taps") else dfe.taps, dtype=float)


def _summer_jitter(dfe, sampler) -> tuple:
    """An analog DFE's feedback moved by the clock's random jitter, a Gaussian variance at the slicer (V^2), and what it leaves out:
    the sampler's own random jitter, white from UI to UI; its other jitter, and a clock recovery's, which moves slowly
    and so moves a period little, not taken."""
    if not (isinstance(dfe, AnalogDfe) and dfe.summer and np.size(dfe.taps)):
        return 0.0, []
    var = dfe.jitter_var_v2(float(getattr(sampler, "jitter_rj_ui", 0.0)))
    slow = dfe.summer_tau_ui > 0.0 or dfe.summer_window_ui > 0.0
    other = bool(getattr(sampler, "jitter_dd_ui", 0.0) or getattr(sampler, "jitter_extra", ()) or getattr(sampler, "jitter_sources", ()))
    said = [f"{dfe.name}: its feedback's move under the clock's jitter is taken from {sampler.name}'s random jitter alone, white from UI to "
            "UI; its other jitter moves the feedback too, which only a time-domain run takes"] if slow and other else []
    return var, said


def _edge_skew(cdr) -> float:
    """A bang-bang loop's edge samples' skew against its data samples, UI, from its clock path's terms: its lock moves
    the data samples by minus it."""
    terms = getattr(cdr, "clock_terms", None)
    return float(sum(t.size_ui for t in terms(0.0) if t.kind == "static" and not t.data)) if callable(terms) else 0.0


def _clock_phases(cdr) -> tuple:
    """A clock path's offsets of more than two phases, centred (the loop absorbs their mean), UI; () with none or two."""
    terms = getattr(cdr, "clock_terms", None)
    if not callable(terms):
        return ()
    return next((tuple(t.values_ui) for t in terms(0.0) if t.kind == "per-phase" and len(t.values_ui) > 2), ())


def _clock_path_on_sampler(link):
    """The link with its clock recovery's clock path and its reference clock on the sampler it
    times, as the walk takes a sampler's own jitter inside the loop: two phases' offsets as a duty-cycle distortion of their
    difference (their mean the loop absorbs), the path's and the reference clock's random jitter in quadrature with the sampler's,
    their timing sources and tones beside the sampler's, the reference clock's dual-Dirac as the sampler's (a ``NotImplementedError``
    where the sampler states one too: two dual-Diracs on one clock are not one); its edge skew moves the lock (:func:`_edge_skew`);
    more phases by the moved pulses (:func:`_clock_phases`)."""
    import warnings as _w

    from linkelf.blocks.clock import ClockRecovery

    for r in link.routes:
        cdr = link.blocks.get(r.source)
        if r.setting != "timing" or not isinstance(cdr, ClockRecovery):
            continue
        terms = cdr.clock_terms(1.0 / link.blocks[r.target].timebase.ui_s)
        moved = [t for t in terms if t.kind != "static"]
        if not moved:
            continue
        smp = link.blocks[r.target]
        rj, sources, extra = float(smp.jitter_rj_ui), tuple(smp.jitter_sources), tuple(smp.jitter_extra)
        dd = float(smp.jitter_dd_ui)
        for t in moved:
            if t.kind == "per-phase":
                if len(t.values_ui) == 2:
                    extra += (DutyCycle(float(t.values_ui[0] - t.values_ui[1])),)
            elif t.kind == "random":
                rj = float(np.hypot(rj, t.size_ui))
            elif t.kind == "two-point":
                if dd:
                    raise NotImplementedError(f"{cdr.name}: its {t.source} ({t.size_ui:g} UI) beside {r.target}'s own dual-Dirac "
                                              f"({dd:g} UI): the walk takes one dual-Dirac on a clock, and two are not one; run the "
                                              "link in the time domain, or state one of them")
                dd = float(t.size_ui)
            elif t.kind == "spectrum":
                sources += (t.spectrum,)
            elif t.kind == "tone":
                extra += (PeriodicJitter(((float(t.size_ui), float(t.f_hz)),)),)
        with _w.catch_warnings():                               # the path's terms are the clock's own, not a double count
            _w.simplefilter("ignore")
            link = link.replace(r.target, dataclasses.replace(smp, jitter_rj_ui=rj, jitter_dd_ui=dd, jitter_sources=sources,
                                                              jitter_extra=extra))
    return link


def _name_of(link, block) -> str:
    """The name ``link`` holds ``block`` by on its through path."""
    return next((n for n in link.through if link.blocks[n] is block), block.name)


def _decisions_delay(link, sampler, dfe, cdr) -> int:
    """How many UI the decisions a walk's clock recovery reads reach it after their samples, from the wiring
    (:func:`~linkelf.blocks.receiver.wired_decision_delay`): the Rx FFE's cursor between the sampler and the slicer the
    walk reads (``dfe``), and a sequence detector's ``depth``. A declared ``decision_delay_ui`` that is not it is refused, as every
    engine refuses it (a ValueError naming the value)."""
    through = list(link.through)
    at = _name_of(link, sampler)
    observe = _name_of(link, dfe) if dfe is not None else (cdr.observe or through[-1])
    if observe not in through[through.index(at) + 1:]:
        observe = at
    why = decision_delay_refusal(cdr, link, at, observe)
    if why:
        raise ValueError(why)
    return wired_decision_delay(link, at, observe)


def _refuse_other_transmitter(paths) -> None:
    """Raise ``NotImplementedError`` when a path's transmitter, the first block whose Filter takes the symbols, is not a
    :class:`~linkelf.blocks.transmitter.PamTransmitter`, from which a walk reads the levels, the Tx FFE, the noise and the jitter: a
    :class:`~linkelf.blocks.analog.TxDriver` with ``kind="symbols"``, say. The message names the block and what to put first."""
    for p in paths:
        tx = transmitter(before_sampler(p))
        if tx is None or isinstance(tx, PamTransmitter):
            continue
        where = "the through path" if p.kind == "THRU" else f"the crosstalk path {p.name!r}"
        put = ""
        if isinstance(tx, TxDriver):
            table = "" if tx.rlm == 1 else f", levels=rlm_levels({tx.n_levels}, {tx.rlm:g}, rlm_direction={tx.rlm_direction!r})"
            whose = "" if tx.rlm == 1 else " (rlm_levels, of linkelf.core.signal.sources.stimulus, gives its R_LM as a level table)"
            put = (f", PamTransmitter(..., n_levels={tx.n_levels}, amplitude_v={tx.gain:g}{table}), and the driver behind it as "
                   f'TxDriver(..., kind="waveform", gain=1), which gives the same waveform{whose}')
        raise NotImplementedError(f"{tx.name}: the first block of {where} to take the symbols is a {type(tx).__name__}, and the "
                                  "statistical engine reads a transmitter's levels, Tx FFE, noise and jitter from a PamTransmitter: put "
                                  f"a PamTransmitter first{put}; or run the link in the time domain")


def _detects_sequences(block) -> bool:
    """Whether a block decides by sequences: a Decision stage named ``"detect"`` (:class:`~linkelf.blocks.receiver.MlseDetector`), which
    a walk reads by its error events (IEEE P802.3dj D3.3 178A.1.10, a draft), not by a slicer's thresholds."""
    return any(isinstance(s, Decision) and s.name == "detect" for s in block.stages())


def _refuse_sequence_detector(det, tx, sheet) -> None:
    """What a walk refuses of a sequence detector (:func:`walk`'s Raises): a target of other than one tap and a level table. A clock
    recovery on it declaring another delay of its decisions than the wiring's is refused with any detector (:func:`_decisions_delay`)."""
    if len(det.taps) != 1:
        raise NotImplementedError(f"{det.name}: the figure of a sequence detector (IEEE P802.3dj D3.3 178A.1.10) is that of the target "
                                  f"1 + b1 D, one tap; this one has {len(det.taps)}. Run it in the time domain")
    if not sheet and tx is not None and not getattr(tx, "equal_levels", True):
        raise NotImplementedError(f"{det.name}: the error events of a sequence detector (178A.1.10) are those of equally spaced levels, "
                                  f"and {tx.name} holds a level table. Run it in the time domain")


def _sequence_placement(name, placement) -> None:
    """A walk reads a sequence detector's figure from the noise and the residual ISI spectra at the Rx FFE's output (178A.1.10.3),
    which the ``"physical"`` definitions give; ``name`` is the detector's, or the sheet's MLSE."""
    if placement != "physical":
        raise ValueError(f'{name}: the figure of a sequence detector (IEEE P802.3dj D3.3 178A.1.10) reads the noise and residual ISI '
                         f'spectra at the Rx FFE\'s output (178A.1.10.3), which the "physical" noise definitions give: walk it with '
                         f'placement="physical"')


def _curved_refusal(link) -> str:
    """Why the statistical engine refuses ``link``, or ``""`` when every curve of it is linear.

    A pulse response describes a link only while every block's curve is linear: after a curve with memory before it (a dispersed
    field into a photodiode's square law, a driver that compresses before a filter) the decision is not a sum of shifted pulses. The
    statistical engine judges linear links; a link with any other curve runs in the time-domain engine, which runs each block's filter
    and then its curve, sample by sample, on the signal and its noise. A CTLE whose differential pair compresses is named apart: the
    time domain runs its pair's law inside the degeneration's loop, before its load, on the signal with the CTLE's input-referred
    noise, and adds the circuit's own noise and its output-referred forms after the pair, uncompressed. The curved blocks are
    :func:`~linkelf.blocks.paths.nonlinear_blocks`'s.

    Parameters
    ----------
    link : Link

    Returns
    -------
    str
        The refusal, naming the curved blocks and the time-domain engine; ``""`` for a link whose curves are all linear.

    Examples
    --------
    >>> from linkelf.blocks import Link, PamTransmitter, Sampler, TxDriver
    >>> from linkelf.blocks.stages import TransferCurve
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> drv = TxDriver("drv", tb, bandwidth_hz=20e9, kind="waveform")
    >>> link = Link.chain(PamTransmitter("tx", tb), drv, Sampler("smp", tb, phase_samples=4))
    >>> _curved_refusal(link)
    ''
    >>> _curved_refusal(link.replace("drv", drv.with_curve(TransferCurve.compression(input_1db_v=0.6, source="data sheet"))))[:70]
    "the statistical engine judges links whose curves are all linear: 'drv'"
    """
    from linkelf.blocks.analog import Ctle
    from linkelf.blocks.paths import nonlinear_blocks

    bent = nonlinear_blocks(link)
    if not bent:
        return ""
    names = ", ".join(repr(n) for n in bent)
    pairs = [n for n in bent if isinstance(link.blocks[n], Ctle) and link.blocks[n].compresses]
    why = "" if not pairs else (
        f" ({', '.join(repr(n) for n in pairs)}: a CTLE whose differential pair limits its current to its tail current"
        ". For it the time-domain engine runs the pair's law inside the degeneration's loop, before the load, on the "
        "signal with the CTLE's input-referred noise, and adds the circuit's own noise and the CTLE's output-referred noise after the "
        "pair, uncompressed; its circuit without i_tail_a, or with circuit_compression=False, is its small-signal transfer, which a "
        "statistical run takes)")
    return (f"the statistical engine judges links whose curves are all linear: {names} "
            f"{'has a curve' if len(bent) == 1 else 'have curves'} that {'is' if len(bent) == 1 else 'are'} not, so no pulse response "
            "describes the link. Run it in the time-domain engine (TimeDomainEngine), which runs each block's filter and then its "
            f"curve on the signal and its noise{why}")


def walk_refusal(conf) -> str:
    """Why ``StatisticalEngine().run(conf)`` would refuse a configured link, or ``""`` when it would not.

    What it reads before it computes a pulse: a stage only a time-domain run takes (:func:`refuse_time_domain_stages`); a link whose
    curves are not all linear, which the engine refuses, naming its curved blocks and the time-domain engine; the
    network sections, built as a run builds them (a grid too short for one is refused there); then what a walk of a link built from
    blocks refuses (:func:`walk`: no
    sampler, a second block of a kind it reads one of, no transmitter, a transmitter that is not a PamTransmitter (a TxDriver that takes
    the symbols), a block ahead of the transmitter, a sequence detector whose target
    has more than one tap or on a level table, a clock recovery that declares another delay of its decisions than the wiring's, a clock recovery's majority vote with an edge comparator's offset, a slicer with its
    comparators' offsets or overdrive), and a sequence detector
    in the default run's ``placement``, ``"slicer"`` (its figure needs ``"physical"``). What only the numbers show (a
    sampling instant outside the pulse, say) is not read here. An enabled precoder is taken as off, as a run takes it.

    Parameters
    ----------
    conf : ConfiguredLink

    Returns
    -------
    str
        The message the run would raise, ``""`` for none.

    Examples
    --------
    >>> from linkelf.blocks import DecisionFeedback, Link, PamTransmitter, Sampler, SineInterferer
    >>> from linkelf.core.types import TimeBase
    >>> from linkelf.system import configure
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> link = Link.chain(PamTransmitter("tx", tb, n_levels=2), Sampler("smp", tb, phase_samples=4),
    ...                   DecisionFeedback("dfe", np.array([-1.0, 1.0]), tb))
    >>> walk_refusal(configure(link))
    ''
    >>> walk_refusal(configure(link.insert(SineInterferer("si", tb, amplitude_v=0.01), after="tx")))[:60]
    'the statistical engine reads a probability of a decision err'
    """
    try:
        from linkelf.engines.statistical.engine import _refuse_curved_link

        refuse_time_domain_stages(conf.link)
        _refuse_curved_link(conf.link)                               # a curve that is not linear: the time domain's
        link = precoding_off(conf.link).with_sections(rules=conf.engine.section_rules)    # as a run builds them
        dfe = _through(path_stages(link), link, sheet=False)[3]
        if dfe is not None and _detects_sequences(dfe):              # a run's default placement is "slicer"
            _sequence_placement(dfe.name, "slicer")
    except (NotImplementedError, ValueError) as e:
        return str(e)
    return ""


def precoding_stages(link) -> tuple:
    """The (block, stage name) pairs of a link that precode or decode: an enabled precoder (P802.3dj D3.3 176.7.1.2; on its own, or a
    :class:`~linkelf.blocks.transmitter.PamTransmitter`'s ``precoder``, an aggressor's too) and an enabled precoding decoder. A
    bypassed block, or one not enabled, counts for none.

    A statistical run takes them as off (:func:`precoding_off`). The precoder of 135.5.7.2 (IEEE Std 802.3-2022, which
    176.7.1.2 names) maps independent, equally likely symbols to independent, equally likely symbols: given the symbols before, each
    precoded one is its own symbol less the last precoded one, mod M, so it is equally likely and independent of them. Those are the
    statistics a pulse's PDF assumes, so the margin, A_ni and the error ratio at the detector of a precoded link
    are those of the link with the precoder off, exactly. The margin judges the detector before any decoding: the target detector error ratio of
    Annex 178A is the probability of the initial error of a burst (178A.1.9.2, NOTE 2, of the draft). What a statistical run does not
    give is the decoded error ratio: the decoder makes two errors of one decision error, and two of a burst of alternating ones, so it
    depends on the bursts a DFE's error propagation makes, which the statistical engine does not model (``precoding_2026-11-12.json`` records 0.55 to 2.03 times the unprecoded error ratio, by the DFE's feedback). The time-domain
    engine decodes and counts it.

    Examples
    --------
    >>> from linkelf.blocks import DecisionFeedback, Link, PamTransmitter, RxPrecodingDecoder, Sampler, TxPrecoder
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> tx = PamTransmitter("tx", tb, precoder=TxPrecoder("pre", tb, enabled=True))
    >>> link = Link.chain(tx, Sampler("smp", tb, phase_samples=4), DecisionFeedback("dfe", np.array([-1.0, -1 / 3, 1 / 3, 1.0]), tb),
    ...                   RxPrecodingDecoder("dec", tb, enabled=True))
    >>> precoding_stages(link), precoding_stages(precoding_off(link))
    ((('tx', 'precoder'), ('dec', 'precoding decoder')), ())
    """
    return _stages_named(link, _PRECODING)


def precoding_warning(held) -> str:
    """The warning of a statistical run on a link that precodes: ``held`` names them (:func:`precoding_stages`), and the run took them
    as off. The margin, A_ni and the error ratio at the detector are exact; the decoded error ratio is not given.

    Examples
    --------
    >>> precoding_warning((("tx", "precoder"), ("dec", "precoding decoder")))[:62]
    'precoding taken as off (tx: its precoder; dec: its decoder): p'
    """
    named = "; ".join(f"{n}: {_PRECODING[s]}" for n, s in held)
    return (f"precoding taken as off ({named}): precoded symbols that are independent and equally likely are so again (P802.3dj D3.3 "
            "176.7.1.2), so COM, A_ni and the error ratio at the detector are exact; the decoded error ratio, which the decoder makes "
            "of the detector's errors (two of one, two of a burst of alternating ones), is not given, and a run's error ratios are "
            "the detector's: count the decoded one in the time-domain engine")


def precoding_off(link):
    """``link`` with every precoder and precoding decoder of :func:`precoding_stages` turned off (``enabled=False``; a transmitter's
    own precoder in place), as a statistical run takes them; the link itself when none is on. A new link, not an edit.
    """
    from linkelf.blocks.receiver import RxPrecodingDecoder
    from linkelf.blocks.tx_dsp import TxPrecoder

    held = dict.fromkeys(n for n, _ in precoding_stages(link))
    if not held:
        return link
    blocks = dict(link.blocks)
    for n in held:
        b = blocks[n]
        if isinstance(b, (TxPrecoder, RxPrecodingDecoder)):
            blocks[n] = b.with_settings(enabled=False)
        else:                                                              # a transmitter's own
            blocks[n] = b.with_settings(precoder=b.precoder.with_settings(enabled=False))
    return dataclasses.replace(link, blocks=blocks, adapters=dict(link.adapters), aggressors=list(link.aggressors), routes=list(link.routes),
                               feeds=dict(link.feeds), feed_symbols=dict(link.feed_symbols))


class _WhenRead:
    """A field of :class:`WalkResult` worked out when it is first read: the error ratios, whose reading of a clock's bounded jitter and
    tones costs seconds to minutes where the walk costs hundredths. The walk sets :data:`_UNREAD`; the first reading of either works
    out both (:func:`~linkelf.engines.statistical._error_ratio.error_ratios`) and keeps them."""

    def __init__(self, name: str):
        self.key = f"_{name}"

    def __get__(self, result, owner=None):
        if result is None:
            return None                                          # the field's default
        if isinstance(result.__dict__[self.key], str):           # _UNREAD, also after a copy or a pickle
            result.__dict__["_ser"], result.__dict__["_ber"] = error_ratios(result)
        return result.__dict__[self.key]

    def __set__(self, result, value):
        result.__dict__[self.key] = value


#: what a walk leaves in ``ser`` and ``ber`` until one of them is read (a string, which no error ratio is)
_UNREAD = "not read yet"


@dataclass
class WalkResult:
    """What a walk found.

    Attributes
    ----------
    margin_db, A_s, A_ni : float
        The slicer margin at the detector error ratio, the signal and the interference and noise there. The margin reads each clock
        tone the walk took at its peak, to first order through the slope (the annexes' form); the error ratio of an edge-mode or
        moved-pulse link (:func:`~linkelf.system.link_analysis.walk_ber`) reads the largest over its phase, by its arcsine law, with
        the exact moves. Where a tone dominates the two disagree (on a one-pole link at 1e-3 the peak's count was half the time
        domain's for a tone of 0.25 UI, the arcsine reading inside its interval): judge a BER target by the error ratio.
    cursor : int
        The sampling instant, in samples of the pulse, from 0.
    pulses : dict
        ``{path name: equalized pulse}``, as the decision device sees it: on a link whose polarity the receiver corrected, negated
        (the module notes).
    pdf, cdf : BinnedPdf, numpy.ndarray
        The interference and noise at the decision.
    budget : Rec
        The sigma terms and the component PDFs.
    xt_phases : tuple of int
        Each crosstalk path's sampling phase, in samples, in the link's order.
    fom : Rec
        What the figures were read from, as a search's result holds it, and ``n_levels``, the link's number of levels. With a
        Mueller-Muller clock recovery also ``mm_clock``:
        its lock on the loop's phase axis (``lock_ui``, from the sampler's phase, positive later; the instant is
        ``t_s`` - 1 + ``ts_fraction``), its detector's gain there (``gain``, V per UI) and the loop as it runs (``loop``, a
        :class:`~linkelf.core.analysis.clock_path.LoopDesign`: its gains times that gain over ``pd_gain``, its decisions' delay from
        the wiring). With a bang-bang clock recovery under a drift also ``bb_orbit``: the loop's orbit under the drift
        (:class:`~linkelf.core.analysis.clock_path.BbOrbit`), whose spread, lag and bounded term the jitter takes where it holds.
    warnings : tuple of str
    chans : list of Rec
        One record per path the walk took, the through path first and then each crosstalk path in the link's order: its kind
        (``type``), its pulse and impulse responses with the transmitter and the analog receiver before the Rx FFE
        (``pulse_response_w_CFT_TXFFE_noRxFFE``, ``ctle_imp_response``) and equalized (``eq_pulse_response``, ``eq_imp_response``), its
        pulse sampled at the cursor's phase, and ``pdfr``, the PDF of its interference at its sampling phase (the through path's
        residual after the DFE). The budget's spectra and the figures are summed from them; left out of the result's repr.
    levels_v, thresholds_v : numpy.ndarray or None
        With a level table or set thresholds: the levels at the decision and the slicer's thresholds, as the decision
        device sees them (after the receiver's correction of a link that inverts); None otherwise.
    margins : LevelMargins or None
        With them: each side of each eye (:func:`~linkelf.core.analysis.patterns.shared_pdf_margins`); ``margin_db`` is the worst, -inf
        where a side's threshold lies at or past its level.
    ser, ber : float or None
        The symbol and bit error ratios at the slicer, at the detector: on a link that precodes they are not the decoded ones.
        On equally spaced levels with no thresholds set, the thresholds half-way between the levels and the Gaussian terms in
        closed form (what :func:`~linkelf.system.link_analysis.walk_ber` returns); with a level table or set thresholds, at those
        thresholds, summed from the PDF (:func:`~linkelf.core.analysis.patterns.shared_pdf_errors`), whose Gaussian ends at about
        1e-12 of the target: a ratio near or below that reads low. ``ber`` takes one bit per error to a neighbouring level of
        Gray-coded levels and is None where their number is not a power of two (PAM6: the bits are the mapping's). Both None on a
        sheet's link and on one that ends in a sequence detector. Worked out when first read and then kept: a clock's bounded jitter
        and tones make it slower than the walk, from a tenth of a second to minutes.
    level_ser : numpy.ndarray or None
        With them: the symbol error ratio given each level.
    clock : BbOperatingPoint or None
        With a bang-bang clock recovery: its operating point, the gain, residual and hunting solved together (the module notes);
        None otherwise.
    interpolator : InterpolatorJitter or None
        With a clock recovery's ``interpolator``, or a Mueller-Muller one's ``pi_steps_per_ui`` alone (an ideal interpolator of that
        step): what it adds at the sampling instants (:func:`~linkelf.core.analysis.clock_path.interpolator_jitter`); None otherwise.
    jitter_ui : tuple or None
        ``(rj_ui, dd_ui)``: the random jitter (RMS) and the dual-Dirac amplitude at the sampling instants that the budget took, UI.
    spans : dict
        ``{path name: PulseSpan}`` (:class:`~linkelf.blocks.paths.PulseSpan`): the span each path's pulse was formed
        over, in UI from the transmitter's start, how it was set (``rule``: ``"link"``, found from the link's blocks; ``"given"``;
        ``"firs"``, a sheet's link) and what the path's response holds past it, as far as it was followed (``followed_ui``):
        ``left_sum``, the sum of the magnitudes of the cursors past the span at the sampling phase (a crosstalk path's worst phase),
        through the Rx FFE, over the main cursor, and ``left_rms``, the root of the sum of their squares over it. The through path's is
        ``spans["through"]``.
    mlse : Rec or None
        With a sequence detector (an :class:`~linkelf.blocks.receiver.MlseDetector` on the link, or a sheet's MLSE; IEEE P802.3dj D3.3
        178A.1.10, a draft): ``margin_dfe_db`` (the margin of the one-tap DFE in its place), ``delta_margin_db`` (the modification
        of Equation (178A-49), floored at 0), ``DER_DFE``, ``DER_MLSE`` (the sum of Equation (178A-50), a detector error ratio of error
        events, one-sided as DER_DFE is), ``DER_MLSE_trunc``, ``g_an`` (the added noise's scale, 178A.1.10.1), ``b1`` (the target's
        tap) and ``depth`` (the block's decision delay, None for a sheet's DFE; the figure does not read it). ``margin_db`` is ``margin_dfe_db`` (the
        text's COM_DFE) plus the modification. None otherwise.
    """

    margin_db: float
    A_s: float
    A_ni: float
    cursor: int
    pulses: dict
    pdf: object
    cdf: np.ndarray
    budget: Rec
    xt_phases: tuple
    fom: Rec
    warnings: tuple = ()
    chans: list = field(default_factory=list, repr=False)
    levels_v: np.ndarray | None = None
    thresholds_v: np.ndarray | None = None
    margins: object = None
    ser: float | None = field(default=None, repr=False)          # worked out when read (_WhenRead, below): printing a result reads neither
    ber: float | None = field(default=None, repr=False)
    level_ser: np.ndarray | None = None
    clock: object = None
    interpolator: object = None
    jitter_ui: tuple | None = None
    mlse: object = None
    spans: dict = field(default_factory=dict)


WalkResult.ser, WalkResult.ber = _WhenRead("ser"), _WhenRead("ber")          # after the decorator, which takes the fields' default, None


def _pulse(path, f_b, m, q, length=None, lead=0, span_ui=None):
    """A path's impulse response, pulse, transmitter and span (:func:`~linkelf.blocks.paths.path_pulse`), with the walk's Tx FFE; the
    walk says what a span leaves out in its own warnings."""
    def ffe(taps, main, m, pulse):
        return CD.ffe_on_pulse(taps, main, m, pulse, circular=q.circular_ffe)

    return _spanned(path, f_b, m, length=length, lead=lead, ffe=ffe, span_ui=span_ui)


def _ffe_post_ui(rxffe) -> int:
    """The UIs an Rx FFE's taps after its cursor put a response later: its last tap that is not 0, counted from the cursor."""
    if rxffe is None:
        return 0
    on = np.flatnonzero(np.asarray(rxffe.taps))
    return max(int(on[-1]) - int(rxffe.cursor), 0) if on.size else 0


def _through_ffe(span, pulse, rxffe, m) -> np.ndarray:
    """A path's response as far as it was followed (its pulse, then what lies past the span), through the Rx FFE, with room after it
    for what the FFE's taps after its cursor put later."""
    tail = span.tail if span.tail is not None else np.zeros(0)
    if rxffe is None:
        return np.r_[pulse, tail]
    return CD.ffe_on_pulse(rxffe.taps, rxffe.cursor, m, np.r_[pulse, tail, np.zeros(_ffe_post_ui(rxffe) * m)])


def _past_decision(span, pulse, rxffe, m, phase, main) -> tuple:
    """What a path's response holds past its pulse, at the decision: through the Rx FFE (the part its taps after
    the cursor put past the pulse included), at the sampling phase ``phase`` (None: a crosstalk path's worst phase), over the main
    cursor ``main``. By UI past the pulse, the sum of the magnitudes of the UI-spaced samples from that UI on; the root of the sum
    of all their squares; and the path's own estimate of what lies past where its response was followed to, as a sum and a root
    of a sum of squares, rescaled from the pulse's peak to the main cursor."""
    tail = span.tail if span.tail is not None else np.zeros(0)
    peak = float(np.max(np.abs(np.r_[pulse, tail])))
    own = _left(tail, m, peak) if tail.size and peak else (0.0, 0.0, None)      # as the path measured what it followed
    scale = peak / abs(main)
    more_sum = max(span.left_sum - own[0], 0.0) * scale if span.left_sum > own[0] else 0.0
    more_rms = float(np.sqrt(max(span.left_rms ** 2 - own[1] ** 2, 0.0))) * scale if span.left_rms > own[1] else 0.0
    past = np.abs(_through_ffe(span, pulse, rxffe, m)[pulse.size:]) / abs(main)
    past = np.r_[past, np.zeros(-past.size % m)].reshape(-1, m)               # by UI past the pulse, each phase a column
    if not past.size:
        return np.zeros(1), 0.0, more_sum, more_rms
    sums = np.cumsum(past[::-1], axis=0)[::-1]                                # what lies from each UI on
    squares = (past ** 2).sum(axis=0)
    if phase is None:
        return sums.max(axis=1), float(np.sqrt(squares.max())), more_sum, more_rms
    column = (int(phase) - pulse.size) % m
    return sums[:, column], float(np.sqrt(squares[column])), more_sum, more_rms


def _span_with_ffe(span, pulse, rxffe, m, phase, main, tolerance=PULSE_TOLERANCE) -> int:
    """The samples a path's pulse needs at the decision: the shortest span, in whole UI from the pulse's own, past
    which the response through the Rx FFE adds to ``tolerance`` of the main cursor ``main`` at most, at the sampling phase
    (``phase`` None: a crosstalk path's worst phase), the path's estimate of what lies past where it was followed counted in. A
    path's own span is measured against its pulse's peak at the worst phase and before the FFE: the main cursor may be smaller
    than the peak, and the FFE's taps after its cursor put the response later by their span, so a pulse cut where the response
    before the FFE ends loses what they bring. The pulse's own size where that is within the tolerance already, and where the
    path's own span stopped at its limit or its response was not followed to its end (``limited``: the walk says so); all that
    was followed where no span is within the tolerance otherwise."""
    if not main or span.limited:
        return pulse.size
    sums, _, more, _ = _past_decision(span, pulse, rxffe, m, phase, main)
    ok = np.flatnonzero(sums + more <= tolerance)
    return pulse.size + (int(ok[0]) if ok.size else sums.size) * m


def _span_at_decision(span, pulse, rxffe, m, phase, main, tolerance=PULSE_TOLERANCE) -> PulseSpan:
    """A path's span as a walk reports it: what the path's response holds past the span, through the Rx FFE (the
    part its taps after the cursor put past the span included), at the sampling phase ``phase`` (None: a crosstalk path's worst
    phase), over the main cursor ``main``; where the response was not followed to its end, with the path's own estimate of the
    rest, rescaled. A span found from the link that leaves out more than ``tolerance`` so measured is ``limited``."""
    if span.tail is None or not main:
        return span._replace(left_sum=0.0 if not span.limited else span.left_sum, left_rms=0.0 if not span.limited else span.left_rms,
                             tail=None)
    sums, rms, more_sum, more_rms = _past_decision(span, pulse, rxffe, m, phase, main)
    left_sum = float(sums[0]) + more_sum
    return span._replace(left_sum=left_sum, left_rms=float(np.hypot(rms, more_rms)), tail=None,
                         limited=bool(span.limited or (span.rule == "link" and left_sum > tolerance)))


def clock_lock(pulse, m, n_levels, cdr, *, start=None, b1_v=0.0, noise_v=0.0, rj_ui=0.0, dd_ui=0.0, interp="cubic") -> float:
    """Where a clock recovery loop settles on a pulse: the zero of its detector's S-curve, in samples.

    For the Mueller-Muller detector the S-curve is sigma^2 (h(t + T) - b1_v - h(t - T)) on the pulse at the slicer's input, read
    between its samples as the sampler reads a waveform (``interp``: 4-point Lagrange interpolation or linear, the record 0 beyond its
    ends), so that its zero is the time-domain loop's lock on the same pulse; the lock is its falling zero (the
    clock early above it, late below) nearest ``start``, within half a UI of it.

    Parameters
    ----------
    pulse : array_like
        At the node the detector observes: the slicer's input for the Mueller-Muller detector (the pulse through the Rx FFE's taps,
        as the time-domain loop reads it after the Rx FFE), the sampler's for the bang-bang one.
    m : int
        Samples per UI.
    n_levels : int
    cdr : ClockRecovery
    start : float, optional
        A guess (Mueller-Muller: the sampler's phase), or the sampling sample the bang-bang curve's offsets count from. Default: the
        pulse's peak.
    b1_v : float, default 0
        What a DFE takes from the first post-cursor, for the Mueller-Muller detector.
    noise_v, rj_ui, dd_ui : float, default 0
        For the bang-bang detector: the noise at its edge sample and the jitter at its edges, which set its curve
        (:func:`~linkelf.core.analysis.bb_detector.bb_s_curve`). A loop's own jitter is not in them: a walk solves it with the
        gain (the module notes).
    interp : {"cubic", "linear"}, default "cubic"
        How the sampler reads a waveform between its samples (:class:`~linkelf.blocks.receiver.Sampler`'s ``interp``), which the
        pulse is read with; a walk passes its sampler's.

    Returns
    -------
    float

    Raises
    ------
    NotImplementedError
        A detector that is neither.
    ValueError
        A bang-bang curve with no falling zero crossing; a Mueller-Muller curve with none within half a UI of ``start``.

    Examples
    --------
    >>> from linkelf.blocks import DigitalCdr
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> p = np.r_[np.arange(17), np.arange(15, -1, -1)] / 16.0
    >>> clock_lock(p, 8, 2, DigitalCdr("cdr", tb, kp=0.01, detector="mm"))
    16.0
    >>> round(clock_lock(p, 8, 2, DigitalCdr("cdr", tb, kp=0.01, detector="bb")), 9)       # a symmetric pulse: at its peak too
    16.0
    """
    p = fvec(pulse)
    first = float(np.argmax(p)) if start is None else float(start)
    pd = cdr.phase_detector                                     # through the clock recovery's contract
    if pd.edge_samples:
        curve = BB.bb_s_curve(p, int(m), int(n_levels), cursor=first, noise_v=noise_v, rj_ui=rj_ui, dd_ui=dd_ui,
                              transitions=pd.transitions, interp=interp, edge_offset_v=float(pd.edge_offset_v))
        if not np.isfinite(curve.lock_ui):
            raise ValueError(f"{cdr.name}: the bang-bang detector's S-curve has no falling zero crossing on this pulse")
        return first + (curve.lock_ui - _edge_skew(cdr)) * int(m)
    if not pd.reads_slicer_input:
        raise NotImplementedError(f"{cdr.name}: a {pd.label} detector has no S-curve from a pulse")
    return _mm_lock(p, int(m), first, float(b1_v), cdr.name, interp)


#: the step of a Mueller-Muller detector's slope at its lock, UI: a central difference over twice it (the internal pattern walk's too)
_MM_STEP_UI = 0.005


def _read_between(p, t, interp="cubic") -> np.ndarray:
    """A sampled pulse ``p`` read at sample positions ``t`` (between samples too) as the sampler reads a waveform: 4-point (cubic)
    Lagrange interpolation, the record 0 beyond its ends, as :func:`~linkelf.engines.statistical.candidate.fractional_advance` reads it;
    with ``interp="linear"`` linear between the two samples about it, as a sampler that interpolates linearly reads it.

    Examples
    --------
    >>> _read_between(np.arange(8.0) ** 2, [2.0, 2.5, -9.0]).tolist()      # a cubic is read exactly between its samples
    [4.0, 6.25, 0.0]
    >>> _read_between(np.arange(8.0) ** 2, [2.0, 2.5, -9.0], "linear").tolist()
    [4.0, 6.5, 0.0]
    """
    p = fvec(p)
    t = np.atleast_1d(np.asarray(t, dtype=float))
    i = np.floor(t).astype(np.int64)
    q = np.r_[np.zeros(4), p, np.zeros(4)]
    ok = (i >= -3) & (i <= p.size + 1)
    j = np.where(ok, i, 0) + 4
    if interp == "linear":
        u = t - i
        return np.where(ok, (1 - u) * q[j] + u * q[j + 1], 0.0)
    w = CD._cubic_weights(t - i)
    return np.where(ok, w[0] * q[j - 1] + w[1] * q[j] + w[2] * q[j + 1] + w[3] * q[j + 2], 0.0)


def _advance(x, delta, interp="cubic") -> np.ndarray:
    """The record ``x`` read ``delta`` samples later, as the sampler reads a waveform (``interp``): by 4-point Lagrange interpolation,
    :func:`~linkelf.engines.statistical.candidate.fractional_advance` to the bit, or linearly."""
    if interp != "linear":
        return CD.fractional_advance(x, delta)
    x = fvec(x)
    return _read_between(x, np.arange(x.size) + float(delta), "linear") if delta else x


def _mm_s(p, m, t, b1_v, interp="cubic") -> np.ndarray:
    """A Mueller-Muller detector's S-curve over sigma^2 at sampling times ``t`` (samples): h(t + T) - b1_v - h(t - T), the pulse read
    between its samples as the sampler reads a waveform (:func:`_read_between`, its ``interp``)."""
    t = np.atleast_1d(np.asarray(t, dtype=float))
    return _read_between(p, t + m, interp) - b1_v - _read_between(p, t - m, interp)


def _mm_lock(p, m, start, b1_v, name, interp="cubic") -> float:
    """The falling zero of :func:`_mm_s` nearest ``start`` within half a UI of it, in samples: where the Mueller-Muller loop locks."""
    ts = np.linspace(start - m / 2, start + m / 2, 4 * m + 1)
    v = _mm_s(p, m, ts, b1_v, interp)
    falling = np.flatnonzero((v[:-1] > 0) & (v[1:] <= 0))
    if falling.size == 0:
        raise ValueError(f"{name}: the Mueller-Muller detector's S-curve on this pulse has no falling zero crossing within half a UI of "
                         f"sample {start:.6g}")
    i = int(falling[np.argmin(np.abs(ts[falling] - start))])
    if v[i + 1] == 0:
        return float(ts[i + 1])
    return float(optimize.brentq(lambda t: float(_mm_s(p, m, t, b1_v, interp)[0]), ts[i], ts[i + 1], xtol=1e-10))


def _mm_gain(p, m, n_levels, lock, b1_v, interp="cubic") -> float:
    """A Mueller-Muller detector's gain at its lock ``lock`` (samples) on the pulse ``p`` at the slicer's input: minus the slope of its
    S-curve there, V per UI (a central difference over twice :data:`_MM_STEP_UI`), what a clock recovery's ``pd_gain`` stands for and
    the time-domain loop's detector has, the pulse read with the sampler's ``interp``."""
    d = _MM_STEP_UI * int(m)
    s = _mm_s(p, int(m), np.array([float(lock) - d, float(lock) + d]), b1_v, interp)
    return float(P.pam_power(int(n_levels)) * (s[0] - s[1]) / (2 * _MM_STEP_UI))


def _delay_given(cdr) -> None:
    """Refuse a loop whose ``decision_delay_ui`` is None where nothing reads the wiring: an engine takes it from the link,
    and a function given the loop alone has no link."""
    if cdr is not None and getattr(cdr, "decision_delay_ui", 0) is None:
        raise ValueError(f"{getattr(cdr, 'name', 'the loop')}: its decision_delay_ui is None, which an engine takes from the link's "
                         "wiring (the Rx FFEs' cursors and a sequence detector's depth), and this function is given no "
                         "link: give the loop with its delay (decision_delay_ui=, whole UI), or a LoopDesign")


def tracked_rj_ui(rj_ui, f_baud_hz, cdr, *, n=2048) -> float:
    """RMS white jitter that a clock recovery loop leaves at the sampling instants: the error transfer 1 - H over 0 to f_baud_hz / 2.

    ``cdr`` is the loop as it runs: a :class:`~linkelf.core.analysis.clock_path.LoopDesign`, or anything with its attributes (a
    :class:`~linkelf.blocks.clock.base.ClockRecovery` at the gains it runs at), with its decisions' delay given; a walk passes the loop
    at its detector's gain with the delay the wiring gives (the module notes).

    Raises
    ------
    ValueError
        A ``decision_delay_ui`` of None (from the wiring, which this function does not see).

    Examples
    --------
    >>> from types import SimpleNamespace
    >>> c = SimpleNamespace(kp=0.05, ki=0.0, update_ui=8, latency_ui=1, decision_delay_ui=0)
    >>> abs(tracked_rj_ui(1.0, 1e10, c) - 1.0) < 0.01          # a narrow loop tracks little of a white jitter
    True
    """
    _delay_given(cdr)
    d = CP._design(cdr)                       # a loop design, or a clock recovery through its contract
    f = (np.arange(n) + 0.5) * f_baud_hz / (2 * n)
    h = CDR.jitter_transfer(f, f_baud_hz, d.kp, d.ki, d.update_ui, d.latency_ui, d.decision_delay_ui)
    return float(rj_ui) * float(np.sqrt(np.mean(np.abs(1 - h) ** 2)))


class ClockJitter(NamedTuple):
    """What a path's clock spectra and tones add to its jitter at the sampling instants (:func:`clock_jitter`).

    Attributes
    ----------
    variance_ui2 : float
        Of the spectra, through the loop's error transfer: it adds to the random jitter in variance.
    tones_ui : float
        The tones' peaks through the loop, summed: it adds to the dual-Dirac amplitude.
    notes : tuple of str
        For the run's provenance: a profile whose points leave more than 10 % of its variance to the rule beyond them, a timing
        source with no spectrum.
    """

    variance_ui2: float
    tones_ui: float
    notes: tuple


def _beyond_rule(beyond) -> str:
    return {"flat": "held flat (a noise floor)", "flicker_fm": "extended as flicker FM noise (1/f^3 below, flat above)"}.get(beyond, "extended")


def clock_jitter(path, f_baud_hz, cdr=None) -> ClockJitter:
    """What the timing spectra and tones on a path's clocks add to the jitter at its sampling instants.

    Each timing spectrum a clock lists in ``jitter_sources`` (UI^2/Hz, one-sided, read as every table is,
    :func:`~linkelf.core.noise.phase_noise.spectrum_variance`) is integrated from 0 to f_baud_hz / 2 through the clock recovery's error
    transfer, sigma^2 = int S(f) |1 - H(f)|^2 df with H from :func:`~linkelf.core.signal.dsp.cdr.jitter_transfer` (|1 - H| = 1 with no
    loop on the link); the sum adds to the random jitter in variance. Each tone of amplitude A at f in a clock's
    :class:`~linkelf.core.noise.jitter.PeriodicJitter` levels leaves |1 - H(f)| A and adds that to the dual-Dirac amplitude: a slow
    tone moves every pulse of a symbol's span alike, so its voltage error is bounded by the same distribution as a dual-Dirac term at
    its peak; it is taken at that peak, the extremes of its arcsine law (a tone's variance is A^2 / 2), the annexes' form for a
    dual-Dirac. That is pessimistic against the tone's phase but not a bound: the walk reads it to first order through the slope, and
    where the decided symbol falls off its pulse's peak the exact moves err more (the error ratio,
    :func:`~linkelf.system.link_analysis.walk_ber`, reads the largest tone over its phase with the exact moves, both effects at once). The tones are the relative timing's (:func:`~linkelf.blocks.paths.clock_tones`): a tone on
    both clocks with every phase given is one tone, the sampler's less the transmitter's; without a phase they are
    taken at the sum of their peaks, the bound on the sum's amplitude, and a note says so.

    Parameters
    ----------
    path : Path
    f_baud_hz : float
        The symbol rate.
    cdr : ClockRecovery or LoopDesign, optional
        The link's clock recovery, as it runs (its gains, its decisions' delay given); None for none.

    Returns
    -------
    ClockJitter

    Raises
    ------
    ValueError
        A loop whose ``decision_delay_ui`` is None (from the wiring, which this function does not see).

    Examples
    --------
    >>> from types import SimpleNamespace
    >>> from linkelf.blocks import Link, PamTransmitter, Sampler
    >>> from linkelf.core.types import NoiseSource, TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> white = NoiseSource.timing("pll", f_hz=[0.0, 5e9], psd_ui2_per_hz=[2 * 0.01 ** 2 / 1e10] * 2)
    >>> smp = Sampler("smp", tb, phase_samples=4, jitter_sources=(white,), jitter_extra=(PeriodicJitter(((0.02, 1e3),)),))
    >>> path = path_stages(Link.chain(PamTransmitter("tx", tb, n_levels=2), smp))[0]
    >>> j = clock_jitter(path, 1e10)
    >>> round(j.variance_ui2 / 0.01 ** 2, 12), j.tones_ui
    (1.0, 0.02)
    >>> c = SimpleNamespace(kp=0.05, ki=0.0, update_ui=8, latency_ui=1, decision_delay_ui=0)
    >>> j = clock_jitter(path, 1e10, c)                       # a 10 MHz loop tracks the 1 kHz tone, not the white jitter
    >>> round(j.variance_ui2 / 0.01 ** 2, 2), j.tones_ui < 1e-5
    (1.0, True)
    """
    _delay_given(cdr)
    nyq = float(f_baud_hz) / 2
    d = None if cdr is None else CP._design(cdr)    # through a clock recovery's contract

    def transfer(f):
        return CDR.jitter_transfer(f, f_baud_hz, d.kp, d.ki, d.update_ui, d.latency_ui, d.decision_delay_ui)

    weight = None if cdr is None else (lambda f: np.abs(1 - transfer(f)) ** 2)
    variance, notes = 0.0, []
    for src in clock_spectra(path):
        if src.spectrum is None:
            notes.append(f"{src.source_id}: a timing source with no spectrum is not on a pulse (a time-domain run draws it)")
            continue
        f, s = src.spectrum.f_hz, src.spectrum.psd
        v = spectrum_variance(f, s, 0.0, nyq, weight)
        variance += v
        covers = tuple(getattr(src, "covers_hz", ()) or ())
        if covers and v > 0:
            out = spectrum_variance(f, s, 0.0, min(covers[0], nyq), weight)
            if covers[1] < nyq:
                out += spectrum_variance(f, s, covers[1], nyq, weight)
            if out / v > SHARE_REPORTED:
                notes.append(f"{src.source_id}: {out / v:.0%} of its jitter variance at the sampling instants comes from beyond its "
                             f"profile's points ({covers[0]:.4g} Hz to {covers[1]:.4g} Hz), where the profile is "
                             f"{_beyond_rule(getattr(src, 'beyond', ''))}")
    tones = clock_tones(path)
    peak = 0.0
    if tones:
        a = np.abs(np.array([t[0] for t in tones]))
        g = 1.0 if cdr is None else np.abs(1 - transfer(np.array([t[1] for t in tones])))
        peak = float(np.sum(a * g))
    _, unphased = _phased_frequencies(_clock_tone_list(path))
    notes += [f"tones at {f:.6g} Hz on both the transmitter and the sampler, a phase not given: taken at the sum of their peaks, the "
              "bound (the eye sees their difference; give every phase and they are combined as a time-domain run draws them"
              ")" for f in sorted(unphased)]
    return ClockJitter(float(variance), peak, tuple(notes))


def _given_clock(clock) -> tuple:
    """A measured lock point and gain as ``(lock_ui, gain)``: from an S-curve (the time-domain measurement's
    :class:`~linkelf.engines.timedomain.s_curve.SCurve` or a computed :class:`~linkelf.core.analysis.bb_detector.BbSCurve`), a mapping
    with ``lock_ui`` and ``gain``, or the pair itself.

    Raises
    ------
    ValueError
        A gain that is not positive and finite, or a lock point that is not finite (a curve with no falling crossing).

    Examples
    --------
    >>> _given_clock({"lock_ui": 0.07, "gain": 1.3}), _given_clock((0.07, 1.3))
    ((0.07, 1.3), (0.07, 1.3))
    """
    if hasattr(clock, "lock_ui") and hasattr(clock, "gain"):
        lock, gain = clock.lock_ui, clock.gain
    elif isinstance(clock, dict):
        lock, gain = clock["lock_ui"], clock["gain"]
    else:
        lock, gain = clock
    lock, gain = float(lock), float(gain)
    if not (np.isfinite(gain) and gain > 0 and np.isfinite(lock)):
        raise ValueError(f"a given clock has a finite lock point and a positive gain, not lock {lock!r}, gain {gain!r}")
    return lock, gain


class ClockRotation(NamedTuple):
    """The drift a clock recovery's phase follows on a path (:func:`clock_rotation`).

    Attributes
    ----------
    ppm : float
        The mean drift, ppm, positive when the loop's phase grows: the data's clock against the sampling clock.
    swept : tuple
        ``(lo_ppm, hi_ppm)``, the range a spread spectrum sweeps the drift over; () with none.
    """

    ppm: float
    swept: tuple


def clock_rotation(path) -> ClockRotation:
    """The drift the clock recovery's phase follows: the sampling clock's frequency offset and spread spectrum, against the data's.

    A :class:`~linkelf.core.noise.jitter.FrequencyOffset` of ppm on a clock makes its phase grow by ppm 1e-6 UI per UI (a slow clock).
    The offset belongs to the receiver's sampler (the relative drift of the two clocks; a transmitter refuses one), so the loop's
    phase falls by its ppm: the drift is the data's clock less the sampling clock, a transmitter's level counting with the other sign.
    A :class:`~linkelf.core.noise.jitter.SpreadSpectrum` on the sampler is signed as the frequency (a down-spread is negative): its
    mean frequency (half its deviation for a down-spread, 0 for a centre-spread) adds to the drift, and its sweep sets ``swept``.
    Only a clock recovery follows the drift; on a link with none, a walk samples at the sampler's own phase, the drift changes
    nothing, and its warnings say so.

    Examples
    --------
    >>> from linkelf.blocks import Link, PamTransmitter, Sampler
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> smp = Sampler("smp", tb, phase_samples=4, jitter_extra=(FrequencyOffset(130.0), SpreadSpectrum(-5000.0, 30e3)))
    >>> clock_rotation(path_stages(Link.chain(PamTransmitter("tx", tb, n_levels=2), smp))[0])
    ClockRotation(ppm=-2630.0, swept=(-5130.0, -130.0))
    """
    mean = lo = hi = 0.0
    swept = False
    for step in path.steps:
        if not (hasattr(step.block, "jitter_rj_ui") and isinstance(step.stage, (Source, Decision))
                and step.stage.name in ("tx jitter", "sample")):
            continue
        sign = 1.0 if step.stage.name == "tx jitter" else -1.0                # the data's clock, or the sampling clock
        for lv in getattr(step.block, "jitter_extra", ()):
            if isinstance(lv, FrequencyOffset):
                mean, lo, hi = mean + sign * lv.ppm, lo + sign * lv.ppm, hi + sign * lv.ppm
            elif isinstance(lv, SpreadSpectrum):
                ends = (lv.deviation_ppm, 0.0) if lv.spread == "down" else (-lv.deviation_ppm, lv.deviation_ppm)
                drift = [-sign * y for y in ends]                              # signed as the frequency: a slow clock is negative
                mean += -sign * (lv.deviation_ppm / 2 if lv.spread == "down" else 0.0)
                lo, hi, swept = lo + min(drift), hi + max(drift), True
    return ClockRotation(float(mean) + 0.0, (float(lo) + 0.0, float(hi) + 0.0) if swept else ())


#: a bang-bang loop's detector is dithered by the interpolator's largest tones only: the two largest, each at least this share of the
#: largest (its curve takes two tones by quadrature and every further one at a cost that doubles); the others are tracked at the
#: operating point's gain
PI_DITHER_SHARE = 0.1


def _rate(interp, rot, f_b) -> float:
    """f_rot of an interpolator under a path's drift."""
    return rotation_hz(rot.ppm, f_b, interp.ui_per_turn)


def _dominant(interp, ppm, f_b) -> tuple:
    """The interpolator's tones that dither a bang-bang detector and are tracked at their own gains: its two largest, each at least
    :data:`PI_DITHER_SHARE` of the largest."""
    tones = sorted(interp.rotation_tones(ppm, f_b).tones, key=lambda t: -t[0])
    return tuple(t for t in tones[:2] if t[0] >= PI_DITHER_SHARE * tones[0][0]) if tones else ()


def _interpolator(cdr):
    """The phase interpolator a walk counts for a clock recovery: its ``interpolator``; for a Mueller-Muller loop with none, an ideal
    one of its ``pi_steps_per_ui``, which rounds as the time-domain loop does; None with neither, or 0 steps
    (continuous). A bang-bang loop's ``pi_steps_per_ui`` is in its hunting with no drift (:func:`_bb_clock`) and in its orbit under a
    drift (:func:`_bb_loop_jitter`), so none is made for it."""
    d = cdr.loop_design()                      # its resolution through its contract, pi_bits' included
    pi, steps = d.interpolator, d.pi_steps_per_ui
    if pi is None and steps and not cdr.phase_detector.sign:
        return PhaseInterpolator(steps_per_ui=steps)
    return pi


def _rounding_notes(cdr, pi, j, rot) -> tuple:
    """What a walk says of a Mueller-Muller loop's ``pi_steps_per_ui`` alone: an ideal interpolator's rounding, no table."""
    name, s = cdr.name, pi.step_ui
    lead = (f"{name}: pi_steps_per_ui = {pi.steps_per_ui:g} rounds the loop's phase to steps of {s:.4g} UI, as an ideal phase "
            "interpolator (no table, so no tones)")
    if j.regime == "rotating":
        out = [f"{lead}: the drift carries the code through the codes, and the rounding adds {j.quantization_ui:.4g} UI RMS (the step "
               "over sqrt(12)) to the random jitter"]
    elif j.regime == "slow":
        out = [f"{lead}: the drift moves the lock more slowly than the loop's correction at half a step per update, so the code dithers "
               f"about it: {j.quantization_ui:.4g} UI RMS (the step over sqrt(6)) to the random jitter"]
    else:
        c, x, st = j.lock
        out = [f"{lead}: with no drift the loop holds the two codes about the lock (here codes {c} and {c + 1}, {x:.3f} of the way), "
               f"and the dither between them, x (1 - x) times the step squared ({np.sqrt(x * (1 - x)) * st:.4g} UI RMS here, up to "
               f"{st / 2:.4g} UI half-way), adds its mean over where the lock falls, which the link does not fix: "
               f"{j.quantization_ui:.4g} UI RMS (the step over sqrt(6)) to the random jitter"]
    if rot.swept:
        lo, hi = rot.swept
        out.append(f"{name}: the spread spectrum sweeps the drift over {lo:+g} to {hi:+g} ppm; the walk takes the rounding at the mean "
                   f"drift ({rot.ppm:+g} ppm) and does not model the sweep")
    return tuple(out)


def _pi_notes(cdr, pi, j, rot, f_b) -> tuple:
    """What a walk says of a clock recovery's phase interpolator: its ``interpolator``, or the ideal one of its ``pi_steps_per_ui``
    (:func:`_interpolator`)."""
    if cdr.loop_design().interpolator is None:
        return _rounding_notes(cdr, pi, j, rot)
    name = cdr.name
    out = []
    if j.rotation_hz:
        top = int(np.argmax(j.residual_ui))
        out.append(f"{name}: the phase interpolator turns at {j.rotation_hz:.4g} Hz ({rot.ppm:+g} ppm over {pi.ui_per_turn:g} UI per turn): "
                   f"its table's {j.orders.size} harmonics are tones at k f_rot through the loop's error transfer, the largest left harmonic "
                   f"{int(j.orders[top])} at {j.f_hz[top]:.4g} Hz ({j.amplitudes_ui[top]:.4g} UI, {j.residual_ui[top]:.4g} UI left to first "
                   f"order); with the table inside the loop their sum peaks at {j.peak_ui:.4g} UI over a turn ({j.linear_peak_ui:.4g} UI to first "
                   "order), a dual-Dirac term")
        if not j.converged:
            out.append(f"{name}: the loop's periodic state with the interpolator's table did not settle in {j.iterations} iterations: the "
                       "walk uses the last")
    if j.regime == "rotating":
        out.append(f"{name}: the drift carries the interpolator's code through its codes: its rounding adds {j.quantization_ui:.4g} UI RMS "
                   f"(its step of {pi.step_ui:.4g} UI over sqrt(12)) to the random jitter")
    elif j.regime == "slow":
        out.append(f"{name}: the drift moves the lock more slowly than the loop's correction at half a step per update: the code dithers "
                   f"about it, {j.quantization_ui:.4g} UI RMS (the steps' mean square over 6) to the random jitter")
    elif j.regime == "static":
        c, x, st = j.lock
        out.append(f"{name}: with no drift the interpolator holds the two codes about the lock (here codes {c} and {c + 1}, {x:.3f} of the "
                   f"way, a step of {st:.4g} UI): their static error is taken up by the loop, and the dither between them, x (1 - x) times "
                   f"the step squared ({np.sqrt(x * (1 - x)) * st:.4g} UI RMS here, up to {st / 2:.4g} UI half-way), adds its mean over "
                   f"where the lock falls, which the link does not fix: {j.quantization_ui:.4g} UI RMS (the steps' mean square over 6) to "
                   "the random jitter")
    elif rot.ppm or rot.swept:
        out.append(f"{name}: a bang-bang loop's interpolator rounding under the drift is in the loop's orbit, with its hunting"
                   "; no other term")
    else:
        out.append(f"{name}: a bang-bang loop's interpolator rounding is in its hunting, or, with none, the steps' mean square over 12 "
                   "(below)")
    if rot.swept:
        lo, hi = rot.swept
        band = ""
        if pi.ui_per_turn is not None:
            f_lo = 0.0 if lo <= 0 <= hi else rotation_hz(min(abs(lo), abs(hi)), f_b, pi.ui_per_turn)
            f_hi = rotation_hz(max(abs(lo), abs(hi)), f_b, pi.ui_per_turn)
            band = f", so f_rot over {f_lo:.4g} to {f_hi:.4g} Hz and tone k over k times that"
        if cdr is not None and cdr.phase_detector.sign:
            out.append(f"{name}: the spread spectrum sweeps the drift over {lo:+g} to {hi:+g} ppm{band}; a bang-bang loop's orbit runs on "
                       "the sweep's profile: where it holds the drift it gives the rounding and, read over whole turns, "
                       f"the tones in place of the harmonic balance, which is taken at the mean drift ({rot.ppm:+g} ppm)")
        else:
            out.append(f"{name}: the spread spectrum sweeps the drift over {lo:+g} to {hi:+g} ppm{band}; the walk takes the interpolator's "
                       f"tones and rounding at the mean drift ({rot.ppm:+g} ppm) and does not model the sweep")
    return tuple(out)


def _tx_noise_rms_v(tx) -> float:
    """The noise per symbol a walk takes at a transmitter's output: its Tx noise and, with a DAC that converts, the DAC's
    quantization noise, LSB^2 / 12, added in variance. Both join the per-UI output after the Tx FFE and before the
    hold, so both reach the decision through the pulse with no Tx FFE, the DAC's as its linear view declares it, uniform and white
    per symbol (:class:`~linkelf.blocks.transmitter.TxDac`)."""
    if tx is None:
        return 0.0
    rms = float(tx.tx_noise_rms_v)
    if not getattr(tx, "dac_on", False):
        return rms
    return float(np.sqrt(rms ** 2 + float(tx.dac.quantization_v2)))


def _edge_noise_v(path, tx, tx_pulse, cursor, m, f_b, num_ui) -> float:
    """The RMS voltage noise at the edge sample: the sources before the sampler, carried to it (per-UI sources after it do not reach
    the edges), and the transmitter's noise (with a DAC's quantization noise, :func:`_tx_noise_rms_v`) through its pulse half a UI
    before the data sample."""
    n_f = 4 * m * int(num_ui) // 2 + 1
    f = np.arange(n_f) * f_b / int(num_ui) / 2
    psd, _ = carried_psd(path, f)
    var = float(np.trapezoid(psd, f))
    rms = _tx_noise_rms_v(tx)
    if rms:
        per_unit = tx_pulse[(cursor - m // 2) % m::m] / tx.amplitude_v
        var += (rms * float(np.linalg.norm(per_unit))) ** 2
    var += tap_jitter_rms_v(tx, tx_pulse, (cursor - m // 2) % m, m) ** 2     # a driver's FFE's own tap jitter
    return float(np.sqrt(var))


def _slicer_noise_v(path, tx, tx_pulse, cursor, m, f_b, num_ui) -> float:
    """The RMS voltage noise at the slicer with no jitter, as the walk's budget takes a link's at the slicer (:func:`_at_slicer`'s
    ``sigma_N`` and ``sigma_TX``): the sources before the sampler carried to it, a per-UI source at the slicer, and the transmitter's
    noise (with a DAC's quantization noise, :func:`_tx_noise_rms_v`) through its pulse at the data sample."""
    n_f = 4 * m * int(num_ui) // 2 + 1
    f = np.arange(n_f) * f_b / int(num_ui) / 2
    psd, at_slicer = carried_psd(path, f)
    var = float(np.trapezoid(psd, f)) + float(at_slicer)
    rms = _tx_noise_rms_v(tx)
    if rms:
        per_unit = tx_pulse[cursor % m::m] / tx.amplitude_v
        var += (rms * float(np.linalg.norm(per_unit))) ** 2
    var += tap_jitter_rms_v(tx, tx_pulse, cursor % m, m) ** 2                # a driver's FFE's own tap jitter
    return float(np.sqrt(var))


def _levels_fall(dfe) -> bool:
    """Whether a decision device's levels fall as the symbol rises (its top symbol's below its lowest's); False with none, whose
    implied slicer's levels rise."""
    levels = np.asarray(getattr(dfe, "levels_v", ()), dtype=float).ravel()
    return bool(levels.size > 1 and levels[-1] < levels[0])


def _rising(dfe):
    """A decision device as a clock recovery's detector reads it, on the axis where its levels rise: itself when they
    rise, else with its levels negated (a DFE with falling levels holds no thresholds, which must lie between rising ones)."""
    if not _levels_fall(dfe):
        return dfe
    return dataclasses.replace(dfe, levels_v=-np.asarray(dfe.levels_v, dtype=float))


def _polarity_reading(pulse, rxffe, m, q, cursor):
    """The polarity at the decision device's input: the pulse through the Rx FFE read at ``cursor``, the sample the walk
    takes, or, with ``cursor`` None (a clock recovery's lock is not known before the loop runs on the corrected pulse) or outside the
    pulse, at its largest sample, the main lobe the loop locks within half a UI of. The cursor is read only where it is the largest
    sample in magnitude of the UI-spaced ones at its phase: there the decisions follow the symbol the walk pairs them
    with, and a trained receiver's correlation finds the same lag; elsewhere (an instant away from the main lobe, on a tail's ringing,
    or an eye shut by a larger post-cursor) nothing is read. Returns ``(value, sample, "cursor" or "largest")``, or None where nothing
    is read or the value is 0."""
    seen = pulse if rxffe is None else CD.ffe_on_pulse(rxffe.taps, rxffe.cursor, m, pulse, circular=q.circular_ffe)
    seen = np.asarray(seen, dtype=float)
    if cursor is not None and 0 <= int(cursor) < seen.size:
        at, what = int(cursor), "cursor"
        if abs(seen[at]) < np.max(np.abs(seen[at % int(m)::int(m)])):       # not the main lobe at its phase: not read
            return None
    else:
        at, what = int(np.argmax(np.abs(seen))), "largest"
    v = float(seen[at])
    return None if v == 0 else (v, at, what)


def _polarity_said(dfe, sampler, polarity, falls) -> str:
    """The walk's warning of a polarity it corrected."""
    v, at, what = polarity
    block = dfe.name if dfe is not None else f"the decision after {sampler.name}"
    how = (f"the cursor, {v:+.4g} V, the pulse at its input at the sampling instant, sample {at}" if what == "cursor" else
           f"the largest sample of the pulse at its input, {v:+.4g} V at sample {at}, read before the clock recovery locks")
    return _polarity_note(block, how, levels_fall=falls, negated_from=f"the output of {sampler.name}")


def _bb_slicer(slicer_pulse, cursor, dfe, tx, noise_v, aggressors=()):
    """The slicer a bang-bang detector's decisions come from, for its curve on the loop's own decisions: the pulse at
    the slicer's input (through the Rx FFE), its data sample, the slicer's thresholds (its own, or the midpoints of its levels), what
    a DFE takes from the post-cursors, the noise there with no jitter and the crosstalk there
    (:class:`~linkelf.core.analysis.bb_detector.BbSlicer`). None, the decisions taken as right, for a sequence detector (its decisions
    err far less than a slicer's; its error events are not on a pulse's curve), a transmitter with a level table, no slicer, or a
    pulse whose cursor is not positive at the slicer."""
    if dfe is None or _detects_sequences(dfe) or not getattr(tx, "equal_levels", True):
        return None
    levels = np.sort(np.asarray(dfe.levels_v, dtype=float))
    given = getattr(dfe, "thresholds_v", None)
    thresholds = np.sort(np.asarray(given, dtype=float)) if given is not None else (levels[:-1] + levels[1:]) / 2
    if not float(np.asarray(slicer_pulse, dtype=float)[int(cursor)]) > 0 or thresholds.size + 1 != levels.size:
        return None
    feedback = np.asarray(getattr(dfe, "taps", ()), dtype=float) * float(np.asarray(dfe.levels_v, dtype=float)[-1])
    return BB.BbSlicer(np.asarray(slicer_pulse, dtype=float), float(cursor), thresholds, feedback, float(noise_v), tuple(aggressors),
                       getattr(dfe, "feedback", "decisions") == "decisions")


#: how many bang-bang detector curves a process keeps (:func:`_edge_curve`)
_CURVES_KEPT = 8
_curves: dict = {}


def _digest(x, h) -> None:
    """Feed a value of the curve's inputs to a hash: arrays by their bytes, shape and type, sequences item by item, the rest by repr."""
    if isinstance(x, np.ndarray):
        h.update(b"a" + str(x.dtype).encode() + str(x.shape).encode())
        h.update(np.ascontiguousarray(x).tobytes())
    elif isinstance(x, (list, tuple)):
        h.update(f"s{type(x).__name__}{len(x)}".encode())
        for v in x:
            _digest(v, h)
    elif isinstance(x, dict):
        h.update(f"d{len(x)}".encode())
        for k in sorted(x):
            h.update(str(k).encode())
            _digest(x[k], h)
    else:
        h.update(repr(x).encode())


def _edge_curve(pulse, m, n_levels, **kw):
    """:func:`~linkelf.core.analysis.bb_detector.bb_edge_curve`, kept for the walks of one process that ask for the same curve (the same
    pulse, levels and every keyword passed: the cursor, the noise, the transitions, the crosstalk, the slicer and the transmitter's
    offsets, to the bit): a walk's clock tone, which changes the loop and not the detector's jitter-free curve, then costs no new curve
    (the jitter tolerance's walks). At most :data:`_CURVES_KEPT` are kept, the oldest dropped first. The same
    object is returned, its arrays read-only, so every value is the one a curve computed afresh gives and no caller can change the one
    kept."""
    import hashlib

    h = hashlib.sha256()
    _digest((np.asarray(pulse, dtype=float), int(m), int(n_levels), kw), h)
    key = h.hexdigest()
    if key not in _curves:
        if len(_curves) >= _CURVES_KEPT:
            _curves.pop(next(iter(_curves)))
        curve = BB.bb_edge_curve(pulse, m, n_levels, **kw)
        for a in curve:
            if isinstance(a, np.ndarray):
                a.setflags(write=False)
        _curves[key] = curve
    return _curves[key]


def _bb_clock(path, pulse, cursor, m, n_levels, cdr, f_baud_hz, *, noise_v=0.0, aggressors=(), clock=None, interpolator_tones=(),
              curve=None, slicer=None, edge_dd_ui=0.0, tx_moved=None):
    """A bang-bang clock recovery on a walked path: its operating point, and the loop at its gains.

    The detector's jitter-free curve comes from the pulse at the sampler with the noise at its edge sample and the crosstalk there
    (:func:`~linkelf.core.analysis.bb_detector.bb_edge_curve`), or is given (``curve``: the internal pattern walk's, from each window's edge
    sample); the jitter on the path's clocks (:func:`~linkelf.blocks.paths.jitter_levels`, the spectra and tones
    :func:`clock_jitter` reads) is the input; the gain, the residual and the hunting are solved together
    (:func:`~linkelf.core.analysis.clock_path.bb_operating_point`). With ``clock`` given (:func:`_given_clock`) its gain and lock point
    are used as they are.

    Parameters
    ----------
    path : Path
    pulse : array_like
        At the sampler.
    cursor : int
        The sampler's sampling sample, offset 0 of the curve.
    m, n_levels : int
    cdr : ClockRecovery
    f_baud_hz : float
    noise_v : float, default 0
        RMS at the edge sample.
    aggressors : sequence of (pulse, n_levels, cursor), default ()
        Crosstalk at the edge, as :func:`~linkelf.core.analysis.bb_detector.bb_edge_curve` takes it.
    clock : optional
        A measured lock point and gain.
    interpolator_tones : sequence of (amplitude_ui, f_hz[, phase_rad]), default ()
        The phase interpolator's tones under the drift
        (:meth:`~linkelf.core.signal.ams.phase_interpolator.PhaseInterpolator.rotation_tones`), after the clocks' own: each is
        tracked at its own describing gain, in the operating point's ``tones_ui`` and ``tone_gains`` after the clocks' tones.
    curve : BbEdgeCurve, optional
        The detector's jitter-free curve, in place of the one from ``pulse`` (which is then not read).
    slicer : BbSlicer, optional
        The slicer the decisions come from (:func:`_bb_slicer`): the curve from ``pulse`` then takes the decisions' error ratio at
        each offset. None: the decisions taken as right.
    edge_dd_ui : float, default 0
        A dual-Dirac at the edges beside the clocks' (what stands for a sampler's duty-cycle distortion and bounded
        jitter, which the moved pulses take at the decision), untracked as the clocks' dual-Dirac is.
    tx_moved : tuple, optional
        ``(offsets_ui, alternating_ui, rj_ui, dd_ui)``: the transmitter's own offset per symbol (a distribution), its duty-cycle
        distortion's half peak to peak, and its random and dual-Dirac jitter: the curve from ``pulse``
        moves each symbol's pulse by them at the edge sample (:func:`~linkelf.core.analysis.bb_detector.bb_edge_curve`), and the
        jitter the curve is smoothed by leaves them out (the sampler's own kept). None: the transmitter's jitter smooths the curve as
        the sampler's does.

    Returns
    -------
    tuple
        ``(operating point, loop, curve)``: the :class:`~linkelf.core.analysis.clock_path.BbOperatingPoint`, the loop at its gains
        (a :class:`~linkelf.core.analysis.clock_path.LoopDesign`), which :func:`tracked_rj_ui` and :func:`clock_jitter` take, and the
        detector's jitter-free curve (None with ``clock`` given), which the loop's orbit under a drift reads (:func:`_bb_loop_jitter`).

    Examples
    --------
    A clean NRZ pulse (a triangle one UI each side, no interference at the edges) with 0.02 UI of RJ on the sampler: the gain is
    :func:`~linkelf.core.signal.dsp.cdr.bb_pd_gain`'s for the jitter at the edges, and a narrow loop leaves almost all of the RJ.

    >>> from linkelf.blocks import DigitalCdr, Link, PamTransmitter, Sampler
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> path = path_stages(Link.chain(PamTransmitter("tx", tb, n_levels=2), Sampler("smp", tb, phase_samples=7, jitter_rj_ui=0.02)))[0]
    >>> tri = np.r_[np.arange(1, 9), np.arange(7, 0, -1)] / 8
    >>> cdr = DigitalCdr("cdr", tb, kp=0.004, detector="bb", update_ui=16, decision_delay_ui=0)
    >>> point, loop, _ = _bb_clock(path, tri, 7, 8, 2, cdr, 1e10)
    >>> round(point.gain / CDR.bb_pd_gain(point.edge_ui, 2), 3), round(point.random_ui, 4), point.converged
    (1.0, 0.0201, True)
    """
    _refuse_vote_with_edge_offset(cdr)                 # here too: the internal pattern walk calls this with no _through (round 4, item 4)
    rj_ui, dd_ui = jitter_levels(path)
    moved = {}
    if tx_moved is not None and curve is None:  # the transmitter's jitter on the curve by its moved pulses, not smoothed
        offsets, alternating, tx_rj, tx_dd = tx_moved
        rj_ui, dd_ui = float(np.sqrt(max(rj_ui ** 2 - float(tx_rj) ** 2, 0.0))), max(dd_ui - float(tx_dd), 0.0)
        moved = {"tx_offsets_ui": offsets, "tx_alternating_ui": float(alternating)}
    dd_ui += float(edge_dd_ui)
    spectra = [src for src in clock_spectra(path) if src.spectrum is not None]
    lock, gain = (None, None) if clock is None else _given_clock(clock)
    if clock is not None:
        curve = None
    elif curve is None:
        if cdr.phase_detector.edge_offset_v:            # the edge comparator's offset
            moved["edge_offset_v"] = float(cdr.phase_detector.edge_offset_v)
        curve = _edge_curve(pulse, int(m), int(n_levels), cursor=float(cursor), noise_v=noise_v,
                            transitions=cdr.phase_detector.transitions, aggressors=aggressors, slicer=slicer, **moved)
    tones = clock_tones(path) + tuple((float(t[0]), float(t[1])) for t in interpolator_tones)
    try:
        point = CP.bb_operating_point(curve, cdr.loop_design(), cdr.design_gain(), f_baud_hz, rj_ui=rj_ui, spectra=spectra, tones=tones,
                                      dd_ui=dd_ui, gain=gain, lock_ui=lock, n_levels=int(n_levels),
                                      transitions=cdr.phase_detector.transitions)
    except ValueError as e:
        if slicer is None or clock is not None:
            raise _no_lock(cdr, rj_ui, dd_ui, tones, e) from e
        # on its own decisions the curve repeats every UI, and jitter of a UI or more averages it to no lock (the loop slips, which
        # only a time-domain run shows): the curve on the symbols sent, which the walk's notes say
        curve = _edge_curve(pulse, int(m), int(n_levels), cursor=float(cursor), noise_v=noise_v,
                            transitions=cdr.phase_detector.transitions, aggressors=aggressors, **moved)
        try:
            point = CP.bb_operating_point(curve, cdr.loop_design(), cdr.design_gain(), f_baud_hz, rj_ui=rj_ui, spectra=spectra,
                                          tones=tones, dd_ui=dd_ui, gain=gain, lock_ui=lock, n_levels=int(n_levels),
                                          transitions=cdr.phase_detector.transitions)
        except ValueError as again:
            raise _no_lock(cdr, rj_ui, dd_ui, tones, again) from again
    loop = cdr.loop_design()._replace(kp=point.kp, ki=point.ki)          # at the operating point's gains
    return point, loop, curve


class _CrosstalkJitter(NamedTuple):
    """What a crosstalk path's transmitter's jitter adds at the slicer (:func:`_crosstalk_jitter`): ``sigma_v`` its random part, V RMS;
    ``pdf`` its bounded part's PDF (None where it has none); ``notes`` what the walk says of it in its result; ``left_out`` what it
    leaves out (raised as :class:`~linkelf.core.noise.jitter.JitterNotTakenWarning` too)."""

    sigma_v: float
    pdf: object
    notes: tuple
    left_out: tuple


def _crosstalk_jitter(tx, eq_pulse, phase, m, bin_v, f_b, levels, q, one_ui_eq=None) -> _CrosstalkJitter | None:
    """A crosstalk path's own transmitter's jitter at the slicer, through its own equalized pulse at the phase the path is read at:
    each of its symbols moved by its own offset, to first order the pulse's slope h_J at that phase times
    the offset, as the through path's transmitter is taken (Eq. (93A-28)'s slope). Its random jitter and its timing spectra (from 0
    to f_b / 2, which no loop of the victim tracks: the aggressor's clock is its own) add to the Gaussian budget, sigma_x sqrt(sum
    h_J^2) times their RMS; its dual-Dirac and its tones (each at its peak, as :func:`clock_jitter` takes a tone), its duty-cycle
    distortion (half its peak to peak, each symbol's sign immaterial over independent symbols), its lanes' skew and its bounded jitter
    (by their own distributions) are a bounded term per symbol, sum_n a_n h_J[n] tau_n, convolved into the path's interference
    PDF. A sheet's link
    keeps the annexes' treatment (no jitter on a crosstalk path) and is not read here. What it does not take, a driver's
    data-dependent jitter and a drift, it leaves out and says. None: a path with no transmitter or one with no jitter.

    A transmitter that moves its transitions (``jitter_mode="edge"``) is read through its own kernel (the module
    :mod:`~linkelf.engines.statistical._jitter_kernels`): its random jitter by its correlation through the step's slope and the
    symbols' steps, its bounded offsets per edge on the step's slope, each edge's symbol step by its own distribution (the edges'
    shared symbols taken as independent: the variance exact, the shape near it); ``one_ui_eq`` the path's one-UI pulse, for an FFE
    at the output point."""
    if tx is None or not getattr(tx, "has_jitter", False) and not getattr(tx, "ddj_ui", ()):
        return None
    start = phase % m or m
    h = JV.jitter_response(eq_pulse, phase % m, m, len(range(start, eq_pulse.size - 1, m)))
    lv = np.asarray(levels if levels is not None else P.pam_levels(int(tx.n_levels)), dtype=float)
    sigma_x2 = float(np.mean(lv ** 2))
    variance = float(tx.jitter_rj_ui) ** 2 + sum(spectrum_variance(*fold_to_band(src.spectrum.f_hz, src.spectrum.psd, f_b / 2), 0.0,
                                                                   f_b / 2)
                                                 for src in tx.jitter_sources if src.spectrum is not None)   # the band rule: folded
    sigma = math.sqrt(sigma_x2 * float(np.sum(h ** 2)) * variance)
    zs = None                                                    # (values, probabilities) of each offset's symbol factor
    if getattr(tx, "jitter_mode", None) == "edge":
        n = h.size
        kernel = JK.tx_kernel(tx, eq_pulse, eq_pulse if one_ui_eq is None else one_ui_eq, m, pad_ui=8 + len(tx.ffe_taps))
        u = JK.tx_slopes(kernel, start, m, n)
        spectra = tuple(_in_band(src, tx) for src in tx.jitter_sources if src.spectrum is not None)    # the band rule: folded
        r = JK.correlations({"tx": spectra}, {"tx": float(tx.jitter_rj_ui)}, f_b, kernel.weights.size, None, 1.0)["tx"]
        sigma = math.sqrt(max(JV.kernel_variance(u, kernel.weights, r, sigma_x2), 0.0))
        z, pz = np.zeros(1), np.ones(1)
        for bm in kernel.weights:
            z = (z[:, None] + bm * lv[None, :]).ravel()
            pz = (pz[:, None] * np.full(lv.size, 1 / lv.size)[None, :]).ravel()
        h, zs = u, (z, pz)
    bounded = []                                                 # (offsets_ui, probabilities) per symbol, independent
    dd = float(tx.jitter_dd_ui) + sum(abs(float(t[0])) for lv_ in tx.jitter_extra if isinstance(lv_, PeriodicJitter) for t in lv_.tones)
    if dd:
        bounded.append(((-dd, dd), (0.5, 0.5)))
    left = []
    for lv_ in tx.jitter_extra:
        if isinstance(lv_, DutyCycle) and float(lv_.pp):
            bounded.append(((-float(lv_.pp) / 2, float(lv_.pp) / 2), (0.5, 0.5)))
        elif isinstance(lv_, BoundedJitter) and float(lv_.amplitude) or isinstance(lv_, LaneSkew) and any(lv_.values_ui):
            bounded.append(timing_distribution(lv_))             # lanes: each symbol's lane as if drawn, the variance over the lanes exact
        elif isinstance(lv_, (FrequencyOffset, SpreadSpectrum)):
            left.append(f"{tx.name}: its {type(lv_).__name__}, a drift of a crosstalk path's clock, is not on its pulse: the walk "
                        "leaves it out, and a time-domain run draws it")
    if tx.ddj_ui:
        left.append(f"{tx.name}: data-dependent jitter is not on a pulse")
    left += [f"{tx.name}: {src.source_id}, a timing source with no spectrum, is not on a pulse (a time-domain run draws it)"
             for src in tx.jitter_sources if src.spectrum is None]
    pdf = None
    z, pz = (lv, np.full(lv.size, 1 / lv.size)) if zs is None else zs
    for x, pr in bounded:
        for hn in h:
            vals = np.outer(z * hn, np.asarray(x, dtype=float)).ravel()
            if not np.any(np.abs(vals) >= bin_v / 2):
                continue
            one = P.pdf_from_masses(vals, np.outer(pz, np.asarray(pr, dtype=float)).ravel(), bin_v)
            pdf = one if pdf is None else P.pdf_convolve(pdf, one)
    kind = "its own kernel (its transitions moved)" if zs is not None else "its own pulse"
    if not sigma and pdf is None and not left:
        return None
    notes = (f"{tx.name}: a crosstalk path's transmitter: its jitter taken through {kind} at the path's phase, to first order "
             f"({sigma:.4g} V RMS random, and its bounded jitter in the path's interference)",) \
        if sigma or pdf is not None else ()
    return _CrosstalkJitter(sigma, pdf, notes + tuple(left), tuple(left))


def _no_lock(cdr, rj_ui, dd_ui, tones, error) -> ValueError:
    """The walk's refusal of a bang-bang loop it finds no lock for, in place of the bare "no lock point":
    what jitter the detector's curve was read with, and why a time-domain run may still lock. A refusal, as before: a model of a loop
    that tracks a tone larger than its curve's width is the clock recovery step's. The error's own words follow."""
    big = max((abs(float(a)) for a, _ in tones), default=0.0)
    tone = f", tones up to {big:.4g} UI peak (each read through what the loop leaves of it)" if tones else ""
    return ValueError(f"{cdr.name}: the walk finds no lock point for the bang-bang loop: with the jitter at its edges (random "
                      f"{float(rj_ui):.4g} UI RMS, dual-Dirac {float(dd_ui):.4g} UI{tone}) the detector's curve, smoothed by that jitter, "
                      "has no falling zero crossing. A time-domain run may still lock, its loop following a slow tone as it moves, which "
                      f"the walk's linearized loop does not. ({error})")


def _bb_notes(point, cdr, loop, path, f_b, n_levels, extra_tones=()) -> list:
    """What a walk says of a bang-bang clock recovery."""
    try:
        bw = f"{CDR.jitter_transfer_bandwidth(f_b, loop.kp, loop.ki, loop.update_ui, loop.latency_ui, loop.decision_delay_ui):.4g} Hz"
    except ValueError:
        bw = "beyond what the loop resolves"
    how = "given" if point.given else f"solved with the jitter at its edges in {point.iterations} passes"
    out = [f"{cdr.name}: a bang-bang detector of gain {point.gain:.4g} per UI ({how}), lock {point.lock_ui:+.4f} UI, loop bandwidth {bw}; "
           f"{point.random_ui:.4g} UI RMS left at the sampling instants (its own noise {point.self_ui:.4g}), hunting "
           f"{point.hunting.peak_to_peak_ui:.4g} UI peak to peak as a dual-Dirac term; the loop is linearized at its operating point, "
           "and a slip is time-domain only"]
    if not point.converged:
        out.append(f"{cdr.name}: the bang-bang gain did not settle in {point.iterations} passes (the last two {point.history[-2]:.4g} and "
                   f"{point.history[-1]:.4g} per UI): the walk uses the last")
    if not point.stable:
        out.append(f"{cdr.name}: the loop linearized at the detector's gain is unstable")
    ppm = [lv.ppm for b in _clock_blocks(path) for lv in getattr(b, "jitter_extra", ()) if isinstance(lv, FrequencyOffset)]
    pt = CDR.bb_transition_density(n_levels, cdr.phase_detector.transitions)
    tones = clock_tones(path) + tuple((float(t[0]), float(t[1])) for t in extra_tones)
    # the second-order loop's limits from the block: its lock-in from a step, its register's range
    lock_in = float(cdr.slew_bound_ui_per_ui(transition_density=pt))
    top = float(cdr.frequency_range_ppm())
    out.extend(CP.bb_slew_notes(cdr.loop_design(), cdr.design_gain(), pt, f_b, tones=tones, ppm=ppm, name=cdr.name,
                                lock_in_ui=lock_in if np.isfinite(lock_in) else None,
                                range_ui=top * 1e-6 if np.isfinite(top) else None))
    return out


#: a bang-bang loop whose interpolator's table turns under a drift is warned, when the walk takes its decisions as right (a sequence
#: detector, a transmitter's level table, no slicer, or a clock given with a curve on known decisions), that its bounded term may be
#: low once the table's largest harmonic is at or above this, UI. With a slicer the walk's curve takes the
#: decisions' errors at each offset and no warning is given. Closed-loop runs on the noisy link of a test (the re-measure) put
#: the bounded term of a curve on known decisions about 2 % low at a harmonic of 0.02 UI rising to about 5 % at 0.03 UI, none resolved
#: below about 0.015 UI; with the curve on the loop's own decisions and the orbit the walk's bounded term is within 0.2 % of those
#: runs less their floor at 0.02 UI and 1.6 to 1.7 % below them at 0.03 UI and the quadrature table (512 turns, three seeds; on known decisions 2.3 to 4.6 % below), and on that
#: link with its noise flat to f_b (both engines taking it whole) 0.4 to 2.6 % below the runs' intervals, inside at 0.005 UI
BB_DRIFT_HARMONIC_UI = 0.02


def _drift_profile(path) -> tuple:
    """The drift a clock recovery's phase follows, for its orbit (:func:`~linkelf.core.analysis.clock_path.bb_orbit`):
    ``(ppm, spread)``, the frequency offsets' part, ppm, and each spread spectrum as ``(sign, level)``, signed as
    :func:`clock_rotation` signs them (a sampler's level the loop follows with its own sign, a transmitter's with the other)."""
    ppm, spread = 0.0, []
    for step in path.steps:
        if not (hasattr(step.block, "jitter_rj_ui") and isinstance(step.stage, (Source, Decision))
                and step.stage.name in ("tx jitter", "sample")):
            continue
        sign = 1.0 if step.stage.name == "tx jitter" else -1.0
        for lv in getattr(step.block, "jitter_extra", ()):
            if isinstance(lv, FrequencyOffset):
                ppm += sign * lv.ppm
            elif isinstance(lv, SpreadSpectrum):
                spread.append((-sign, lv))
    return float(ppm) + 0.0, tuple(spread)


def _bb_drift_note(cdr, interp, rot, decisions="decision-directed") -> list:
    """What a walk says of a bang-bang loop whose interpolator's table turns under a drift while its curve takes the decisions as right
    (``decisions`` ``"known"``: a sequence detector, a level table, no slicer, a clock given on known decisions): when the table's largest harmonic is at or above :data:`BB_DRIFT_HARMONIC_UI`, its bounded term may be low, since the loop
    runs on its own decisions, which err more as the sampling moves late. Nothing with a curve on the loop's own decisions, no table, no
    drift, or a smaller harmonic."""
    if decisions == "decision-directed" or interp is None or rot is None or not (rot.ppm or rot.swept):
        return []
    h = interp.harmonics()
    if not h.amplitudes_ui.size:
        return []
    top = int(np.argmax(h.amplitudes_ui))
    a = float(h.amplitudes_ui[top])
    if a < BB_DRIFT_HARMONIC_UI:
        return []
    drift = f"{rot.ppm:+g} ppm" + (f", swept over {rot.swept[0]:+g} to {rot.swept[1]:+g} ppm" if rot.swept else "")
    return [f"{cdr.name}: the interpolator's table turns under the drift ({drift}) and its largest harmonic, order {int(h.orders[top])} "
            f"of {a:.4g} UI, is at or above {BB_DRIFT_HARMONIC_UI:g} UI, and the walk takes the detector's decisions as right here (a "
            "sequence detector, a level table, no slicer, or a clock given on known decisions), so on a link noisy enough to err the "
            "bounded term may be low: the loop runs on its own decisions, which err more as the sampling moves late, and tracks the "
            "table's tones less than the walk says (by about 2 to 5 % on the noisy validation link at a harmonic of 0.02 to 0.03 UI"
            "). A time-domain run shows it"]


def _bb_orbit_notes(cdr, orbit, interpolated, spread) -> list:
    """What a walk says of a bang-bang loop's orbit under a drift."""
    swept = f", {len(spread)} spread spectrum's profile" if spread else ""
    if not orbit.held:
        return [f"{cdr.name}: under the drift ({orbit.ppm:+g} ppm{swept}) the loop's orbit leaves the detector's curve: the loop slips, "
                "which only a time-domain run shows; the walk keeps the hunting and the harmonic balance with no drift"]
    read = (f"{orbit.settle_turns} turn{'s' if orbit.settle_turns != 1 else ''} settled and {orbit.read_turns} read, of {orbit.turn_ui:.6g} UI"
            if orbit.read_turns else f"{orbit.updates} updates read, a turn being longer than the {CP.ORBIT_MAX_UPDATES} updates it runs")
    out = [f"{cdr.name}: under the drift ({orbit.ppm:+g} ppm{swept}) the loop's orbit (its own update recursion on the detector's mean "
           f"output, the data's phase ramp in its argument, the interpolator looked up inside; {read}) leaves {orbit.spread_ui:.4g} UI RMS "
           f"of hunting and rounding, which joins the random jitter in place of the hunting with no drift, and lags the drift by "
           f"{orbit.mean_ui:+.4g} UI, which joins the dual-Dirac bound; a mean-field orbit: a slip and acquisition are time-domain only"]
    if interpolated is not None and orbit.read_turns:
        out.append(f"{cdr.name}: the orbit's part locked to the interpolator's turn peaks at {orbit.bounded_ui:.4g} UI, the bounded term, in "
                   f"place of the harmonic balance's {interpolated.peak_ui:.4g} UI (which takes the loop at its lock, not lagging the drift)")
    elif interpolated is not None:
        out.append(f"{cdr.name}: the drift is too slow for whole turns of the orbit: the bounded term is the harmonic balance's "
                   f"{interpolated.peak_ui:.4g} UI, its tones deep inside the loop's band")
    return out


def _bb_loop_jitter(path, cdr, operating, loop, pi_tones, interp, rotation, f_b, n_levels, rj_ui, dd_ui, curve=None,
                    decisions=None, edge_dd_ui=None) -> tuple:
    """What a bang-bang loop at its operating point leaves at the sampling instants, as a walk takes it (the module notes), for the
    walk and the internal pattern walk alike: the white RJ through the loop at its gains with the detector's own noise in
    quadrature, the clocks' spectra through it and each tone at its own describing gain, the interpolator's tones and rounding, and
    half the hunting's peak to peak on the dual-Dirac bound. Under a drift (a frequency offset or a spread spectrum on the path's clocks)
    the loop's orbit (:func:`~linkelf.core.analysis.clock_path.bb_orbit`) is run once on ``curve`` (the detector's
    jitter-free curve; with none, the Gaussian curve of the operating point's gain and lock): where it holds, its spread joins the
    random jitter in place of the hunting, its lag the dual-Dirac bound, and, read over whole turns, its part locked to the
    interpolator's turn is the bounded term in place of the harmonic balance's. ``decisions``: with no ``curve`` (a given clock),
    the decisions its curve was read on (an S-curve's ``decisions``; None: not known), for :func:`_bb_drift_note`. ``edge_dd_ui``:
    the dual-Dirac the orbit's curve is smoothed by at the edges, where it is not ``dd_ui`` (a transmitter's jitter moved on the curve,
    a sampler's duty-cycle distortion and bounded jitter); None: ``dd_ui``.

    Returns ``(rj_ui, dd_ui, clocked, interpolated, warnings, orbit)``: the random jitter and the dual-Dirac amplitude before the
    clocks' spectra and tones are added (:func:`_with_clock_jitter`), the :class:`ClockJitter` those add, the
    :class:`~linkelf.core.analysis.clock_path.InterpolatorJitter` (None with no interpolator), what the walk says of the loop, and the
    :class:`~linkelf.core.analysis.clock_path.BbOrbit` (None with no drift)."""
    rj_in, dd_in = rj_ui, dd_ui
    rj_ui = float(np.hypot(tracked_rj_ui(rj_in, f_b, loop), operating.self_ui))
    clocked = clock_jitter(path, f_b, loop)                          # the spectra through the loop at its gains, and the notes
    clocked = clocked._replace(tones_ui=float(sum(operating.tones_ui)))    # each tone through the loop at its own gain
    interpolated = None
    n_clock = len(operating.tones_ui) - len(pi_tones)
    pt = curve.transition_density if curve is not None else CDR.bb_transition_density(n_levels, cdr.phase_detector.transitions)
    if interp is not None:                                           # the interpolator's tones: their summed peak, not each one's
        gains = {int(round(t[1] / _rate(interp, rotation, f_b))): g for t, g in zip(pi_tones, operating.tone_gains[n_clock:])}
        # a vote runs the loop at its own gain over the mean's: the normalization over it
        pd = cdr.design_gain() / CP.update_gain(cdr.loop_design(), pt)
        interpolated = CP.interpolator_jitter(interp, cdr, f_b, rotation.ppm, detector="bb", pd_gain=pd, gain=operating.gain,
                                              tone_gains=gains)
        clocked = clocked._replace(tones_ui=float(sum(operating.tones_ui[:n_clock])) + interpolated.peak_ui,
                                   notes=clocked.notes + _pi_notes(cdr, interp, interpolated, rotation, f_b))
    hunting = 0.5 * operating.hunting.peak_to_peak_ui
    said = _bb_notes(operating, cdr, loop, path, f_b, n_levels, pi_tones)
    decisions = (decisions or "decision-directed") if curve is None else getattr(curve, "decisions", "known")
    orbit = None
    ppm, spread = _drift_profile(path)
    if ppm or spread:                                                # the orbit under the drift
        on = curve if curve is not None else BB.gaussian_edge_curve(operating.gain, operating.lock_ui, n_levels,
                                                                    cdr.phase_detector.transitions)
        orbit = CP.bb_orbit(cdr, on, cdr.design_gain(), ppm, spread=spread, f_baud_hz=f_b, rj_ui=operating.random_ui,
                            dd_ui=dd_in if edge_dd_ui is None else float(edge_dd_ui), tones_ui=tuple(operating.tones_ui[:n_clock]),
                            lock_ui=operating.lock_ui)
        if orbit.held:
            rj_ui = float(np.hypot(rj_ui, orbit.spread_ui))
            hunting = abs(orbit.mean_ui)
            if interpolated is not None and orbit.read_turns:
                clocked = clocked._replace(tones_ui=float(sum(operating.tones_ui[:n_clock])) + orbit.bounded_ui)
        said += _bb_orbit_notes(cdr, orbit, interpolated, spread)
    if orbit is None and not operating.hunting.peak_to_peak_ui:       # a loop its noise drives: the rounding
        r2 = _bb_rounding_ui2(cdr, operating.self_ui)
        if r2:
            rj_ui = float(np.hypot(rj_ui, np.sqrt(r2)))
            said.append(f"{cdr.name}: with no drift and no hunting, the loop's own noise ({operating.self_ui:.4g} UI RMS) moves its phase "
                        f"over the interpolator's codes, held at its lock: their rounding adds {np.sqrt(r2):.4g} UI RMS to the random "
                        "jitter")
    dd_ui = dd_ui + hunting
    said += _bb_drift_note(cdr, interp, rotation, decisions)
    return rj_ui, dd_ui, clocked, interpolated, said, orbit


def _bb_rounding_ui2(cdr, spread_ui=None) -> float:
    """The variance a bang-bang loop's phase interpolator rounding adds at the sampling instants where the loop's own noise drives it
    (no drift, no hunting): the rounding of the loop's phase, spread by its own noise ``spread_ui`` over the codes and held
    at its lock (:func:`~linkelf.core.analysis.clock_path.held_rounding_ui2`): the rounded loop's own law, whose
    phase drifts within a code with no pull back to the lock, from the two-code dither's mean, the step
    squared over 6, where the noise is far below a step (the static case), to the step squared over 12 where it spreads over many
    (the rounding of a phase spread over the codes, as under a drift), at its mean over the lock's place. A table's step
    is its steps' RMS. With no spread given, the step squared over 12. Against closed-loop runs with a plain step at four places of the
    lock between two codes, the form read at those places is 0.92 to 0.99 of the variance the step adds (a rounded Gaussian phase, the
    form until that step, 0.75 to 0.98), and on the NRZ reference link (64 steps per UI, the loop's own noise 0.30 to 0.42 of a step)
    the random jitter lies within the 2.1 % of the runs averaged over four places on all 16 rows."""
    loop = cdr.loop_design()                   # through its contract
    pi = loop.interpolator
    if pi is None:
        steps = loop.pi_steps_per_ui
        if not steps:
            return 0.0
        d = 1.0 / float(steps)
    else:
        s = float(pi.step_ui)
        steps = s * (1 + np.asarray(pi.dnl_lsb, dtype=float)) if pi.table_ui else np.array([s])
        d = float(np.sqrt(np.mean(np.asarray(steps, dtype=float) ** 2)))
    if spread_ui is None:
        return d * d / 12
    return CP.held_rounding_ui2(d, float(spread_ui))


def _mm_loop(cdr, gain) -> CP.LoopDesign:
    """A Mueller-Muller loop as it runs: its gains times its detector's own gain ``gain`` over its ``pd_gain``, as the
    time-domain loop divides the detector's output by ``pd_gain``, and its decisions' delay as bound from the wiring.
    With ``gain`` equal to ``pd_gain`` it is the loop at its gains as designed, to the bit."""
    return cdr.loop_design(float(gain))                               # through its contract


def _mm_notes(cdr, loop, gain, lock_ui, f_b) -> list:
    """What a walk and the internal pattern walk say of a Mueller-Muller loop: its detector's gain, its lock, the gains it runs at and its
    bandwidth there; and when its ``pd_gain`` is more than 10 % off the detector's gain, that the loop does not run at the bandwidth
    it was designed for, in either engine."""
    pd = float(cdr.design_gain())
    ratio = float(gain) / pd
    try:
        bw = f"{CDR.jitter_transfer_bandwidth(f_b, loop.kp, loop.ki, loop.update_ui, loop.latency_ui, loop.decision_delay_ui):.4g} Hz"
    except ValueError:
        bw = "beyond what the loop resolves"
    out = [f"{cdr.name}: a Mueller-Muller detector of gain {gain:.4g} V per UI at its lock ({lock_ui:+.4f} UI, on the slicer's input), "
           f"pd_gain {pd:.4g}: the loop runs at kp and ki times {ratio:.4g}, as the time-domain loop runs it, loop bandwidth {bw}; the "
           "lock point and the jitter transfer are a linear model; a limit cycle or a slip is time-domain only"]
    if abs(ratio - 1) > 0.1:
        out.append(f"{cdr.name}: its pd_gain is {abs(ratio - 1):.0%} off its detector's gain at the lock, so the loop does not run at the "
                   f"gains it was designed for, in the time domain either: set pd_gain to {gain:.4g} for those")
    return out


def _mm_loop_jitter(path, cdr, gain, lock_ui, interp, rotation, f_b, rj_ui) -> tuple:
    """What a Mueller-Muller loop leaves at the sampling instants, as a walk takes it (the module notes), for the walk and the pattern
    path alike: the white RJ through its error transfer at the gains it runs at (its gains times its detector's own
    gain ``gain`` at the lock over ``pd_gain``, as the time domain runs it; :func:`_mm_loop`), a clock's spectra and
    tones on ``path`` through it (:func:`clock_jitter`; none with ``path`` None, a sheet's noise), and the interpolator's tones and
    rounding at the lock ``lock_ui`` (the loop's phase axis).

    Returns ``(rj_ui, clocked, interpolated, warnings)``: the random jitter before the clocks' spectra and tones are added
    (:func:`_with_clock_jitter`), the :class:`ClockJitter` with the interpolator's terms in it (None with ``path`` None), the
    :class:`~linkelf.core.analysis.clock_path.InterpolatorJitter` (None with no interpolator), and what the walk says of the loop."""
    loop = _mm_loop(cdr, gain)
    rj_ui = tracked_rj_ui(rj_ui, f_b, loop)
    clocked = None if path is None else clock_jitter(path, f_b, loop)
    said = _mm_notes(cdr, loop, gain, lock_ui, f_b)
    interpolated = None
    if interp is not None:                                           # the interpolator's tones and its rounding (pi_steps_per_ui's: no tones)
        interpolated = CP.interpolator_jitter(interp, loop, f_b, rotation.ppm, lock_ui=lock_ui)
        clocked = clocked._replace(variance_ui2=clocked.variance_ui2 + interpolated.quantization_ui2,
                                   tones_ui=clocked.tones_ui + interpolated.peak_ui,
                                   notes=clocked.notes + _pi_notes(cdr, interp, interpolated, rotation, f_b))
    return rj_ui, clocked, interpolated, said


def _with_clock_jitter(clocked, rj_ui, dd_ui) -> tuple:
    """The random jitter and the dual-Dirac amplitude with a clock's spectra (in variance) and tones (on the bound) added."""
    if clocked.variance_ui2:
        rj_ui = float(np.sqrt(rj_ui ** 2 + clocked.variance_ui2))
    if clocked.tones_ui:
        dd_ui = dd_ui + clocked.tones_ui
    return rj_ui, dd_ui


def _receiver_lanes(link) -> tuple:
    """``(link, lanes)``: the receiver's lanes of a link (:class:`~linkelf.engines.statistical._lanes.RxLanes`), None where none differ, and the link with its sampler's own
    lane settings taken off, so that the rest of the walk reads a plain sampler. The gains and offsets are its ADC's, the timing skews
    its sampler's :class:`~linkelf.core.noise.jitter.LaneSkew` (their mean out, as the time domain takes it), the track bandwidths its
    sampler's; where the numbers of lanes differ, over their least common multiple."""
    e = next((b.errors for b in link.blocks.values() if isinstance(b, AdcQuantizer) and b.errors is not None and not b.bypass), None)
    if e is not None and not (np.any(e.offsets_v) or np.any(e.gains != 1.0)):
        e = None
    name = next((n for n, b in link.blocks.items() if isinstance(b, Sampler)), None)
    smp = link.blocks.get(name)
    track = getattr(smp, "track_bandwidth_hz", None)
    track = () if track is None else tuple(np.atleast_1d(np.asarray(track, dtype=float)))
    skew_levels = [x for x in getattr(smp, "jitter_extra", ()) if isinstance(x, LaneSkew)]
    with _warnings.catch_warnings():                                  # what the blocks' other jitter warns of was said as they were built
        _warnings.simplefilter("ignore")
        for n, b in list(link.blocks.items()):                       # lanes of equal skew are no jitter
            rest = tuple(x for x in getattr(b, "jitter_extra", ()) if not isinstance(x, LaneSkew) or any(x.values_ui))
            if len(rest) < len(getattr(b, "jitter_extra", ())):
                link = link.replace(n, dataclasses.replace(b, jitter_extra=rest))
        if e is None and not track and not LN.skews(smp):
            return link, None
        if track or LN.skews(smp):
            link = link.replace(name, dataclasses.replace(smp, track_bandwidth_hz=None,
                                                          jitter_extra=tuple(x for x in smp.jitter_extra if not isinstance(x, LaneSkew))))
    e = ConverterErrors() if e is None else e
    size = math.lcm(e.lanes, max(len(track), 1), *(x.lanes for x in skew_levels))

    def of(row):
        return np.tile(np.asarray(row, dtype=float), size // len(row))

    skew = sum((of(x.values_ui) for x in skew_levels), np.zeros(size))
    return link, LN.RxLanes(of(e.gains), of(e.offsets_v), skew, tuple(of(track)) if track else ())


def _per_sample_variance(path) -> float:
    """The variance, V^2, of a path's noise that takes its own value at every sample between the sampler and the ADC (a noise adder of
    ``kind="samples"`` there, the ADC's input-referred noise): it goes through the lanes' gains, as the noise ahead of the sampler does."""
    at = next((i for i, s in enumerate(path.steps) if getattr(s.stage, "acts", None) == "quantize"), 0)
    out = 0.0
    for i, d in _voltage_sources(path):
        if i < at and path.steps[i].block is not path.steps[at].block and path.steps[i].block.input_kinds == frozenset({"samples"}):
            out += (float(np.trapezoid(d.spectrum.psd, d.spectrum.f_hz)) if d.spectrum is not None
                    else float(getattr(d.distribution, "std_v", 0.0)) ** 2)
    return out


def _level_error_notes(link) -> list:
    """The ADC's level errors, which a walk takes by their variance."""
    return [f"{n}: the errors of its levels (inl_lsb, {float(np.sqrt(np.mean(np.square(b.errors.inl_lsb)))):.3g} LSB RMS) are taken by "
            "their variance, beside the quantization's; the pattern they leave, the same error at the same voltage, is not held: the time "
            "domain runs it" for n, b in link.blocks.items() if isinstance(b, AdcQuantizer) and b.errors is not None
            and len(b.errors.inl_lsb) and np.any(np.asarray(b.errors.inl_lsb))]


def _clock(link):
    for block in link.blocks.values():
        if any(isinstance(s, Decision) and s.acts == "clock" for s in block.stages()):
            return block
    return None


def moves_pulses(tx) -> bool:
    """Whether a transmitter's jitter moves each symbol's whole pulse by the symbol's offset, as the moved pulses' model takes it
    (:func:`~linkelf.core.analysis.jitter_to_voltage.moved_pulse_eyes`): its hold displaces each symbol
    (``jitter_mode="pulse"``, the annexes' model) ahead of its Tx FFE (``jitter_point="symbol"``) or with one tap, on equally
    spaced levels. A transmitter that moves its transitions (``"edge"``, the default), or the UIs of its FFE's output (``"output"``
    with more than one tap), moves no symbol's pulse alone: the walk takes an edge-mode transmitter's jitter through its own kernel
    and the UIs of a pulse-mode FFE output by the annexes' slope.

    Examples
    --------
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> moves_pulses(PamTransmitter("tx", tb, ffe_taps=(-0.1, 0.9), jitter_point="symbol", jitter_mode="pulse"))
    True
    >>> moves_pulses(PamTransmitter("tx", tb, ffe_taps=(-0.1, 0.9), jitter_mode="pulse")), moves_pulses(PamTransmitter("tx", tb))
    (False, False)
    """
    return bool(tx is not None and getattr(tx, "jitter_mode", None) == "pulse" and getattr(tx, "equal_levels", True)
                and (getattr(tx, "jitter_point", "output") == "symbol" or np.size(tx.ffe_taps) == 1))


def _alternating_ui(levels) -> float:
    """Half the summed peak to peak of the duty-cycle distortions among a clock's levels, UI."""
    return float(sum(float(lv.pp) for lv in levels if isinstance(lv, DutyCycle))) / 2


def _bounded(levels):
    """The bounded uncorrelated jitter among a clock's levels (at most one), or None."""
    return next((lv for lv in levels if isinstance(lv, BoundedJitter) and lv.amplitude), None)


def _timing_levels(tx, sampler, phases_ui=()) -> Rec:
    """A transmitter's and a sampler's duty-cycle distortion and bounded jitter as the walk takes them: the keywords of
    :func:`~linkelf.core.analysis.jitter_to_voltage.moved_pulse_eyes` (``moves``, None with none to take), whether the transmitter's
    are taken (``tx``: its hold moves each symbol's pulse, :func:`moves_pulses`), the sampler's interpolation, the dual-Dirac that
    stands for the sampler's at a bang-bang detector's edges (``edge_dd_ui``: half its duty-cycle distortion's peak to peak, and its
    bounded jitter's RMS, its bound over sqrt(3)), the transmitter's jitter as the detector's curve moves its symbols' pulses
    (``tx_edge``: :func:`_bb_clock`'s ``tx_moved``, None where the transmitter's hold moves no symbol or it has no jitter) and what the walk says of them (``notes``). ``phases_ui``: a clock path's offsets of more than two phases,
    each UI's sampling instant at one of them, as many UIs at each: a sampler's offset among them with equal weights, added to its
    bounded jitter's, and their RMS at the edges."""
    tx_levels = tuple(getattr(tx, "jitter_extra", ())) if tx is not None else ()
    s_levels = tuple(getattr(sampler, "jitter_extra", ())) if sampler is not None else ()
    takes_tx = moves_pulses(tx)
    tx_a, tx_b = (_alternating_ui(tx_levels), _bounded(tx_levels)) if takes_tx else (0.0, None)
    s_a, s_b = _alternating_ui(s_levels), _bounded(s_levels)
    moves = None
    shifts = JV.clock_offsets(0.0, s_b, phases_ui=phases_ui)       # the phases' offsets, with the bounded jitter's about each
    if tx_a or tx_b is not None or s_a or shifts is not None:
        moves = {"offsets_ui": JV.clock_offsets(0.0, tx_b), "alternating_ui": tx_a, "shifts_ui": shifts,
                 "alternating_shift_ui": s_a}
    edge = abs(s_a) + (float(s_b.amplitude) / np.sqrt(3) if s_b is not None else 0.0)
    if len(phases_ui):
        edge += float(np.sqrt(np.mean(np.square(phases_ui))))
    tx_edge = None
    if takes_tx:
        rj, dd = float(tx.jitter_rj_ui), float(tx.jitter_dd_ui)
        offsets = JV.clock_offsets(dd, tx_b)
        if rj:                                     # the random jitter on Gauss-Hermite points, as the moved pulses take it
            g, gw = np.polynomial.hermite_e.hermegauss(JV.RANDOM_POINTS)
            x, p = offsets if offsets is not None else (np.zeros(1), np.ones(1))
            offsets = ((x[:, None] + rj * g[None, :]).ravel(), (p[:, None] * (gw / gw.sum())[None, :]).ravel())
        if offsets is not None or tx_a:
            tx_edge = (offsets, tx_a, rj, dd)
    notes = [f"{blk.name}: its bounded jitter is shaped by a filter of {len(b.fir)} taps: the walk takes its distribution per UI, not its "
             "correlation from UI to UI" for blk, b in ((tx, tx_b), (sampler, s_b)) if b is not None and np.size(b.fir) > 1]
    return Rec(tx=takes_tx, moves=moves, interp=getattr(sampler, "interp", "cubic"), edge_dd_ui=float(edge), tx_edge=tx_edge,
               notes=notes)


def _timing(tx, sampler, m, cancelled_v, q, phases_ui=()) -> Rec:
    """What the moved pulses' model reads of a walk, the budget's ``timing``: the transmitter's dual-Dirac, duty-cycle
    distortion and bounded jitter and whether it moves its symbols' pulses (:func:`moves_pulses`), the sampler's duty-cycle
    distortion and bounded jitter and its interpolation, a clock path's offsets of more than two phases (``clock_phases_ui``,
    :func:`_clock_phases`), the DFE's cancellation of each post-cursor and the grid."""
    tx_levels = tuple(getattr(tx, "jitter_extra", ())) if tx is not None else ()
    s_levels = tuple(getattr(sampler, "jitter_extra", ())) if sampler is not None else ()
    return Rec(samples_per_ui=int(m), cancelled_v=np.asarray(cancelled_v, dtype=float), interp=getattr(sampler, "interp", "cubic"),
               drop_small_cursors=bool(q.drop_small_cursors), tx_moves=moves_pulses(tx),
               tx_dd_ui=0.0 if tx is None else float(tx.jitter_dd_ui), tx_rj_ui=0.0 if tx is None else float(tx.jitter_rj_ui),
               tx_alternating_ui=_alternating_ui(tx_levels),
               tx_bounded=_bounded(tx_levels), sampler_alternating_ui=_alternating_ui(s_levels), sampler_bounded=_bounded(s_levels),
               clock_phases_ui=tuple(float(v) for v in phases_ui))


def _tone_homes(path) -> list:
    """For each tone :func:`~linkelf.blocks.paths.clock_tones` gives, in its order, its home: ``"tx"`` for a tone only the
    transmitter holds at its frequency, ``"sampler"`` otherwise (a sampler's, or one of the relative timing of both clocks)."""
    tones = _clock_tone_list(path)
    phased, _ = _phased_frequencies(tones)
    out, done = [], set()
    for a, f, _, at_sampler in tones:
        if f not in phased:
            out.append("sampler" if at_sampler else "tx")
        elif f not in done:
            out.append("sampler")
            done.add(f)
    return out


def _tones_left(path, operating, mm_clock, f_b) -> tuple:
    """What the loop leaves at the sampling instants of each periodic tone a path's clocks hold (:func:`~linkelf.blocks.paths.clock_tones`),
    ``((peak_ui, f_hz), ...)``, for the moved pulses' reading of the budget: a bang-bang loop's at each tone's
    own describing gain (its operating point's ``tones_ui``), a Mueller-Muller loop's A |1 - H(f)| at its gains as it runs, and the
    tone whole with no loop. Their sum is in the dual-Dirac bound as before."""
    tones = clock_tones(path)
    if not tones:
        return ()
    if operating is not None:
        left = tuple(float(b) for b in operating.tones_ui[:len(tones)])
    elif mm_clock is not None:
        left = tuple(float(abs(a) * abs(1 - CP.loop_transfer(mm_clock.loop, [f], f_b)[0])) for a, f in tones)
    else:
        left = tuple(abs(float(a)) for a, _ in tones)
    return tuple((b, float(f)) for b, (_, f) in zip(left, tones))


def walk_parameters(conf, *, der_target=1e-4, bin_v=1e-5, pass_threshold_db=0.0, noise_ui=2 ** 12) -> Parameters:
    """What the shared procedures read, for a link that is not a sheet's: the blocks' values, and the rest of what they ask at its neutral.

    Parameters
    ----------
    conf : ConfiguredLink
    der_target : float, default 1e-4
        The detector error ratio the figure is read at.
    bin_v : float, default 1e-5
        The PDFs' largest bin.
    pass_threshold_db : float, default 0
    noise_ui : int, default 4096
        UIs of the noise spectra.

    Returns
    -------
    Parameters
    """
    link = conf.link
    tx = transmitter(path_stages(link)[0].steps)
    tb = next(iter(link.blocks.values())).timebase
    par = Parameters()
    s = par.signal
    s.samples_per_ui, s.ui_s, s.f_baud_hz = tb.samples_per_ui, tb.ui_s, 1 / tb.ui_s
    s.sample_dt_s = tb.dt_s
    s.n_levels = 2 if tx is None else int(tx.n_levels)
    s.rlm, s.der_target = 1.0, der_target
    s.sigma_x = float(np.sqrt((s.n_levels ** 2 - 1) / (3 * (s.n_levels - 1) ** 2)))
    if tx is not None and not tx.equal_levels:                     # a level table: its symbols' power
        s.sigma_x = float(np.sqrt(np.mean(tx.level_table ** 2)))
    n = par.noise
    n.crest_factor, n.force_bin, n.bin_v, n.a_dd_ui, n.sigma_rj_ui, n.limit_jitter_to_dfe_span = 0, 0, bin_v, 0.0, 0.0, 0
    c = par.calibration
    c.rx, c.psd, c.force_bbn_q, c.bbn_q = 0, 0, 0, 0
    par.rx.n_qb, par.rx.mlse = 0, 0
    r = par.report
    r.pass_threshold_db, r.ew, r.t_o_mui, r.samples_for_c2m = pass_threshold_db, 0, 0, 32
    par.ffe.noise_ui, par.ffe.use, par.ffe.opt_method, par.ffe.cmx = noise_ui, False, "", 0
    par.tx.snr_with_c0 = 0
    after = after_sampler(path_stages(link)[0])
    rxffe = rx_ffe(after)
    if rxffe is not None:
        par.ffe.cmx, par.ffe.use = rxffe.cursor, True
    dfe = next((s.block for s in after if isinstance(s.stage, Decision) and s.stage.acts == "slice" and hasattr(s.block, "levels_v")), None)
    n_taps = 0 if dfe is None else len(dfe.taps)
    par.dfe.n_taps, par.dfe.bmax, par.dfe.bmin = n_taps, np.full(n_taps, np.inf), np.full(n_taps, -np.inf)
    par.dfe.floating, par.dfe.step = 0, 0
    if dfe is not None and _detects_sequences(dfe):          # the MLSD reference receiver's figure (178A.1.10)
        par.rx.mlse = 1
        par.noise.add_rx_noise = pass_threshold_db             # Delta COM_an not given: the minimum COM limit (178A.1.10.1)
        par.signal.der_cdr, par.report.trunc = 1e-2, 128       # the sheet reader's defaults; neither moves the figure the text gives
        par.noise.q_budget_adj = 0                             # the reader's: no adjustment of the modification
        par.run.text_switches = TextSwitches.only(_MLSE_TEXT)
    return par


def _wander_v(path, sigma_a) -> float:
    """The RMS of the baseline wander of a path's slow corners, on random symbols of RMS ``sigma_a`` at the decision: the symbols' RMS
    times the pulse's DC sum there, the sum of its UI-spaced samples at the sampling phase, since a corner far below the symbol rate
    sees each symbol by its pulse's area, not by its main cursor."""
    return float(np.sqrt(sum(s.block.wander_rms(sigma_a) ** 2 for s in path.steps if isinstance(s.stage, Filter) and s.stage.slow)))


#: the levels of a clock's ``jitter_extra`` the moved pulses take
_MOVED = (DutyCycle, BoundedJitter)


class EdgeJitterSlopeWarning(LinkElfWarning):
    """A walk took the jitter of a transmitter that moves its transitions (``jitter_mode="edge"``) by each symbol's slope term, which
    reads low for jitter fast against the symbol rate (the module notes, "A transmitter's jitter"): where the walk does not take it
    through its kernel, under a sequence detector; raised once per walk, naming the block; the walk's result holds the same words in
    its warnings."""


class ClockModelWarning(LinkElfWarning):
    """A walk read a clock recovery whose model at the lock leaves out some of its settings
    (:meth:`~linkelf.blocks.clock.base.ClockRecovery.lock_model_omits`: a digital loop's register word lengths, whose saturation,
    dead zone and phase grid the linear model does not hold, a frequency register a step does not take to its range, and a
    freeze) or a given
    lock point and gain with an edge comparator's offset, whose own noise it then takes high:
    raised once per walk, naming the block and the settings; the walk's result holds the same words in its warnings. A time-domain
    run holds them."""


def _clock_model_said(cdr) -> str:
    """What a walk says of a clock recovery's settings its model at the lock leaves out (:class:`ClockModelWarning`); empty with
    none."""
    omits = () if cdr is None else tuple(cdr.lock_model_omits())
    if not omits:
        return ""
    return (f"{cdr.name}: the walk reads the loop through its model at the lock, which leaves out {'; '.join(omits)}: the walk takes "
            "the loop as its model does (its registers unbounded and exact, tracking throughout), a time-domain run holds them")


#: an edge-mode transmitter's tone above this fraction of the symbol rate is fast against it: a pulse-mode transmitter's edges carry
#: 0.988 of a tone at f_b / 20
_FAST_TONE = 1 / 20
#: a timing spectrum is fast against the symbol rate with more than this share of its variance above :data:`_FAST_TONE` of it
_FAST_SHARE = 0.05


def _fast_source(source, f_b) -> bool:
    """Whether a timing source's jitter is fast against the symbol rate: more than :data:`_FAST_SHARE` of its spectrum's variance
    lies above f_b / 20 (the table read as both engines read one); one with no spectrum, a distribution drawn once per UI, is
    white."""
    spectrum = getattr(source, "spectrum", None)
    if spectrum is None:
        return True
    total = spectrum_variance(spectrum.f_hz, spectrum.psd)
    return total > 0 and spectrum_variance(spectrum.f_hz, spectrum.psd, _FAST_TONE * f_b) > _FAST_SHARE * total


def _edge_jitter_said(tx, f_b) -> str:
    """What a walk says of an edge-mode transmitter's jitter (:class:`EdgeJitterSlopeWarning`): empty in pulse mode, with no jitter,
    and with tones and timing spectra slow against the symbol rate only."""
    if tx is None or getattr(tx, "jitter_mode", None) != "edge":
        return ""
    fast = [name for name, on in (("RJ", float(tx.jitter_rj_ui) > 0), ("dual-Dirac jitter", float(tx.jitter_dd_ui) > 0),
                                  (f"timing sources with more than {_FAST_SHARE:.0%} of their variance above f_b / {round(1 / _FAST_TONE)}",
                                   any(_fast_source(src, f_b) for src in getattr(tx, "jitter_sources", ()))),
                                  (f"tones above f_b / {round(1 / _FAST_TONE)}",
                                   any(abs(t[1]) > _FAST_TONE * f_b for lv in tx.jitter_extra if isinstance(lv, PeriodicJitter) for t in lv.tones)))
            if on]
    if not fast:
        return ""
    return (f"{tx.name}: the statistical walk takes the jitter of a transmitter that moves its transitions (jitter_mode='edge': its "
            f"{', '.join(fast)}) by each symbol's slope term, which reads low for jitter fast against the symbol rate (0.55 to 0.80 of "
            "a time-domain run's jitter noise for white jitter on the links measured, the ratio the link's own): a time-domain run moves "
            "the transitions")


def _tx_jitter_not_on_a_pulse(tx, taken=False) -> list:
    """The transmitter's jitter that a pulse does not hold (its data-dependent jitter, the extra levels the moved pulses do not take):
    a time-domain run draws it, and a walk says so and raises :class:`~linkelf.core.noise.jitter.JitterNotTakenWarning`.
    ``taken``: its duty-cycle distortion and bounded jitter are taken by the moved pulses, so not
    said."""
    out = []
    if tx.ddj_ui:
        out.append(f"{tx.name}: data-dependent jitter is not on a pulse")
    untaken = [type(lv).__name__ for lv in tx.jitter_extra
               if not isinstance(lv, (PeriodicJitter, LaneSkew)) and not (taken and isinstance(lv, _MOVED))]    # tones are
    if untaken:                                                                            # (clock_jitter), and lanes (_lanes)
        out.append(f"{tx.name}: its extra jitter levels ({', '.join(untaken)}) are not on a pulse")
    return out


def _not_on_a_pulse(tx, taken=False) -> list:
    """What a transmitter holds that a pulse does not: a time-domain run shows these, and a walk says so. ``taken``: its duty-cycle
    distortion and bounded jitter are taken by the moved pulses, so not said."""
    return _tx_jitter_not_on_a_pulse(tx, taken) + (_dac_notes(tx) if tx.dac_on else [])


#: below this, UI, a walk takes no jitter at the sampling instants (a loop's hunting of 1e-10 UI on a noiseless link is none)
_NO_JITTER_UI = 1e-6


def _loop_jitter_left_out(cdr, bang_bang) -> str:
    """What a walk says, as a :class:`~linkelf.core.noise.jitter.JitterNotTakenWarning` only, of a clock recovery's own jitter where it
    takes no jitter at the sampling instants: the loop's own motion, which a time-domain run shows, is
    not in the result. Raised only, so the result's warnings, which recorded runs hold, are unchanged."""
    own = ("a bang-bang loop's dither about its lock, which the walk takes only where the loop linearized at its gain is stable"
           if bang_bang else "a Mueller-Muller loop's wander with the data it does not cancel, which no statistical path holds")
    return (f"{cdr.name}: the walk takes no jitter at the sampling instants, and the loop's own ({own}) is left out: a time-domain "
            "run's loop moves the instant (its model is the clock recovery step's)")


def _raise_jitter_not_taken(texts, stacklevel: int = 3) -> None:
    """Raise :class:`~linkelf.core.noise.jitter.JitterNotTakenWarning` for each text: jitter a user stated that this
    run leaves out, at the caller of the run. The run's result holds the same words in its warnings. Quiet inside a run a run makes
    of its own link (:func:`~linkelf.blocks.noise._noise_said_by_the_caller`), as a block's noise is."""
    if _SAID_BY_THE_CALLER.get():
        return
    for text in texts:
        _warnings.warn(text, JitterNotTakenWarning, stacklevel=stacklevel)


def _dac_input_peak_v(tx) -> float:
    """The largest magnitude the transmit DSP gives its DAC, before the DAC: the Tx FFE's taps at the levels that make its extremes
    (a 2D LUT that a walk takes is a linear FFE, its taps the same)."""
    lev = np.asarray(tx.mapper.levels_v, dtype=float)
    taps = np.asarray(tx.ffe_taps, dtype=float)
    y = (np.sum(np.where(taps >= 0, lev[-1], lev[0]) * taps), np.sum(np.where(taps >= 0, lev[0], lev[-1]) * taps))
    return float(np.max(np.abs(y)))


#: below this many distinct outputs of the transmit DSP a DAC's error is too few fixed values to be taken as a uniform noise: over
#: NRZ and PAM4 with 1 to 5 Tx FFE taps at 3 to 8 bits, the error's variance through a pulse is 0.89 to 1.12 of LSB^2 / 12 with 53
#: outputs (PAM4, three unequal taps), 0.94 to 1.12 with 299 (five), and 0.06 to 1.53 of it with 2 to 28 (NRZ; PAM4 with no Tx FFE,
#: or three taps whose side taps are equal, 28)
_DAC_FEW_OUTPUTS = 50


def _dac_outputs(tx, limit=100_000) -> int:
    """How many distinct values the transmit DSP gives its DAC: its levels through the Tx FFE's taps over every symbol window, or
    ``limit`` when the windows are more than that (they are then many)."""
    lev = np.asarray(tx.mapper.levels_v, dtype=float)
    taps = np.asarray(tx.ffe_taps, dtype=float)
    if lev.size ** taps.size > limit:
        return int(limit)
    y = np.zeros(1)
    for c in taps:
        y = (y[:, None] + c * lev[None, :]).ravel()
    return int(np.unique(np.round(y, 12)).size)


def _dac_notes(tx) -> list:
    """What a walk says of a transmitter's DAC: its quantization is taken as a noise, LSB^2 / 12 per symbol with the Tx
    noise (:func:`_tx_noise_rms_v`), and its steps as such are not on a pulse, which matters where the transmit DSP gives it few
    values (:data:`_DAC_FEW_OUTPUTS`); and, when the DSP's outputs reach past its full scale, that its clipping is not either. A part's
    level errors are taken as a noise beside it, by their variance over the levels, which is said too."""
    dac = tx.dac
    if dac.quantizer is None:                                    # lanes' gains and offsets alone: the lanes' own notes say them
        return []
    lsb = float(dac.quantizer.lsb_v)
    out = [f"{tx.name}: its DAC's quantization ({dac.n_bits:g} bits over +-{dac.full_scale_v:g} V, an LSB of {lsb:.4g} V) is taken as a "
           f"noise of LSB^2 / 12 per symbol, {lsb / np.sqrt(12):.4g} V RMS, with the Tx noise; the steps themselves are "
           "not on a pulse, and a time-domain run takes them"]
    n = _dac_outputs(tx)
    if n < _DAC_FEW_OUTPUTS:
        out.append(f"{tx.name}: its transmit DSP gives the DAC {n} values, so the DAC's error is a fixed one per value, not a noise: its "
                   "variance at the decision can be anywhere from 0 (each value on a step) to about 1.5 times LSB^2 / 12, and a "
                   "time-domain run gives it (the noise holds within about 12 % from some fifty values, 53 from PAM4 through three "
                   "unequal taps)")
    if dac.has_errors and dac.errors.inl_lsb:
        rows = np.asarray(dac.errors.inl_rows(2 ** int(dac.n_bits)))
        rms = float(np.sqrt(np.mean(np.var(rows, axis=1))))
        out.append(f"{tx.name}: its DAC's level errors ({rms:.3g} LSB RMS over the levels, {float(np.max(np.abs(rows))):.3g} at most) are "
                   "taken as a noise of that variance beside LSB^2 / 12: they are fixed errors of the levels, and their pattern, which "
                   "outputs meet which error, is not held; a time-domain run takes it")
    peak = _dac_input_peak_v(tx)
    if peak > float(dac.full_scale_v):
        out.append(f"{tx.name}: its DAC clips: the transmit DSP's outputs reach {peak:.4g} V, beyond its full scale of "
                   f"{dac.full_scale_v:g} V, and the clipping is not on a pulse (the walk takes the outputs unclipped); a time-domain run "
                   "takes it")
    return out


#: the levels of a receiver sampler's ``jitter_extra`` that a walk takes: tones (:func:`clock_jitter`), and the drifts its clock
#: recovery follows (:func:`clock_rotation`)
_TAKEN_AT_SAMPLER = (PeriodicJitter, FrequencyOffset, SpreadSpectrum)


def _sampler_not_on_a_pulse(sampler, taken=False) -> list:
    """What a receiver's sampler holds that a pulse does not: its extra jitter levels other than tones and drifts, as
    the transmitter's are said (:func:`_not_on_a_pulse`); a time-domain run shows these. ``taken``: its duty-cycle distortion and
    bounded jitter are taken by the moved pulses, so not said."""
    untaken = [type(lv).__name__ for lv in getattr(sampler, "jitter_extra", ())
               if not isinstance(lv, _TAKEN_AT_SAMPLER) and not (taken and isinstance(lv, _MOVED))]
    return [f"{sampler.name}: its extra jitter levels ({', '.join(untaken)}) are not on a pulse"] if untaken else []


#: the levels of a receiver sampler's ``jitter_extra`` that drift its clock, which only a clock recovery follows (:func:`clock_rotation`)
_DRIFTS = (FrequencyOffset, SpreadSpectrum)


def _drift_not_followed(sampler, cdr) -> list:
    """A receiver sampler's drifts on a link with no clock recovery: nothing follows them, so the walk samples at the
    sampler's own phase and they change nothing; said as :func:`_sampler_not_on_a_pulse` says what is not on a pulse. With a clock
    recovery, nothing is said: the loop follows them (:func:`clock_rotation`)."""
    if cdr is not None:
        return []
    drifts = [type(lv).__name__ for lv in getattr(sampler, "jitter_extra", ()) if isinstance(lv, _DRIFTS)]
    return [f"{sampler.name}: its extra jitter levels ({', '.join(drifts)}) are a drift that nothing follows (no clock recovery on the "
            "link): the walk samples at the sampler's own phase, and the drift changes nothing"] if drifts else []


#: what a block that waits for a loop holds in place of what the loop would send, by the flag it waits with
_WAITS = {"taps_input": ("taps", lambda b: f"the taps it holds, {tuple(round(float(t), 6) for t in np.atleast_1d(b.taps))}"),
          "setting_input": ("setting", lambda b: f"the setting it holds, index {getattr(b, 'index', None)}"),
          "gain_input": ("gain", lambda b: f"the gain it holds, {float(b.setting.gain_db):g} dB"),
          "timing_input": ("phase", lambda b: f"its own phase, phase_samples {float(b.phase_samples):g}")}


def _held_inputs(link, cdr) -> list:
    """A warning per block that waits for a loop's settings (``taps_input``, ``setting_input``, ``gain_input``, a sampler's
    ``timing_input``) with no loop on the link to send them: no adapter routed to it, or for a sampler no clock recovery.
    The walk takes what the block holds, as it does with any block; a time-domain run refuses the block without its loop."""
    out = []
    for n, b in link.blocks.items():
        if b.bypass:
            continue
        for flag, (what, held) in _WAITS.items():
            if not getattr(b, flag, False):
                continue
            looped = cdr is not None if flag == "timing_input" else any(r.target == n for r in link.routes)
            if not looped:
                out.append(f"{n}: it waits for a loop's {what} ({flag}=True), and no loop on the link sends it, so the walk takes "
                           f"{held(b)}; a time-domain run refuses it without the loop")
    return out


def _adapters_not_run(conf) -> list:
    """A warning per adapter of the link that is Fixed or Live: a walk runs no adapter, and takes what the blocks it
    drives hold, where a time-domain run settles a Fixed one at its start and steps a Live one as data arrives. A gain control that
    :func:`~linkelf.system.config.configure` settled (its gain on the VGA) and an Off adapter, which leaves its blocks as they are in
    both engines, are not named."""
    link, out = conf.link, []
    settled = getattr(conf, "settled", {}) or {}
    for n, a in link.adapters.items():
        mode = str(getattr(a, "mode", "off"))
        if mode == "off" or n in settled:
            continue
        targets = sorted({r.target for r in link.routes if r.source == n})
        drives = f"the {'blocks' if len(targets) > 1 else 'block'} it drives ({', '.join(targets)})" if targets else "the blocks"
        run = "settles it before the run" if mode == "fixed" else "steps it as the data arrives"
        out.append(f"{n}: a {type(a).__name__} ({mode}) is an adapter, which a walk does not run: the walk takes what {drives} "
                   f"hold, where a time-domain run {run}; set its result on the blocks for a walk to take it")
    return out


def _crosstalk_without_transmitter(paths, n_levels) -> list:
    """A warning per crosstalk path that holds no transmitter (no block that takes the symbols): the walk takes its
    response as one to a symbol of 1 V at the peak level, at the through path's levels; a time-domain run feeds a path's symbols to
    its first block, which takes none."""
    return [f"crosstalk path {p.name!r}: it holds no transmitter (no block that takes the symbols), so the walk takes its response "
            f"as one to symbols of 1 V at the peak level and the through path's {int(n_levels)} levels; put a PamTransmitter first on "
            "the path, which a time-domain run needs" for p in paths[1:] if transmitter(before_sampler(p)) is None]


#: a bang-bang loop's curve on its own decisions takes a window's decisions as independent of each other and of the
#: interference beyond the window, which holds while they err rarely: on the links up to 7.8e-3 at the lock by the walk's own PDF
#: (1.7e-2 counted in the time domain) it holds, and on its closed-eye link, 0.44 by the walk's PDF, it does not.
#: Above this error ratio at the lock the walk warns
_BB_SER_LIMIT = 2e-2

#: how far a bang-bang loop's phase reaches from its lock, in RMS of its jitter at the sampling instants, plus the dual-Dirac term: a
#: Gaussian wander passes 6 sigma about once in 1e9 independent looks, within a link's life. A rising zero of the curve within that
#: reach (past it the decisions' errors push the loop on) gets a warning. On the test links the nearest rising zero lies
#: 10.7 to 95 RMS from the lock where closed-loop runs hold; on the DFE link 3.97 RMS, where they run off to the sampler's limit,
#: and on its FFE and DFE link 4.29 RMS, where they held but their wander reached 0.39 UI, past the zero at 0.38
_BB_REACH_RMS = 6.0


def _bb_eye_notes(cdr, curve, ser, rj_ui, dd_ui, lock) -> list:
    """What a walk says of a bang-bang loop where its curve may not hold:
    its error ratio at the lock above :data:`_BB_SER_LIMIT`, and a rising zero of the curve (with the jitter at the sampling instants)
    within :data:`_BB_REACH_RMS` RMS of that jitter plus the dual-Dirac term from the lock ``lock`` (UI, the loop's phase axis).
    Nothing computed changes."""
    out = []
    own = getattr(curve, "decisions", "known") == "decision-directed"
    which = "on the loop's own decisions" if own else "on the decisions taken as right"
    if ser is not None and ser > _BB_SER_LIMIT:
        out.append(f"{cdr.name}: the walk's error ratio at the lock is {ser:.3g}, above {_BB_SER_LIMIT:g}, where the bang-bang curve "
                   f"{which} does not hold (it takes a window's decisions as independent of each other and of the interference beyond "
                   "it; on a link erring at 0.44 its lock was 0.14 UI from closed-loop runs'): the lock, the gain and the jitter here are "
                   "not the loop's, and whether it locks or runs off a time-domain run shows")
    if curve is None:
        return out
    lock = float(lock)
    reach = _BB_REACH_RMS * float(rj_ui) + float(dd_ui)
    t = lock + np.linspace(-1.0, 1.0, 2001)
    m = BB.bb_curve_at(curve, t, rj_ui=rj_ui, dd_ui=dd_ui)[0]
    rising = [float(t[i] - m[i] * (t[i + 1] - t[i]) / (m[i + 1] - m[i])) for i in np.flatnonzero((m[:-1] < 0) & (m[1:] >= 0))]
    near = [z for z in rising if abs(z - lock) <= reach]
    if near:
        z = min(near, key=lambda z: abs(z - lock))
        out.append(f"{cdr.name}: the bang-bang curve {which} turns back at {z:+.3f} UI, {abs(z - lock):.3f} UI from the lock "
                   f"({lock:+.3f} UI), within the loop's reach ({_BB_REACH_RMS:g} times its {rj_ui:.4g} UI RMS plus {dd_ui:.4g} UI): "
                   "past it the decisions' errors push the loop on, so it may slip or run to the sampler's limit, which only a "
                   "time-domain run shows")
    return out


def _kernel_jitter(tx, sampler, rxffe, walked0, eq0, advances, cursor, m, residual, lv, n_levels, bin_v, f_b, par, q, loop, rj_ui,
                   dd_ui, path, operating, mm_clock, clock_phases=()):
    """The through path's jitter through each clock's own kernel (:mod:`~linkelf.engines.statistical._jitter_kernels`): the transmitter's (by its mode and point) and the sampler's (each Rx FFE tap's sample by its own offset), what a
    loop leaves of each and what it adds of its own; a clock path's phases (``clock_phases``, :func:`_clock_phases`), each Rx FFE
    tap's sample by its own UI's phase."""
    ir, pulse, _ = walked0
    one_ui = R.boxcar_pulse(ir, m)
    for move in advances:
        one_ui = move(one_ui)
    one_ui_eq = (one_ui if rxffe is None else rxffe.on_pulse(one_ui, m, getattr(sampler, "interp", "cubic")) if isinstance(rxffe, LN.Taps)
                 else CD.ffe_on_pulse(rxffe.taps, rxffe.cursor, m, one_ui, circular=q.circular_ffe))
    weight, left = None, 1.0
    if loop is not None:
        def weight(f):
            return np.abs(1 - CDR.jitter_transfer(f, f_b, loop.kp, loop.ki, loop.update_ui, loop.latency_ui,
                                                   loop.decision_delay_ui)) ** 2
        left = tracked_rj_ui(1.0, f_b, loop) ** 2
    spectra = {key: tuple(_in_band(src, blk) for src in getattr(blk, "jitter_sources", ()) if getattr(src, "spectrum", None) is not None)
               for key, blk in (("tx", tx), ("sampler", sampler)) if blk is not None}
    base = R.phase_samples(residual, cursor % m, m, skip_edge_uis=q.phase_skip_edge_uis)
    levels = P.pam_levels(n_levels) if lv is None else np.asarray(lv, dtype=float)
    return JK.kernel_jitter(tx=tx, sampler=sampler, rxffe=rxffe, pulse=np.asarray(pulse, dtype=float), one_ui_eq=one_ui_eq,
                            eq=np.asarray(eq0, dtype=float), cursor=cursor, m=m, base=np.asarray(base, dtype=float), levels=levels,
                            bin_v=bin_v, f_b=f_b, symbol_power=float(par.signal.sigma_x) ** 2,
                            interp=getattr(sampler, "interp", "cubic"), weight=weight, white_left=left, rj_total=rj_ui,
                            dd_total=dd_ui, tones_left=_tones_left(path, operating, mm_clock, f_b), homes=_tone_homes(path),
                            spectra=spectra, drop_small_cursors=q.drop_small_cursors, clock_phases=clock_phases)


def _kernel_rj(kj, h_j, par) -> float:
    """The random jitter, UI, that the annexes' slope term would turn into the kernels' RMS: for the physical placement's spectra,
    whose shape stays the slope's (its total the kernels')."""
    norm = float(par.signal.sigma_x) * float(np.linalg.norm(h_j))
    return float(kj.sigma_v) / norm if norm else 0.0


def _sheet_noise(par) -> bool:
    return par.noise.eta_0_v2_per_ghz is not None


def _channel(path):
    return next((s.block for s in before_sampler(path) if hasattr(s.block, "rx_filter")), None)


def _at_slicer(par, thru, f_b, A_s, h_j, rj_ui, q, *, extra=0.0) -> Rec:
    """The noise of Eqs. (93A-30) and (93A-35) (a sheet's, given by its entries), or a link's sources, at the slicer."""
    ns = Rec()
    M = int(par.signal.samples_per_ui)
    channel = _channel(thru.path)
    if _sheet_noise(par):
        f = fvec(channel.response.f_hz)
        H = chain.rx_filters(par, f) * rational_response(before_sampler(thru.path), f)      # the noise crosses H_r whether or not the pulse does
        if thru.rxffe is not None:
            H = H * CD._rxffe_response(thru.rxffe.taps, par, f)
        shape = np.sinc(np.sqrt(2) * (f - 1e9) / 1e9) ** 2 if truth(par.noise.use_eta0_psd) else np.ones(f.size)
        f_out = SN.noise_band_beyond_hz(par, f)
        if thru.rxffe is None and f_out.size and not q.sigma_n_file_grid:       # Eq. (93A-35) past the file's grid
            f = np.concatenate([f, f_out])
            H = np.concatenate([H, chain.rx_filters(par, f_out) * rational_response(before_sampler(thru.path), f_out)])
            shape = np.concatenate([shape, SN.eta0_density_shape(par, f_out)])
        if q.eta0_shape_squared:
            shape = np.square(shape)
        ns.sigma_N = float(NB.rx_noise_rms_v(f, par.noise.eta_0_v2_per_ghz / 1e9, H, psd_shape=shape))
        swing = (par.signal.n_levels - 1) * A_s / par.signal.rlm
        if truth(par.tx.snr_with_c0):
            swing = swing / vec(thru.tx.ffe_taps)[main_tap(thru.tx)]
        ns.sigma_TX = swing * 10 ** (-par.run.snr_tx_db / 20)
    else:
        n_f = 4 * M * int(par.ffe.noise_ui) // 2 + 1
        f = np.arange(n_f) * f_b / int(par.ffe.noise_ui) / 2
        psd, slicer = carried_psd(thru.path, f)
        ns.sigma_N = float(np.sqrt(np.trapezoid(psd, f) + slicer + extra))
        rms = _tx_noise_rms_v(thru.tx)                      # with a DAC's quantization noise
        ns.sigma_TX = 0.0
        if rms:
            per_unit = thru.tx_pulse[thru.cursor % M::M] / thru.tx.amplitude_v
            ns.sigma_TX = rms * float(np.linalg.norm(per_unit))
        taps_j = tap_jitter_rms_v(thru.tx, thru.tx_pulse, thru.cursor % M, M)      # a driver's FFE's own tap jitter
        if taps_j:
            ns.sigma_TX = float(np.hypot(ns.sigma_TX, taps_j))
    ns.sigma_rjit = SLN.psd_rms_v(JV.jitter_to_voltage_psd(h_j, rj_ui, par.signal.sigma_x ** 2, f_b), f_b / h_j.size)
    ns.sigma_G = np.linalg.norm([ns.sigma_rjit, ns.sigma_N, ns.sigma_TX])
    return ns


def spectra_at_rxffe_input(par, *, S_rn, S_in, S_xn, S_tn, S_jn, S_rj_jn) -> Rec:
    """The noise spectra of Annex 178A at the input of the Rx FFE, each with its RMS value, in the form of the engine's record of a
    candidate (``PSD_results``): what the final quantizer's step reads.

    IEEE P802.3dj D3.3 (a draft) defines the sources' densities in 178A.1.7 at the quantizer's output, the input of the receiver's
    discrete-time equalizer: S_rn (178A.1.7.1), S_xn (178A.1.7.2), S_tn (178A.1.7.3), S_jn with its random part (178A.1.7.4) and
    S_in (178A.1.7.5). Equation (178A-44) integrates the receiver, transmitter and injected
    noise and the random jitter's part of S_jn there for sigma_gn, the Gaussian part of the noise at the input of the equalizer that
    sets the quantization step of 178A.1.9.3 (Equation (178A-43));
    :func:`~linkelf.engines.statistical.noise.input_noise_pdf` reads these RMS values. A spectrum given as 0 (no such source) has an
    RMS of 0.

    Parameters
    ----------
    par : Parameters
        ``par.ffe.noise_ui`` and the symbol rate set the grid's step.
    S_rn, S_in, S_xn, S_tn, S_jn, S_rj_jn : array_like or 0
        Two-sided densities at the UI rate, on the grid of :func:`~linkelf.engines.statistical.noise.psd_rx_sources`, in V^2/Hz.

    Returns
    -------
    Rec
        The six spectra and ``S_rn_rms``, ``S_in_rms``, ``S_xn_rms``, ``S_tn_rms``, ``S_jn_rms``, ``S_rj_rms``.

    Examples
    --------
    >>> import numpy as np
    >>> from linkelf.core.parameters import Parameters
    >>> par = Parameters()
    >>> par.signal.f_baud_hz, par.ffe.noise_ui = 1e9, 4
    >>> r = spectra_at_rxffe_input(par, S_rn=np.full(4, 1e-11), S_in=0, S_xn=0, S_tn=0, S_jn=0, S_rj_jn=0)
    >>> round(float(r.S_rn_rms), 12), r.S_in_rms
    (0.1, 0.0)
    """
    delta_f = par.signal.f_baud_hz / par.ffe.noise_ui                  # the step of the noise grid (noise._grid_sizes)
    given = dict(S_rn=S_rn, S_in=S_in, S_xn=S_xn, S_tn=S_tn, S_jn=S_jn, S_rj_jn=S_rj_jn)
    r = Rec(given)
    for name, s in given.items():
        rms = "S_rj_rms" if name == "S_rj_jn" else name + "_rms"
        r[rms] = SLN.psd_rms_v(s, delta_f) if np.size(s) > 1 else 0.0
    return r


def _physical(par, thru, chans, sbr, f_b, rj_ui, dd_ui, power, injected=None) -> tuple[Rec, Rec]:
    """The noise of Annex 178A: spectra at the UI rate, carried through the Rx FFE's response by the engine's own procedure.

    Returns the spectra at the Rx FFE's input (:func:`spectra_at_rxffe_input`, what the final quantizer's step reads, 178A.1.9.3)
    and after it, with the residual ISI (the final figures). ``injected``: the injected noise's spectrum at the Rx FFE's input,
    carried through it with the receiver's noise."""
    num_ui, M, delta_f, fv = SN._grid(par)
    cursor = thru.cursor
    if _sheet_noise(par):
        H_ctf = rational_response(before_sampler(thru.path), fv)
        H_rx = SN.rx_noise_filter(par, fv, butterworth_only=quirks(par).srn_butterworth_only)      # the search's H_r
        S_rn = SLN.fold_to_ui_rate(SLN.rx_noise_psd(par.noise.eta_0_v2_per_ghz / 1e9, H_ctf, H_rx), num_ui, M)
        S_tn = SLN.tx_noise_psd(thru.tx_pulse, cursor % M, M, num_ui, par.run.snr_tx_db, f_b, symbol_power=power ** par.tx.snr_tx_on_signal)
    else:
        S_rn = receiver_spectrum(thru.path, num_ui, M, f_b)
        S_tn = tx_spectrum(thru.tx, thru.tx_pulse, cursor % M, num_ui, M, f_b, rms_v=_tx_noise_rms_v(thru.tx))     # a DAC's too
        S_tn = S_tn + tap_jitter_spectrum(thru.tx, thru.tx_pulse, cursor % M, num_ui, M, f_b)       # a driver's tap jitter
    S_xn = 0
    for ch in chans[1:]:
        S_xn = SLN.xtalk_psd(ch.pulse_response_w_CFT_TXFFE_noRxFFE, M, num_ui, power, f_b).psd_v2_per_hz + S_xn
    span = int(par.dfe.n_taps) if truth(par.noise.limit_jitter_to_dfe_span) else None
    h_j = JV.jitter_response(thru.pulse, cursor, M, num_ui, dfe_span_ui=span)
    S_jn, S_rj = JV.jitter_to_voltage_psd(h_j, [np.hypot(dd_ui, rj_ui), rj_ui], power, f_b)
    S_in = 0.0 if injected is None else injected
    at_input = spectra_at_rxffe_input(par, S_rn=S_rn, S_in=S_in, S_xn=S_xn, S_tn=S_tn, S_jn=S_jn, S_rj_jn=S_rj)
    taps = thru.rxffe.taps
    r = SN.psd_through_rxffe(Rec(w=taps, S_rn=S_rn, S_in=S_in), None, None, taps, par, chans, receiver_only=True)
    r.update(S_xn=S_xn, S_tn=S_tn, S_jn=S_jn, S_rj_jn=S_rj)
    return at_input, SN.psd_through_rxffe(r, sbr, cursor + 1, taps, par, chans)


class _Thru(NamedTuple):
    path: Path
    tx: object
    pulse: np.ndarray
    tx_pulse: np.ndarray
    cursor: int
    rxffe: object


def _phase_of(pulse, m, num_ui, power, f_b) -> int:
    return int(SLN.xtalk_psd(pulse, m, num_ui, power, f_b).phase)


def by_sides(link) -> bool:
    """Whether a walk reads a link's figure side by side: its transmitter's levels are not equally spaced, or its slicer's
    thresholds are set.

    Examples
    --------
    >>> from linkelf.blocks import DecisionFeedback, Link, PamTransmitter, Sampler
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> plain = Link.chain(PamTransmitter("tx", tb), Sampler("smp", tb, phase_samples=4), DecisionFeedback("dfe", np.array([-1.0, -0.3, 0.3, 1.0]), tb))
    >>> by_sides(plain), by_sides(plain.with_settings({"tx.levels": (-1.0, -0.3, 0.3, 1.0)}))
    (False, True)
    """
    path = path_stages(link, curves="any")[0]
    tx = transmitter(before_sampler(path))
    dfe = next((s.block for s in after_sampler(path) if isinstance(s.stage, Decision) and s.stage.acts == "slice"
                and hasattr(s.block, "levels_v")), None)
    return bool((tx is not None and hasattr(tx, "equal_levels") and not tx.equal_levels)
                or (dfe is not None and getattr(dfe, "thresholds_v", None) is not None))


def slicer_ratios(conf) -> frozenset:
    """The error ratios a run of a configured link gives among its values, known before it runs: those of a level table or set
    thresholds; on equally spaced levels, those of a link with no clock recovery and no jitter on its clocks, which cost nothing
    beside the walk (with jitter, read :class:`WalkResult`'s ``ser`` and ``ber``, or
    :func:`~linkelf.system.link_analysis.walk_ber`); none on a sheet's link with neither, none on one that ends in a sequence
    detector; and ``"ber"`` only where the number of levels is a power of two."""
    link = conf.link
    path = path_stages(link, curves="any")[0]
    jitter = ("jitter_rj_ui", "jitter_dd_ui", "jitter_extra", "jitter_sources", "timing_input")
    if not by_sides(link) and any(getattr(b, k, None) for b in link.blocks.values() for k in jitter):
        return frozenset()
    if any(isinstance(s.stage, Decision) and s.stage.acts != "slice" and hasattr(s.block, "depth") for s in after_sampler(path)):
        return frozenset()
    if getattr(conf, "reference_options", None) and not by_sides(link):
        return frozenset()
    L = int(getattr(transmitter(before_sampler(path)), "n_levels", 0) or 0)
    return frozenset(("ser",) if L & (L - 1) else ("ser", "ber")) if L >= 2 else frozenset()


def stated_xt_phases(paths, transmitters, cursor, m) -> tuple:
    """Each crosstalk path's sampling phase as its blocks state it: the phase of the path's pulse that a time-domain run
    samples at the through path's instant, ``cursor`` on its walked pulse. A walked pulse counts from its transmitter's start, less
    its FFE's main tap and its hold's delay, which a run has (:func:`~linkelf.blocks.paths.sampling_sample`), and leaves a
    crosstalk path's delay blocks out (:class:`~linkelf.blocks.linear.SampleDelay`), which a run has too; so the path's sample at the
    instant is ``cursor`` plus the through transmitter's main tap and hold delay, less the path's own and its delays, and its phase
    that modulo M (whole UIs move no phase of independent symbols). A path with no delay block states none: None, and the walk takes
    its worst phase, as Annex 93A takes every path's (IEEE Std 802.3-2022 93A.1.6 g) and 93A.1.7.3: the phase index that maximizes
    the path's variance, Equation (93A-33)).

    Parameters
    ----------
    paths : sequence of Path
        The link's paths, the through path first (:func:`~linkelf.blocks.paths.path_stages`).
    transmitters : sequence
        Each path's transmitter, in the same order (None for a path with none).
    cursor : int
        The through path's sampling instant on its walked pulse.
    m : int
        Samples per UI.

    Returns
    -------
    tuple
        One phase (int, 0 to M - 1) or None per crosstalk path.

    Examples
    --------
    >>> from linkelf.blocks import ConvolutionFIR, DecisionFeedback, Link, PamTransmitter, SampleDelay, Sampler
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> link = Link.chain(PamTransmitter("tx", tb, n_levels=2, jitter_rj_ui=0.01), Sampler("smp", tb, phase_samples=13),
    ...                   DecisionFeedback("dfe", np.array([-1.0, 1.0]), tb))
    >>> link = link.add_aggressor("fext", [PamTransmitter("tx_a", tb, n_levels=2), SampleDelay("d", 3, tb), ConvolutionFIR("xt", np.ones(1), tb)],
    ...                           "smp", "fext")
    >>> paths = path_stages(link)
    >>> stated_xt_phases(paths, [link.blocks["tx"], link.blocks["tx_a"]], 9, 8)      # 9 + 4 - 4 (the two holds' delays) - 3
    (6,)
    """
    from linkelf.blocks.linear import SampleDelay

    victim = transmitters[0]
    out = []
    for path, tx in zip(paths[1:], transmitters[1:]):
        delays = {id(s.block): s.block for s in path.steps if isinstance(s.block, SampleDelay) and not s.block.bypass}
        if not delays:
            out.append(None)
            continue
        k = (int(cursor) + (main_tap(victim) - main_tap(tx)) * int(m) + int(getattr(victim, "delay_samples", 0))
             - int(getattr(tx, "delay_samples", 0)) - sum(int(d.n) for d in delays.values()))
        out.append(int(k % int(m)))
    return tuple(out)


def _table(tx):
    """A transmitter's level table when it is not equally spaced, for the PDFs over its levels; None otherwise."""
    return None if tx is None or tx.equal_levels else tx.level_table


def _by_sides(pdf, main, table, n_levels, dfe, der, bin_centre=False):
    """The levels at the decision, the thresholds, each side's margin and the error ratios, on an axis where the levels
    rise; the levels and thresholds go back on the decision device's own (the receiver corrected a link that inverts against it before, so they fall only where the device's levels do). Each side's reach is read as A_ni is (``bin_centre``: the run's
    switch ``ani_bin_centre``)."""
    levels = main * (np.linspace(-1.0, 1.0, n_levels) if table is None else np.asarray(table, dtype=float))
    sign = 1.0 if levels[-1] >= levels[0] else -1.0
    given = None if dfe is None else getattr(dfe, "thresholds_v", None)
    up = sign * levels
    thresholds = np.sort(sign * np.asarray(given, dtype=float)) if given is not None else (up[1:] + up[:-1]) / 2
    margins = PT.shared_pdf_margins(pdf, up, thresholds, der, bin_centre=bin_centre)
    errors = PT.shared_pdf_errors(pdf, up, thresholds)
    return levels, np.sort(sign * thresholds), margins, errors


def walk(conf, *, par: Parameters | None = None, placement: str = "slicer", der_target: float = 1e-4, bin_v: float = 1e-5,
         pass_threshold_db: float = 0.0, length: int | None = None, xt_phases=None, calibration_sigma_v: float = 0.0,
         injected_psd=None, clock=None, crosstalk_phase: str = "worst", span_ui=None) -> WalkResult:
    """A configured link at the settings its blocks hold, through their stages: see the module notes.

    Parameters
    ----------
    conf : ConfiguredLink
    par : Parameters, optional
        A sheet's parameters (:func:`~linkelf.system.lower.lower`): what the procedures read that no block holds, and the noise of
        its entries. Default: :func:`walk_parameters` and the sources on the link's blocks.
    placement : {"slicer", "physical"}, default "slicer"
        Which annex's definitions of the noise (:mod:`linkelf.core.methods`). ``"physical"`` needs an Rx FFE.
    der_target, bin_v, pass_threshold_db
        As :func:`walk_parameters`, with no ``par``.
    length : int, optional
        The pulses' length in samples, when another run's are to be compared. Default: the longest path's.
    xt_phases : sequence of int, optional
        A crosstalk path's sampling phases, 0-based. Default: as ``crosstalk_phase`` reads them.
    calibration_sigma_v : float, default 0
        A receiver calibration's noise at the decision, which a link does not hold as a path.
    injected_psd : array_like, optional
        With ``"physical"``, the injected noise of a receiver calibration as a spectrum at the UI rate at the Rx FFE's input (S_in of
        IEEE P802.3dj D3.3 178A.1.7.5, a draft), which the walk carries through the Rx FFE with the receiver's noise.
    clock : optional
        A bang-bang clock recovery's lock point and gain, measured on the link (the time-domain measurement's
        :class:`~linkelf.engines.timedomain.s_curve.SCurve`), computed (:class:`~linkelf.core.analysis.bb_detector.BbSCurve`), or
        ``(lock_ui, gain)``, a pair or a mapping with those keys: used in place of the walked pulse's curve and its fixed point.
        Default: computed.
    crosstalk_phase : {"worst", "stated"}, default "worst"
        Where each crosstalk path is read. ``"worst"``: at its phase of largest variance, each path on its
        own, as Annex 93A takes every path (IEEE Std 802.3-2022 93A.1.6 g) and 93A.1.7.3), whatever delay it holds. ``"stated"``: a path
        that holds a delay block where the delay puts it, as a time-domain run samples it (:func:`stated_xt_phases`), its worst where it
        holds none; a walk given a sheet's parameters reads every path at its worst either way, the figure the annex defines. Given
        ``xt_phases`` are read as given.
    span_ui : float, "link" or "firs", optional
        The span each path's pulse is formed over, in UI from its transmitter's start (the module notes, "The
        pulse's span"). Default None: found from the link (``"link"``), the shortest span, not below its FIRs' own, past which the
        response adds to at most :data:`~linkelf.blocks.paths.PULSE_TOLERANCE` of the pulse's peak
        (:func:`~linkelf.blocks.paths.path_pulse`); on a sheet's link (a walk given a sheet's parameters, or a link a whole sheet
        configured), the FIRs' own span (``"firs"``), as its sheet's run cuts its responses. A number: that many UI, on every path.
        ``"link"`` and ``"firs"`` ask for either on any link; ``"firs"``, at least 64 UI, is the cut a sheet's link keeps. The
        result's ``spans`` say what was used and what it leaves out, and the warnings name a span given, or one cut at the limit,
        that leaves out more than the tolerance.

    Returns
    -------
    WalkResult
        On a link that precodes, that of the link with its precoders and decoders off, with :func:`precoding_warning` first in its
        warnings.

    Raises
    ------
    TypeError
        A link that is not configured.
    NotImplementedError
        A transfer curve, a clock recovery detector with no S-curve from a pulse, a bang-bang clock recovery on a sheet's noise
        (defined at the slicer, not at the edge sample), a given ``clock`` with a Mueller-Muller detector, a sequence detector whose
        target is not one tap, on a link whose transmitter holds a level table, or whose tap at the walked instant is outside 0 to 1
        (the figure of 178A.1.10 is not built there), a block ahead of the transmitter (a precoder too: give it to the
        transmitter), a transmitter on any path that is not a :class:`~linkelf.blocks.transmitter.PamTransmitter` (a
        :class:`~linkelf.blocks.analog.TxDriver` that takes the symbols: the message names the PamTransmitter to put first and the
        driver behind it), a second block of a kind it reads one of (:func:`second_blocks`: a transmitter or a sampler on a path, an Rx
        FFE or a slicer after the sampler, a clock recovery), naming both, or a clock recovery's majority vote with an
        edge comparator's offset (``vote`` with ``edge_offset_v``), with or without a given
        ``clock``, or a slicer with its comparators' offsets or a minimum overdrive (``DecisionFeedback.comparators``),
        before any warning: run such a link in the time domain.
    ValueError
        A link with no sampler, ``"physical"`` with no Rx FFE, a path with no transmitter, a given ``clock`` on a link with no
        clock recovery, a sequence detector (or a sheet's MLSE) with any ``placement`` but ``"physical"``, a sequence detector with a
        sheet's parameters that set no MLSE, a clock recovery whose ``decision_delay_ui`` is given and is not the delay the wiring
        gives (the Rx FFE's cursor, and a sequence detector's depth; as every engine refuses it), a Mueller-Muller
        detector whose S-curve on the slicer's input has no falling zero within half a UI of the sampler's phase, a
        ``crosstalk_phase`` that is neither of its two, or a ``span_ui`` that is not above 0 or a text other than ``"link"`` and
        ``"firs"``.

    Warns
    -----
    ClockModelWarning
        The link's clock recovery holds settings its model at the lock leaves out
        (:meth:`~linkelf.blocks.clock.base.ClockRecovery.lock_model_omits`: a digital loop's ``freq_lsb_ppm``, ``freq_bits`` or
        ``phase_frac_bits``, with a frequency register a step does not take to its range said with its mean step and its time to
        the range, and a ``freeze_ui``): the walk takes the registers as unbounded and exact and the loop as tracking throughout.
        Once per walk, naming the block and the settings, the same words in the result's ``warnings``. Also, once, a given
        ``clock`` (a lock point and gain) with an edge comparator's offset (``edge_offset_v``): with no curve the detector's own
        noise is taken as its whole transition density's, high.
    EdgeJitterSlopeWarning
        The link's transmitter moves its transitions (``jitter_mode="edge"``) and holds jitter fast against the symbol rate (RJ, a
        dual-Dirac, a tone above f_b / 20, a timing source with more than 5 % of its variance above f_b / 20): the walk takes it
        by each symbol's slope term, which reads low there (the module notes, "A transmitter's jitter"). Once per walk, naming the
        block, the same words in the result's ``warnings``; not on a walk of a sheet's parameters. A crosstalk path's edge-mode
        transmitter with such jitter is named the same way.
    BlockNoiseNotTakenWarning
        A block on the link's paths holds sources in its ``noise`` that it declares on none of its stages (a
        :class:`~linkelf.blocks.analog.TxDriver`'s ``noise``, a filter's, a network piece's; a
        :class:`~linkelf.blocks.analog.Ctle` declares its own), or a clock recovery holds any:
        the walk weighs that noise nowhere, so it is not in the result
        (:class:`~linkelf.blocks.noise.BlockNoiseNotTakenWarning`). Once per block, naming it; the same text is in
        the result's ``warnings``. No value changes.
    JitterNotTakenWarning
        Stated jitter the walk leaves out (:class:`~linkelf.core.noise.jitter.JitterNotTakenWarning`): a transmitter's
        data-dependent jitter, or its duty-cycle distortion and bounded jitter where its hold moves no symbol's pulse alone; a
        sampler's extra levels the moved pulses do not take; a sampler's drift with no clock recovery; a timing source with no
        spectrum; a crosstalk path's transmitter's drift or data-dependent jitter; with a clock recovery and no jitter taken at the
        sampling instants, the loop's own; a profile's ``sigma_RJ`` and ``A_DD`` (a sheet's transmitter jitter) on no block, on a
        walk with no sheet's parameters. Each text but the last two is in the result's ``warnings`` as before; those two are raised
        only. Nothing is refused and no value changes.
    UntrackedJitterWarning
        The link has no clock recovery and its transmitter, or a crosstalk path's, states jitter: it reaches the decision untracked,
        its slow part counted in full (:class:`~linkelf.core.noise.jitter.UntrackedJitterWarning`). Once per
        transmitter, naming it and its inputs; raised only, the result's ``warnings`` as before. Not on a walk of a sheet's
        parameters, nor for a sheet's figure the transmitter holds, nor inside a compliance builder's own runs, whose transmitter
        states the clause's stress, already tracked. A clock recovery on the link tracks it, its stated mode through its
        design's transfer alone. No value changes.
    """
    if not hasattr(conf, "link"):
        raise TypeError("a link is walked configured: configure(link) first")
    if crosstalk_phase not in ("worst", "stated"):
        raise ValueError(f'crosstalk_phase is "worst" or "stated", not {crosstalk_phase!r}')
    precoded = precoding_stages(conf.link)                                    # taken as off
    link = precoding_off(conf.link).with_sections(rules=conf.engine.section_rules)    # as the time-domain engine builds them
    link = _clock_path_on_sampler(link)                       # a clock recovery's clock path as its sampler's jitter
    link, rx_lanes = _receiver_lanes(link)                  # the receiver's interleaved lanes, where any differ
    paths = path_stages(link)
    sheet = par is not None
    stated = crosstalk_phase == "stated" and not sheet and xt_phases is None     # a delay's phase, as asked
    sampler, after, rxffe, dfe, tx = _through(paths, link, sheet)          # with what it refuses there
    par = walk_parameters(conf, der_target=der_target, bin_v=bin_v, pass_threshold_db=pass_threshold_db) if par is None else par.copy()
    detector = dfe if dfe is not None and _detects_sequences(dfe) else None       # a sequence detector
    if detector is not None and not truth(par.rx.mlse):
        raise ValueError(f"{detector.name}: the link's slicer is a sequence detector, and the sheet's parameters set no MLSE (OP.MLSE, "
                         "178A.1.10): walk it with a sheet that sets it, or put a DFE in its place")
    if truth(par.rx.mlse):
        _sequence_placement(detector.name if detector is not None else "MLSE", placement)
    q = quirks(par)
    M, L = int(par.signal.samples_per_ui), int(par.signal.n_levels)
    f_b = 1 / par.signal.ui_s
    power = P.pam_power(L)
    table = None if sheet else _table(tx)
    by_sides = table is not None or (not sheet and dfe is not None and getattr(dfe, "thresholds_v", None) is not None)
    if table is not None:
        power = float(np.mean(table ** 2))
    lead = 0 if sheet else lead_of(tx, rxffe, M)
    lead += 0 if sheet else LN.skew_lead_ui(tx, rx_lanes, M) * M            # a symbol launched early or a sample taken late: the next one's
    # the pulses' span: the link's own, or as given; a sheet's link keeps its FIRs' span, as its sheet's run cuts
    # its responses, so a walk of it stays what its sheet's run is checked against
    sheet_link = sheet or bool(getattr(conf, "reference_options", None))
    span = span_ui if span_ui is not None else ("firs" if sheet_link else None)
    formed = [_pulse(p, f_b, M, q, None, lead, span) if i else None for i, p in enumerate(paths)]
    if length is None:                                       # the through path at least as long as the longest path
        formed[0] = _pulse(paths[0], f_b, M, q, None, lead, span)
        length = max(f[1].size for f in formed)
    if formed[0] is None or formed[0][1].size < length:
        formed[0] = _pulse(paths[0], f_b, M, q, length, lead, span)
    # what each span leaves out is measured where the walk decides: at the sampler's own instant (a crosstalk path
    # at its worst phase), through the Rx FFE, over the main cursor there. The span the link asks for leaves at most the tolerance
    # so measured: a path's own span, found against its pulse's peak before the FFE, is lengthened where the main cursor is
    # smaller or the FFE's taps after its cursor put the response later; a span found and the same span given are the same pulse
    at = int(sampling_instant(sampler, formed[0][2], lead)[0])
    main_at = float(np.max(np.abs(_through_ffe(formed[0][3], formed[0][1], rxffe, M)[at % M:: M])))
    if span in (None, "link") and main_at:
        def longer(path, size):                              # the pulse over a span of the walk's finding: the link's own still
            ir_, pulse_, tx_, span_ = _pulse(path, f_b, M, q, None, lead, (size - lead) / M)
            return ir_, pulse_, tx_, span_._replace(rule="link")

        need = [_span_with_ffe(f[3], f[1], rxffe, M, at if i == 0 else None, main_at) for i, f in enumerate(formed)]
        formed = [f if n <= f[1].size else longer(p, n) for p, f, n in zip(paths, formed, need)]
        length = max(f[1].size for f in formed)
        if formed[0][1].size < length:
            formed[0] = _pulse(paths[0], f_b, M, q, length, lead, span)
    walked, spans = [f[:3] for f in formed], [f[3] for f in formed]
    reported = {p.name: _span_at_decision(sp, w[1], rxffe, M, at if i == 0 else None, main_at)
                for i, (p, w, sp) in enumerate(zip(paths, walked, spans))}
    # the FIRs' own span says nothing of what it leaves out, unless a response as large as the pulse itself lies past it (a delay
    # longer than the span, which folds back into it): read on the path's own measure, the pulse formed being no pulse to read
    folded = [x for x in (_span_said(p.name, sp) for p, sp in zip(paths, spans) if sp.rule == "firs") if x]
    ir, pulse, tx = walked[0]
    cursor, fraction = sampling_instant(sampler, tx, lead)
    cdr = _clock(link)
    if cdr is not None and cdr.decision_delay_ui is None:            # its decisions' delay, from the wiring
        cdr = dataclasses.replace(cdr, decision_delay_ui=_decisions_delay(link, sampler, dfe, cdr))
    advances = []                                          # what moves the through pulse to the instant, for its one-UI pulse too
    if fraction and cdr is None and not q.ts_on_grid:        # the instant between grid samples: as the search reads it
        pulse = CD.fractional_advance(pulse, fraction)
        walked[0] = (ir, pulse, tx)
        advances.append(lambda x, f=fraction: CD.fractional_advance(x, f))
    else:
        fraction = 0.0
    warnings = [precoding_warning(precoded)] if precoded else []
    # the receiver reads the polarity at its decision device's input and corrects it where it is against the device's levels:
    # every walked pulse negated, as the DSP reads the signal from the sampler's output on
    falls = _levels_fall(dfe)
    polarity = _polarity_reading(pulse, rxffe, M, q, cursor if cdr is None else None)
    corrected = polarity is not None and (polarity[0] < 0) != falls
    if corrected:
        walked = [(-w[0], -w[1], w[2]) for w in walked]
        ir, pulse, tx = walked[0]
        warnings.append(_polarity_said(dfe, sampler, polarity, falls))
    # interleaved lanes that differ: the walk above and below is the mean link's, and each phase of the lanes is walked after it
    # (the notes of _lanes)
    lanes = LN.lane_plan(rx_lanes, LN.transmitter_lanes(tx, R.boxcar_pulse(ir, M), pulse, lead, M))
    if lanes is not None:
        refused = ("a sheet's parameters" if sheet_link else "a figure by sides (a level table or set thresholds)" if by_sides
                   else "a sequence detector" if detector is not None or truth(par.rx.mlse)
                   else f"a clock path of {len(_clock_phases(cdr))} phases" if _clock_phases(cdr) else "")
        if refused:
            raise NotImplementedError(f"interleaved lanes with offsets, gains, timing skews or bandwidths of their own are not walked "
                                      f"with {refused}: run the link in the time domain")
        before_lanes = [w[1] for w in walked]
        reading = getattr(sampler, "interp", "cubic")
        walked = [(w[0], LN.mean_pulse(lanes, w[1], M, f_b, reading, through=i == 0), w[2]) for i, w in enumerate(walked)]
        pulse = walked[0][1]
        warnings.extend(LN.lane_notes(lanes, cdr, sampler))
    # a transmitter's and a sampler's duty-cycle distortion and bounded jitter, by the moved pulses, on a figure of
    # equally spaced levels with a slicer; otherwise said, as before
    clock_phases = _clock_phases(cdr)                            # a clock path's offsets of more than two phases
    if clock_phases and (sheet or by_sides or detector is not None):
        raise NotImplementedError(f"{cdr.name}: a clock path of {len(clock_phases)} phases with their own offsets is taken by the moved "
                                  "pulses or each clock's own kernel, which this walk does not run (a sheet's, a figure by sides or a "
                                  "sequence detector's): run the link in the time domain")
    timing = None if sheet or by_sides or detector is not None else _timing_levels(tx, sampler, clock_phases)
    # each clock's jitter through its own kernel: an edge-mode transmitter, a sampler ahead of an Rx FFE
    # (a clock path's phases with them: each Rx FFE tap's sample by its own UI's phase, the decision's phase mixed)
    kernels = not sheet and detector is None and JK.uses_kernels(tx, sampler, rxffe)
    if lanes is not None:                                    # each phase's jitter through the kernels, any jitter there is
        kernels = JK._jitter_on(tx) or JK._jitter_on(sampler) or cdr is not None
    if not sheet:
        said = "" if kernels else _edge_jitter_said(tx, f_b)
        if said:                                    # raised once per walk, a class of its own, and in the result's list
            _warnings.warn(said, EdgeJitterSlopeWarning, stacklevel=2)
            warnings.append(said)
        warnings.extend(_not_on_a_pulse(tx, taken=kernels or (timing is not None and timing.tx)))
        warnings.extend(_sampler_not_on_a_pulse(sampler, taken=kernels or timing is not None))
        if timing is not None:
            warnings.extend(timing.notes)
    if not sheet:
        warnings.extend(_drift_not_followed(sampler, cdr))
        # the stated jitter this walk leaves out, raised as well as said
        _raise_jitter_not_taken(_tx_jitter_not_on_a_pulse(tx, taken=kernels or (timing is not None and timing.tx))
                                + _sampler_not_on_a_pulse(sampler, taken=kernels or timing is not None) + _drift_not_followed(sampler, cdr))
    omitted = _clock_model_said(cdr)                 # the registers its model at the lock leaves out
    if omitted:
        _warnings.warn(omitted, ClockModelWarning, stacklevel=2)
        warnings.append(omitted)
    # what the walk takes at the values a block holds, or leaves out, with no other word
    warnings.extend(_held_inputs(link, cdr) + _adapters_not_run(conf) + _crosstalk_without_transmitter(paths, L)
                    + _level_error_notes(link)
                    + _unplaced_block_noise(link) + _summer_notes(link))
    unweighed = _unweighed_block_noise(link)                 # a block's noise declared on no stage: said here and raised
    warnings.extend(unweighed)
    _warn_noise_not_taken(unweighed)
    if not sheet and not _SAID_BY_THE_CALLER.get():         # a sheet's jitter on no block, raised only
        warn_sheet_jitter(conf)
    if not _SAID_BY_THE_CALLER.get():                       # a transmitter's jitter untracked: no clock recovery
        warn_untracked_jitter(conf, sheet=sheet)
    rj_ui, dd_ui = (float(par.noise.sigma_rj_ui), float(par.noise.a_dd_ui)) if _sheet_noise(par) else jitter_levels(paths[0])
    clocked = None if _sheet_noise(par) else clock_jitter(paths[0], f_b, cdr)
    operating = interpolated = mm_clock = bb_orbit = bb_curve = None
    interp = None if cdr is None or clocked is None else _interpolator(cdr)    # a table, or pi_steps_per_ui's rounding
    rotation = None if interp is None else clock_rotation(paths[0])
    if clock is not None and cdr is None:
        raise ValueError("a clock's lock point and gain were given, and the link has no clock recovery")
    if clock is not None and not cdr.phase_detector.sign:
        raise NotImplementedError(f"{cdr.name}: a given lock point and gain are for a bang-bang detector; a {cdr.phase_detector.label} "
                                  "detector's are read from the pulse")
    if clock is not None and cdr.phase_detector.edge_offset_v:
        said = (f"{cdr.name}: a given lock point and gain with an edge comparator's offset (edge_offset_v="
                f"{float(cdr.phase_detector.edge_offset_v):g} V): with no curve the two directions' alternating means are not known, so "
                "the detector's own noise is taken as its whole transition density's, high")
        _warnings.warn(said, ClockModelWarning, stacklevel=2)
        warnings.append(said)
    if cdr is not None and cdr.phase_detector.edge_samples:
        if _sheet_noise(par):
            raise NotImplementedError(f"{cdr.name}: a sheet's noise is defined at the slicer, not at a bang-bang detector's edge sample")
        num_ui = int(par.ffe.noise_ui) if par.ffe.noise_ui is not None else 4096
        said_phases = stated_xt_phases(paths, [w[2] for w in walked], cursor, M) if stated else ()
        aggressors = [(w[1], int(w[2].n_levels) if w[2] is not None else L,
                       (xt_phases[i - 1] if xt_phases is not None else said_phases[i - 1] if said_phases and said_phases[i - 1] is not None
                        else _phase_of(w[1], M, num_ui, power, f_b)))
                      for i, w in enumerate(walked) if i > 0]
        edge_v = _edge_noise_v(paths[0], tx, R.boxcar_pulse(ir, M), cursor, M, f_b, num_ui)
        pi_tones = () if interp is None else _dominant(interp, rotation.ppm, f_b)

        def at_slicer(p):                                           # a pulse through the Rx FFE, as the slicer sees it
            return p if rxffe is None else CD.ffe_on_pulse(rxffe.taps, rxffe.cursor, M, p, circular=q.circular_ffe)

        # the detector reads the decisions at the device's levels: where they fall, on the axis where they rise
        up = (lambda p: -p) if falls else (lambda p: p)
        edge_pulse, edge_aggressors = up(pulse), [(up(p), la, ca) for p, la, ca in aggressors]
        slicer = None if clock is not None else _bb_slicer(
            at_slicer(edge_pulse), cursor, _rising(dfe), tx, _slicer_noise_v(paths[0], tx, R.boxcar_pulse(ir, M), cursor, M, f_b, num_ui),
            [(at_slicer(p), la, ca) for p, la, ca in edge_aggressors])
        operating, loop, curve = _bb_clock(paths[0], edge_pulse, cursor, M, L, cdr, f_b, noise_v=edge_v, aggressors=edge_aggressors,
                                          clock=clock, interpolator_tones=pi_tones, slicer=slicer,
                                          edge_dd_ui=0.0 if timing is None else timing.edge_dd_ui,
                                          tx_moved=None if timing is None else timing.tx_edge)
        bb_curve = curve
        # the dual-Dirac the curve is smoothed by at the edges: the transmitter's moved on it where it is
        edge_dd = (dd_ui - (0.0 if timing is None or timing.tx_edge is None or clock is not None else timing.tx_edge[3])
                   + (0.0 if timing is None else timing.edge_dd_ui))
        if slicer is not None and curve.decisions != "decision-directed":
            warnings.append(f"{cdr.name}: on the loop's own decisions the bang-bang detector's curve has no lock with this jitter (it "
                            "repeats every UI, and the jitter at its edges averages it out: the loop slips, which only a time-domain "
                            "run shows); the walk reads the curve on the symbols sent")
        lock = cursor + (operating.lock_ui - _edge_skew(cdr)) * M  # the lock on the walked pulse, in samples (an edge skew)
        cursor = int(round(lock))
        if not q.ts_on_grid:                     # sampled at the lock itself, between grid samples, as a Mueller-Muller loop
            fraction = lock - cursor
            if fraction:
                pulse = _advance(pulse, fraction, getattr(sampler, "interp", "cubic"))
                walked[0] = (ir, pulse, tx)
                advances.append(lambda x, f=fraction: _advance(x, f, getattr(sampler, "interp", "cubic")))
        rj_ui, dd_ui, clocked, interpolated, said, bb_orbit = _bb_loop_jitter(paths[0], cdr, operating, loop, pi_tones, interp,
                                                                              rotation, f_b, L, rj_ui, dd_ui, curve=curve,
                                                                              decisions=getattr(clock, "decisions", None),
                                                                              edge_dd_ui=edge_dd)
        warnings.extend(said)
    elif cdr is not None:
        b1 = 0.0 if dfe is None or not len(dfe.taps) else float(_dfe_cancels(dfe)[0]) * float(dfe.levels_v[-1])
        frac = float(sampler.phase_samples) - round(float(sampler.phase_samples))      # what the pulse's sample grid rounds off
        # the loop reads the slicer's input: the pulse through the Rx FFE's taps, read between samples as the sampler reads,
        # with the sampler's own interpolation
        reading = getattr(sampler, "interp", "cubic")
        seen = pulse if rxffe is None else CD.ffe_on_pulse(rxffe.taps, rxffe.cursor, M, pulse, circular=q.circular_ffe)
        if falls:                       # the detector reads the decisions at the device's levels: on the axis where they rise
            seen, b1 = -seen, -b1
        lock = clock_lock(seen, M, L, cdr, start=cursor + frac, b1_v=b1, interp=reading)
        lock_ui = (lock - cursor - frac) / M                         # on the loop's phase axis: 0 is the sampler's own phase
        gain = _mm_gain(seen, M, L, lock, b1, reading)              # the detector's own gain, which the loop runs at over pd_gain
        cursor = int(round(lock))
        if not q.ts_on_grid:                                         # sampled at the lock itself, between grid samples
            fraction = lock - cursor
            if fraction:
                pulse = _advance(pulse, fraction, reading)
                walked[0] = (ir, pulse, tx)
                advances.append(lambda x, f=fraction: _advance(x, f, reading))
        rj_ui, clocked, interpolated, said = _mm_loop_jitter(None if clocked is None else paths[0], cdr, gain, lock_ui, interp, rotation,
                                                             f_b, rj_ui)
        warnings.extend(said)
        mm_clock = Rec(lock_ui=float(lock_ui), gain=float(gain), loop=_mm_loop(cdr, gain))
    loop_design = loop if operating is not None else (mm_clock.loop if mm_clock is not None else None)
    if clocked is not None:                                  # a clock's spectra and tones, through the loop (nothing on most links)
        rj_ui, dd_ui = _with_clock_jitter(clocked, rj_ui, dd_ui)
        warnings.extend(clocked.notes)
        _raise_jitter_not_taken([n for n in clocked.notes if "no spectrum" in n])
    if cdr is not None and not sheet and math.hypot(float(rj_ui), float(dd_ui)) < _NO_JITTER_UI:
        _raise_jitter_not_taken([_loop_jitter_left_out(cdr, cdr.phase_detector.name == "bb")])
    if not 0 <= cursor < pulse.size:
        raise ValueError(f"the sampling instant is sample {cursor}, outside a pulse of {pulse.size}")
    eq = [CD.ffe_on_pulse(rxffe.taps, rxffe.cursor, M, w[1], circular=q.circular_ffe) if rxffe is not None else w[1] for w in walked]
    sbr = eq[0]
    A_s = abs(float(par.signal.rlm) * sbr[cursor] / (L - 1))
    peak = float(np.max(np.abs(sbr)))
    guard = CD.pdf_bin(A_s, peak, par.noise.bin_v, forced=truth(par.noise.force_bin))      # with its floor
    delta_y = guard.bin_v
    par.run.delta_y_v = delta_y
    if par.run.snr_tx_db is None and par.tx.snr_tx_db is not None:
        par.run.snr_tx_db = float(vec(par.tx.snr_tx_db)[0])
    if par.run.n_files is None:
        par.run.n_files = len(paths)
    if par.run.bmax is None:
        par.run.bmax, par.run.bmin = par.dfe.bmax, par.dfe.bmin
    main = float(sbr[cursor])
    if dfe is not None and len(dfe.taps):
        cancelled = np.r_[main, float(dfe.levels_v[-1]) * _dfe_cancels(dfe)]
    else:
        cancelled = np.array([main])
    thru = _Thru(paths[0], tx, pulse, R.boxcar_pulse(ir, M), cursor, rxffe)
    chans = []
    phases = []
    fixed = None if xt_phases is None else list(xt_phases)
    # a crosstalk path's phase as its delay blocks state it, as a time-domain run samples it; the worst where none is stated, and
    # with a sheet's parameters, whose figure Annex 93A defines at each path's worst phase
    said = stated_xt_phases(paths, [w[2] for w in walked], cursor, M) if stated else ()
    if said and any(s is not None for s in said):
        fixed = [s for s in said]
    physical = placement == "physical" and rxffe is not None
    if placement == "physical" and rxffe is None:
        raise ValueError('the "physical" noise definitions need an Rx FFE')
    num_ui = int(par.ffe.noise_ui) if par.ffe.noise_ui is not None else 4096
    xt_moves = []                                   # each crosstalk path's bounded jitter's PDF, or None
    xt_jitter = []                                  # each crosstalk path's transmitter's random jitter at the slicer, V RMS
    for i, (p, w) in enumerate(zip(paths, walked)):
        ch = Rec(type=p.kind, eq_pulse_response=eq[i], pulse_response_w_CFT_TXFFE_noRxFFE=w[1], ctle_pulse=w[1], eq_imp_response=w[0],
                 ctle_imp_response=w[0], pulse_sampled_w_tx_ffe_ctle=vec(w[1])[cursor % M::M])
        lv = None if sheet else _table(w[2])                    # the levels of this path's own transmitter
        if i == 0:
            residual = E.dfe_residual(eq[i], cursor, M, cancelled)
            ch.pdfr = EYE.worst_phase_pdf(residual, [cursor % M], M, L, delta_y, skip_edge_uis=q.phase_skip_edge_uis,
                                        drop_small_cursors=q.drop_small_cursors, sequential_sum=q.rms_sequential_sum, levels=lv).pdf
            if physical:
                ch.pdfr = P.pdf_peak_distortion(R.phase_samples(residual, cursor % M, M, skip_edge_uis=q.phase_skip_edge_uis), L, delta_y,
                                                drop_small_cursors=q.drop_small_cursors, levels=lv)
            if kernels:                                  # every clock's offsets through its own kernel
                kj = _kernel_jitter(tx, sampler, rxffe, walked[0], eq[0], advances, cursor, M, residual, lv, L, delta_y, f_b, par,
                                    q, loop_design, rj_ui, dd_ui, paths[0], operating, mm_clock, clock_phases)
                ch.pdfr = kj.pdf
                warnings.extend(kj.record.notes)
            elif timing is not None and timing.moves:    # a duty-cycle distortion's two eyes, a bounded jitter
                eyes = JV.moved_pulse_eyes(eq[0], cursor, M, L, delta_y, cancelled_v=cancelled[1:], interp=timing.interp,
                                           drop_small_cursors=q.drop_small_cursors, **timing.moves)
                ch.pdfr = JV.pdf_mixture(eyes)
        elif physical or (fixed is not None and fixed[i - 1] is not None):
            phase = fixed[i - 1] if fixed is not None and fixed[i - 1] is not None else _phase_of(w[1], M, num_ui, power, f_b)
            ch.pdfr = P.pdf_peak_distortion(R.phase_samples(eq[i], phase, M, skip_edge_uis=q.phase_skip_edge_uis), L, delta_y,
                                            drop_small_cursors=q.drop_small_cursors, levels=lv)
            phases.append(int(phase))
        else:
            w_pdf = EYE.worst_phase_pdf(eq[i], range(M), M, L, delta_y, skip_edge_uis=q.phase_skip_edge_uis,
                                      drop_small_cursors=q.drop_small_cursors, sequential_sum=q.rms_sequential_sum, levels=lv)
            ch.pdfr = w_pdf.pdf
            phases.append(int(w_pdf.phase))
        if i > 0 and not sheet:              # the crosstalk path's own transmitter's jitter, through its own pulse
            one_x = R.boxcar_pulse(w[0], M) if getattr(w[2], "jitter_mode", None) == "edge" else None
            for move in advances if one_x is not None else ():
                one_x = move(one_x)
            if one_x is not None and rxffe is not None:
                one_x = CD.ffe_on_pulse(rxffe.taps, rxffe.cursor, M, one_x, circular=q.circular_ffe)
            xt = _crosstalk_jitter(w[2], eq[i], phases[-1], M, delta_y, f_b, lv, q, one_ui_eq=one_x)
            xt_moves.append(None if xt is None else xt.pdf)
            if xt is not None:
                if xt.pdf is not None:
                    ch.pdfr = P.pdf_convolve(ch.pdfr, xt.pdf)
                xt_jitter.append(xt.sigma_v)
                warnings.extend(xt.notes)
                _raise_jitter_not_taken(xt.left_out)
        chans.append(ch)
    if detector is not None and not 0 < float(cancelled[1]) / main < 1:      # the target's tap at the walked instant
        raise NotImplementedError(f"{detector.name}: its target's tap is {float(cancelled[1]) / main:.4g} of the cursor at the sampling "
                                  "instant, outside 0 to 1, where the error events of 178A.1.10 (Equations (178A-51), (178A-54), "
                                  "(178A-55)) are built. Run it in the time domain")
    # each path's span and what its response holds past it, at the decision; a span that leaves out too much said
    warnings.extend(x for x in (_span_said(n, sp, PULSE_TOLERANCE, "the main cursor") for n, sp in reported.items()
                                if sp.rule != "firs") if x)
    warnings.extend(folded)
    h_j = CD._jitter_response(sbr, cursor, M, par)
    fom = Rec(t_s=cursor + 1, txffe=tx.ffe_taps, cur=main_tap(tx) + 1, h_J=h_j, A_s=A_s, RxFFE=np.zeros(0) if rxffe is None else rxffe.taps,
              DFE_taps=cancelled[1:] / main if main else cancelled[1:], sbr=sbr, ts_fraction=fraction, n_levels=L)
    if mm_clock is not None:
        fom.mm_clock = mm_clock
    if bb_orbit is not None:
        fom.bb_orbit = bb_orbit
    if physical:
        rj_at, dd_at = (rj_ui, dd_ui) if not kernels else (_kernel_rj(kj, h_j, par), 0.0)
        at_input, psd = _physical(par, thru, chans, sbr, f_b, rj_at, dd_at, power, injected_psd)
        ns = Rec(sigma_TX=psd.S_tn_rms, sigma_G=psd.S_G_rms, sigma_rjit=psd.S_rj_rms, sigma_N=psd.S_rn_rms)
        fom.PSD_results = at_input       # as the search's record holds the chosen candidate's: at the Rx FFE's input (178A.1.9.3)
        fom.MMSE_results = Rec(blim=fom.DFE_taps)
    else:
        psd = np.zeros((0, 0))
        summer_var, said = _summer_jitter(dfe, sampler)          # an analog DFE's feedback under the clock's jitter
        warnings.extend(said)
        ns = _at_slicer(par, thru, f_b, A_s, h_j, rj_ui, q, extra=summer_var)
        if kernels:                                  # the random jitter through each clock's kernel
            ns.sigma_rjit = kj.sigma_v
            ns.sigma_G = np.linalg.norm([ns.sigma_rjit, ns.sigma_N, ns.sigma_TX])
    if any(xt_jitter):                  # the crosstalk paths' transmitters' random jitter, each through its own pulse
        ns.sigma_xt_jitter = float(np.linalg.norm(xt_jitter))
        ns.sigma_G = float(np.hypot(np.real(ns.sigma_G), ns.sigma_xt_jitter))
    # a slow corner sees each symbol by its pulse's area: the DC sum of the cursors at the sampling phase
    wander = _wander_v(paths[0], par.signal.sigma_x * abs(float(np.sum(sbr[cursor % M::M]))))
    if wander:
        ns.sigma_wander = wander
        ns.sigma_G = float(np.hypot(np.real(ns.sigma_G), wander))
    par.noise.a_dd_ui = 0.0 if kernels else dd_ui       # with the kernels every bounded offset is in the interference already
    ns.timing = _timing(tx, sampler, M, cancelled[1:], q, clock_phases)   # what the moved pulses' model reads (the phases)
    ns.timing.clock_tones = () if _sheet_noise(par) else _tones_left(paths[0], operating, mm_clock, f_b)
    if kernels:                                          # the moved pulses have nothing left to read: the kernels took it
        ns.timing.update(tx_moves=False, tx_bounded=None, sampler_bounded=None, tx_alternating_ui=0.0, sampler_alternating_ui=0.0,
                         clock_tones=(), clock_phases_ui=(), kernels=True)
        ns.kernels = kj.record
    if timing is not None and timing.moves and not kernels:
        ns.timing.eyes = eyes                                # each eye of a duty-cycle distortion, the figure their mixture's
    # held at its floor, the budget's large PDFs are convolved by FFT; a link of blocks' by the FFTs that keep the
    # tails; a sheet's by the direct sums
    pdf = SN._pdf_of_budget(par, fom, chans, ns, calibration_sigma_v, large=guard.floored, fast=not sheet_link)
    if lanes is not None:                                    # the mean over the lanes' phases, each with its own pulse and shift
        f = np.linspace(0.0, M * f_b, 2 * M * LN.NOISE_UI + 1)
        tracked = LN.without_gain_and_skew(lanes)
        ahead = [LN.mean_pulse(tracked, x, M, f_b, reading, through=i == 1) for i, x in enumerate((ir, before_lanes[0]))]
        for move in advances:
            ahead[1] = move(ahead[1])

        def kernel_of(taps, residual):
            return _kernel_jitter(tx, sampler, taps, (*ahead, tx), taps.on_pulse(ahead[1], M, reading), advances, cursor, M, residual, None, L, delta_y, f_b, par, q,
                                  loop_design, rj_ui, dd_ui, paths[0], operating, mm_clock)

        pdf, ns.lanes = LN.lane_mixture(
            lanes, walked=before_lanes, advances=advances, one_ui=thru.tx_pulse, rxffe=rxffe, cursor=cursor, lead=lead, m=M, f_b=f_b,
            interp=reading, n_levels=L, cancelled=cancelled, eq=eq, xt_phases=phases, xt_pdfs=xt_moves, chans=chans, ns=ns,
            bin_v=delta_y, noise=(f, carried_psd(paths[0], f)[0], _per_sample_variance(paths[0])), kernel=kernel_of if kernels else None,
            pdf_of=lambda c, b: SN._pdf_of_budget(par, fom, c, b, calibration_sigma_v, large=guard.floored, fast=True),
            through_ffe=physical)
    if guard.floored:                                        # the floor's note, with the PDFs' size
        warnings.append(CD._pdf_bin_warning("the walk", guard, A_s, peak, sizes=(ns.isi_and_xtalk_pdf.y.size, pdf.y.size)))
    cdf = np.cumsum(pdf.y)
    ns.psd = psd
    figs = RP.margin_figures(A_s, pdf, cdf, ns, chans, fom, par)
    com = float(np.real(figs.COM))
    mlse = None
    if truth(par.rx.mlse):                                   # the MLSD reference receiver's figure (178A.1.10)
        m = figs.mlse
        mlse = Rec(margin_dfe_db=float(np.real(figs.COM_orig)), delta_margin_db=float(m.delta_com), DER_DFE=float(m.DER_DFE),
                   DER_MLSE=float(m.DER_MLSE), DER_MLSE_trunc=float(m.DER_MLSE_trunc), g_an=float(m.g_an),
                   b1=float(next(iter(np.atleast_1d(fom.MMSE_results.blim)), 0.0)), depth=None if detector is None else int(detector.depth))
    sides = {}
    if by_sides:
        levels_v, thresholds_v, margins, errors = _by_sides(pdf, main, table, L, dfe, par.signal.der_target, q.ani_bin_centre)
        com = margins.worst_db
        closed = PT._closed_side_note("the walk", margins)          # a side closed counts as -inf dB, said
        if closed:
            warnings.append(closed)
        sides = {"levels_v": levels_v, "thresholds_v": thresholds_v, "margins": margins, "ser": errors.ser, "ber": bit_ratio(errors.ser, L),
                 "level_ser": errors.level_ser}
    if operating is not None:                                # where the bang-bang curve may not hold
        ser = sides["ser"] if by_sides else _by_sides(pdf, main, table, L, dfe, par.signal.der_target, q.ani_bin_centre)[3].ser
        warnings.extend(_bb_eye_notes(cdr, bb_curve, float(ser), rj_ui, dd_ui, operating.lock_ui))
    if not (sheet_link or by_sides or detector is not None or truth(par.rx.mlse)):      # a slicer on equally spaced levels
        sides = {"ser": _UNREAD, "ber": _UNREAD}
    return WalkResult(com, A_s, float(np.real(figs.A_ni)), cursor, {p.name: e for p, e in zip(paths, eq)}, pdf, cdf, ns,
                      tuple(phases), fom, tuple(warnings), chans, **sides, clock=operating, interpolator=interpolated,
                      jitter_ui=(float(rj_ui), float(dd_ui)), mlse=mlse, spans=reported)
