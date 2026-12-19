"""Internal and exploratory: the pattern walk and the linearized screen, a link whose curves are not all linear.

**Not public**. The statistical engine refuses a link whose curves are not all linear
(:class:`~linkelf.engines.statistical.engine.StatisticalEngine`), and every link with a curve runs in the time-domain engine, which
runs each block's filter and curve on the signal and its noise. This module is kept as internal development code: nothing public
imports it, no manual page lists it, and the MCP server does not reach it. Its tests import it from here, and so does exploratory
work; :class:`PatternEngine` runs a link as the statistical engine used to (the pattern walk where a curve is not linear, the
linearized screen with ``nonlinear="linearized"``). Its results are not a design's figures: a design reports the time domain's.

A pulse response describes a link only while every block is linear: then the decision sample is a sum of one shifted pulse
per symbol. After a curve with memory before it (a dispersed field into a photodiode's square law, a driver that compresses
before a filter) it is not. The decision sample is still a fixed function of the symbols within the link's memory, and the
symbols are still independent and equally likely, so its distribution is a mixture over the patterns of the window
(:mod:`linkelf.core.analysis.patterns`). :func:`pattern_walk` takes a configured link that way, in four steps:

1. **The window** (:class:`PatternWindow`). The link's small-signal response at the decision, measured by running its blocks
   (two noiseless passes of the time-domain engine with the transmitter's swing scaled down by :data:`SMALL_SIGNAL`, one with
   the symbols mirrored), gives its cursors, the memory before the curves, after them and the equalizer's span at once. The
   window holds every cursor above ``window_tolerance`` of the main one, and the DFE's span. It is split: the near symbols
   exact, the far cursors a linear tail, as long as those add to at most ``tail_fraction`` of the main cursor. What the window
   leaves out is checked, and the range of cursors fitted follows the link (below, "The window and what it leaves out").
2. **The patterns.** One noiseless pass of the time-domain engine, its blocks quiet (:meth:`Block.quiet
   <linkelf.blocks.base.Block.quiet>`), over a sequence that holds every window: a de Bruijn sequence in a random order
   (:func:`~linkelf.core.analysis.patterns.random_de_bruijn`, so that the symbols beyond the window, which a slow tail such as
   a line's skin loss still reaches, do not drift as the lexicographic order's do; ``"enumerate"``: the whole window exact,
   M^N patterns of at most ``limit``; ``"split"``: the near part exact and the tail convolved on), or, when
   the exact part would pass ``limit``, a long random sequence whose every decision is one realization (``"sequence"``), read again
   on independent symbols, pass after pass, while the symbol error ratio's standard error (over its decisions) is above
   :data:`SEQUENCE_PRECISION` of it, at most :data:`SEQUENCE_MAX_PASSES` passes (the run's warnings say where the last is reached
   first), and once below :data:`SEQUENCE_FLOOR`: where rare patterns set the figure a pass of
   ``sequence_symbols`` holds too few of them, and its figure scatters with the seed (the later passes' seeds are ``[seed, pass]``). The
   samples are read after the sampler, the ADC (a through; its quantization error is a bounded term of its own, below, "An
   ADC's quantization error"), the Rx FFEs and the DFE fed the symbols sent (the decided symbols known within a pattern; error
   propagation left out, as on the pulse path), by the receiver's own blocks.
3. **Noise per pattern.** Thermal and other additive noise as on the pulse path, carried to the sampler through the blocks'
   responses and through the Rx FFE (:func:`~linkelf.blocks.paths.receiver_spectrum`), an ADC's declared quantization source left
   out. Shot noise 2 q (i + I_d) from each
   pattern's own current, sample by sample, where it arises: in the photodiode's junction, i the square law's current R P before
   the diode's pole, so that the pole shapes the shot noise as it shapes the signal (a density of 2 q i abs(H_pd)^2 at the diode's
   output), through the pole and the response that follows the photodiode
   (:func:`~linkelf.core.analysis.patterns.nonstationary_variance`). The laser's RIN, and its phase noise, which dispersion (or a
   chirped field through a filter) turns into intensity noise, to first order on the field at the modulator's curve, carried through
   the modulator's own optical output filter and the optical blocks after it as they act on the field (``_laser_noise_on_the_field``).
   The time domain puts the laser's noise on the field the curve gives and filters it after (a Mach-Zehnder's or an EML's
   ``optical_bandwidth_hz``), so the noiseless pass runs that filter as a block of its own after the modulator, records the curve's
   field, and the field's impulse response starts with the filter, once. With no filter between the curve and the
   photodiode the RIN is R^2 P^2 RIN B of each pattern's power and the phase noise nothing. That form takes a RIN given as a number,
   a table or a function alike, a spectrum through its autocorrelation, so the RIN's shape is carried by each pattern's field in the
   time domain's order, and an echo's copy (a reflection pair of the noiseless field) carries the RIN of its own moment on its own
   field, whichever way the RIN is written. A field of two polarization components takes the same sum on each
   component: the laser's noise is one scalar on every component at the curve, each component's field beats with its own
   noise response from the modulator to the photodiode (the Jones blocks' own code, run on an impulse per component: a Jones matrix,
   a PM fiber's delay and coupling, an echo's rotated copy), and the terms are summed before the variance, the photodiode adding the
   components' powers. A ring's resonator, a filter that moves with the drive, takes the noise where the time domain puts it, on the
   ring's input: the ring is linear in the field for a given drive, so the noise reaches each decision through the ring's
   propagator along that pattern's own drive, its coupled-mode step sample by sample at the junction's voltage the noiseless pass
   records, read at each step's middle as the ring reads it, run backwards from each decision (its adjoint); at a drive
   held still it is the ring as a fixed filter there. All of it is
   first order in the laser's noise. The filters' intensity and phase responses, the form of a carrier at its mean field,
   are the linearized screen's (with a ring's resonator at its mean drive and the Jones blocks run per component), and a pass's that records no modulator field, where no laser noise reaches a decision. An echo whose phase is random
   takes, in every one of these, the draw its noiseless field takes, and a PM fiber's random birefringent phase the pass's
   own draw.
   The transmitter's noise (SNR_TX, ``noise_rms_v``) from its output after its DSP, as the time domain adds it (to the per-UI output
   after the Tx FFE, the memoryless DPD and the DAC, or after the FFE on the held waveform where the FFE acts there, before the hold
   and the edge) and the walk takes it (through the pulse with no Tx FFE): through the small-signal response from that point, the
   link's with the transmit DSP taken out (the Tx FFE one tap of 1, no 2D LUT, memoryless DPD or DAC, the levels equally spaced), at
   the operating point of the symbols' own. Two small-signal passes more where the DSP stands there (a Tx FFE other
   than one tap of 1, a 2D LUT, a memoryless DPD, a level table not equally spaced); without, the symbols' response is that one.
   First order in the noise, as the rest. Multipath interference per decision, from the reflection pairs and
   the coherence regime: the beat of each pattern's field with the copy's mean field at equally likely angles
   (:func:`~linkelf.core.noise.optical.mpi.mpi_beat_phasors`: an arcsine far from coherence, an offset near it) and the copy's own
   symbols' spread as a Gaussian, or a Gaussian of the whole. The sampling instant's jitter (the sampler's, and what a clock recovery
   leaves) moves every sample alike: random jitter through each sample's own slope at the sampling instant (first order), the
   dual-Dirac part each sample read at +-A_DD, not linearized; both independent from UI to UI, as the sampler draws them, so through
   the Rx FFE each tap's sample moves on its own. A transmitter's random and dual-Dirac jitter move its symbols, each by its own
   offset (below, "The transmitter's jitter").
4. **Results** (:class:`PatternResult`). Each level's PDF as a mixture over its patterns on the engine's bin, the symbol and
   bit error ratios as the average of each pattern's error probability (Gray coding, an error to a neighbouring level one bit),
   and each side of each eye's margin (:func:`~linkelf.core.analysis.patterns.level_side_margins`): the worst is the figure the
   ``Margin`` objective reads, and the bit error ratio is what ``Ber`` reads. A side whose threshold lies at or past its level (an eye
   closed on that side: a slicer's thresholds or levels that cross a level) errs with no noise at all, so it counts as closed, its
   margin and the figure -inf dB, and the run's warnings name the level, the side and how far the threshold lies past the level.
   The levels, the thresholds, the PDFs and the samples are given as the decision device sees them, so the levels
   can be given to a slicer.

**The transmitter's jitter**. A transmitter's random and dual-Dirac jitter (``jitter_rj_ui``, ``jitter_dd_ui``)
move its symbols, each by its own offset, through its own jittered hold, as the time-domain engine moves them: each symbol's whole
pulse (``jitter_mode="pulse"``, the standard's model), so that neighbours overlap or leave a gap before the curves (a modulator's curve
maps the drive there), or each transition (``"edge"``, a driver's two-level waveform), so that an isolated bit is shortened or
lengthened by its two edges. Taken at the sampling instant, every symbol of a pattern moved alike, a crossing would move by each
offset whole, where between two whole pulses it moves by about the mean of their two offsets: a bang-bang detector's curve is steeper
and its loop wider than that. The pattern path takes the moves from noiseless passes with offsets set, over the pass's
last period, up to the sampler (:func:`_tx_moves`):

- **The passes.** 2^E code passes, every symbol moved by +-A_DD, symbol n by bit n mod E of the pass's number, so that the E
  consecutive symbols about any decision (the exact block, below) take each of their combinations once, and so do the two about any
  edge; for each residue r of a stride P, two slope passes, the symbols n = r (mod P) moved by +-``jitter_step_ui``, so that each
  decision and each edge sees one symbol of its reach moved: the central difference is its sensitivity s_c to that symbol's offset; and
  one pass with no offset over the same symbols, against which every move is read (through the receiver from the sampler on, which is
  linear in the quiet link), and with the two slope passes gives the curvature k_c (below). The reach is the span of
  positions whose sensitivity from the small-signal response (a pulse's slope; a transition's impulse response, the slopes summed) is
  at least 0.5 % of the largest, at the decision and at the edge sample, at most the window's size; P the larger.
- **The exact block**: the E consecutive positions of the largest summed sensitivity, E from three (the decision's own
  symbol and its two neighbours, whose pulses or transitions share its two edges) grown by one while a position outside the block
  moves the decision by at least half the largest move (:data:`_EXACT_FRACTION`), at most five (:data:`_EXACT_MAX`).
- **The moved units**. A position is a unit the transmitter's hold moves: a symbol, or, where the hold moves each UI of
  its FFE's output (``jitter_point="output"`` with more than one tap), an output UI, which carries symbol n - D through the FFE's
  largest tap D: the reach, the exact block and an edge's pair sit D UIs earlier than its symbols' (:func:`_moved_unit_shift`). The
  first order's model placed them at the symbols whatever the FFE, which on a transmitter with an FFE of three precursor taps (the 100G PAM4
  pluggable's) took for the exact block the UIs that carry symbols two to four UIs back, and left the two that carry the decision's
  neighbours to the Gaussian beyond it.
- **At each decision**: the exact block's dual-Dirac in every combination of its offsets (2^E equally likely points, the code passes
  with the other positions' moves taken off); each other position's dual-Dirac by its own two points, the move at +-A_DD each, with
  the random jitter on them, read by their own distributions (below); and the random jitter at every position of the reach by its own
  distribution (in the budget's ``rj``, the spread of each position's error; the others' dual-Dirac in ``tx_dd``).
- **Beyond first order**. A transmitter's hold moves a symbol between two whole samples linearly (each output sample
  the mean of the moved waveform over it), so a position's change is the response at whole-sample offsets, taken to second order,
  s_c u + k_c u^2 / 2 at u = m / M UI, and the straight line between them
  (:func:`~linkelf.core.analysis.patterns.moved_symbol_error`): within a sample either side of no offset the slopes are
  s_c +- k_c / (2 M), which the passes at +-``jitter_step_ui`` (a fraction of a sample) read, and from which k_c follows; no third
  pass is needed. Each position's error then has its own distribution, its offset's Gaussian (and with the dual-Dirac its two points)
  through that curve: on a pulse's peak, where s_c is near 0, a fold, the same sign either way, which pulls each level toward the
  eye's centre, and elsewhere a skew, the slope on one side steeper. The decision takes their sum beside its Gaussian by the core's
  saddle point (:class:`~linkelf.core.analysis.patterns.JitterTerms`; the core's module notes, "A transmitter's jitter beyond first
  order", give the method and its accuracy). The time domain's mean pull follows the hold's interpolation, not a smooth curvature's
  k sigma^2 / 2, which at 0.01 UI and 16 samples a UI is some five times less. The other positions' moves are taken off the code
  passes whole (their first order and their second-order shift, A k_c / (2 M) within a sample), since their two points carry them. A
  position whose curvature is 0 at every decision, and which takes no dual-Dirac there, is linear: a Gaussian of sigma_RJ^2 s_c^2,
  so that with no curvature anywhere the decisions are the first order's to the bit.
- **At a bang-bang detector's edges**: each window's edge sample with the two symbols either side of it at their dual-Dirac offsets,
  the four combinations equally likely, and the random jitter and the other symbols' dual-Dirac at first order in its Gaussian, as the
  walk moves a transmitter's pulses at the edges (:func:`~linkelf.core.analysis.bb_detector.bb_edge_curve`'s ``tx_offsets_ui``): the transmitter's jitter is then on the curve once, and the jitter that smooths it at the operating point is the
  sampler's and what the loop leaves. The edges keep this first order beyond their two symbols: the detector's mean
  output averages the edges' signs over every window, where a second order's shift and skew of a few windows' tails move no knot of
  the curve that the time domain's measured S-curve shows (the record: its gain within 0.3 %).
- **The sampling instant** keeps the rest: the sampler's own jitter and what a clock recovery leaves (its own noise, its hunting, the
  clocks' tones and spectra), which move every sample alike, as above. The loop's jitter at the sampling instants
  (:attr:`PatternClock.jitter_ui`) counts the transmitter's, which the loop's error transfer passes, and the decisions take that less
  the transmitter's own (:attr:`PatternResult.tx_jitter`), which they take symbol by symbol.

The joint moves of the exact block are each pattern's own, through every curve; beyond it each symbol's move enters by its own
distribution. Where a link's pulse reaches a decision from the exact block's positions only, a linear link's decisions and its edges'
curve are exact. On the 100G PAM4 pluggable one sample (a 16th of a UI) before its
receiver's phase, its taps held, where the model read 2.6 times the time domain's count, above its 99 % interval (22 errors in
12.0 million bits), the parts one at a time
(part ``diagnosis``): the other symbols' second-order shift taken
off, 2.56 times; their two-point form, 1.95; five exact symbols, 2.11; the random jitter to second order, 2.64; the moved units where
they carry their symbols, 1.15, inside: the gap was the exact block three UIs off the UIs the transmitter moves, its FFE's output UIs,
with the two that carry the decision's neighbours in the Gaussian beyond it; this step's whole model 1.16, inside (the dual-Dirac
alone 3.31 before, 1.19 after; the random jitter alone 0.91 and 0.93). On the seven cases (the study's links at the values, the time domain counting to 20 errors or 32 million bits) the statistical figure reads 0.69 to 1.50 of the count, inside at
seven (the model 0.59 to 0.77, inside at six); at the design's points from three samples before the receiver's phase to two
after, 0.98, 1.16, 0.80 and 1.07 of the count at -2, -1, +1 and +2 samples (1.03, 2.63, 1.00 and 1.07), and at -3 samples, an error
ratio of 3e-2, where the time domain's DFE fed its own decisions counts 0.94 of its count fed the symbols sent, 0.997 of the latter,
the figure the statistical engine takes. Against the time domain on the optical NRZ reference link (an EML at 64 GBd,
sigma_RJ 0.01 and A_DD 0.05 UI): the bang-bang detector's gain
within 0.3 % of the S-curve measured with the loop open in both modes, where with whole pulses it read 21 % low; the loop's
jitter-transfer bandwidth within 2 % of closed-loop runs in both modes, where it was 22 % apart; the counted error ratios inside the
time domain's intervals at 1e-4 and 1e-5 in both modes, where with a driver's edges they were outside. Beyond the model: under a
driver's edges a dual-Dirac as large as 0.2 UI moves each crossing by its own +-A, which leaves the detector's curve flat about the
lock, a dead zone, in which a time-domain loop wanders more than the linear loop above. The second order holds within a few samples
of no offset: on that link the moves at whole samples, measured, are 2 % from s_c u + k_c u^2 / 2 at one sample, 4 to 5 % at two, 7
to 9 % at three and 9 to 14 % at four (RMS over the positions and decisions), so an exact block's random jitter about a dual-Dirac of
more than a sample (0.2 UI, 3.2 samples) is read on slopes that far out; there, with the loop out, the first order's dead-zone cases run again read
1.05 and 1.19 of the count with a driver's edges and whole pulses (1.02 and 1.16 with the random jitter at first order), the first 1 %
above its interval. The
design's dual-Dirac (0.05 UI there, 0.02 UI on the pluggable) lies within the first sample. The
passes cost 2^E + 1 + 2P runs of the last period up to the sampler, and the reach four small-signal measurements (on that link about 2 s
in all, P = 6: a pattern walk with no clock recovery took a second there and takes three); a curve with the transmitter's jitter in
it is smooth enough that its knots are refined by its curvature, so a pattern walk with its loop takes about as long as before. On
the pluggable (P = 107, eight code passes) a walk at the design point takes as long as at first order (92 and 93 s on the
jitter-only model, 246 and 243 s on the full model); where the random pass is read again, each pass takes a pass's time (six
passes, 545 s, on the receiver with a DFE alone at 12 pA/rtHz).

**The window and what it leaves out**. A cursor enters the window by its own size, so many small cursors (a long Rx
FFE's, a slow tail's) can stay outside it while adding to much; and a de Bruijn pass holds whatever is outside its window as one draw
per pattern, the symbols its sequence happens to put there, not as a distribution. So the window reports what it leaves
(:class:`PatternWindow`: ``left_sum`` and ``left_rms``, the fitted cursors outside it over the main one) and acts on it:

- *Within the fit.* Where the cursors left out add to more than the tolerance (``window_tolerance``, at least
  :data:`WINDOW_TOLERANCE`), the largest side first they join the window until what is left adds to the tolerance at most. The exact
  part stays as it was; the cursors that joined are its linear tail (their part subtracted from each pattern's value, their
  distribution convolved on, on a bin fine enough for cursors that small), and a tail above ``tail_fraction`` of the main cursor sends the window to a random pass, which
  realizes every cursor. A window that leaves at most the tolerance is as it was, to the bit. A whole window asked exact
  (``method="enumerate"``) stays whole, and the run's warnings say what it leaves.
- *The fit's range.* The response is fitted first over 32 cursors before and 128 after the decision's own UI. Where it has not ended
  there (a cursor of the tolerance at the fit's last lags, or the main cursor within 16 UI of them), or the fit leaves more than the
  tolerance unexplained (``unexplained_rms``: the fit's residual, which cursors past the fit raise, and so do a quantizer or a curve
  at a small signal), it is fitted once to :data:`FIT_LIMIT_UI` after the main cursor. A cursor of the tolerance
  found past the first range widens the fit: its range, doubled until it holds the last such cursor with room after it, is moved onto
  the main cursor (a link's delay past the sampler's phase counts no longer against the range). With none found the first fit stays,
  to the bit. A response that has not ended at the limit is said in the run's warnings.
- *Before the main cursor.* A fit moved onto the main cursor keeps the cursors a fit has found before it, 32 at least. Where a fit
  still leaves more than the tolerance unexplained it is read once over 128 cursors before the main one, and where its first lags
  hold a cursor the range before the main cursor is doubled until they hold none, to :data:`FIT_LIMIT_UI` at most; a response that
  has begun before that is said. (A fit that leaves a part unexplained scatters its cursors, each by the residual over the root of
  the fit's rows: a cursor counts there from 5 such standard errors, not from the tolerance alone.)
- *The setting.* ``span_ui`` gives the cursors fitted after the main one in place of the range found; the window says what a fit to
  the limit finds past it (``beyond_sum``) and the run warns of it. It counts cursors from the main one, where the pulse walk's
  ``span_ui`` counts UI from the transmitter's start; ``"link"`` is the range found, as None, and ``"firs"``, the pulse walk's
  FIRs' span, has no meaning here and is refused.

The linearized screen walks a stand-in link, so the span of its pulse after the cut is the walk's: found from the blocks that follow
the cut, or its ``span_ui`` (:mod:`~linkelf.engines.statistical.walk`, "The pulse's span").

**An ADC's quantization error**. An :class:`~linkelf.blocks.receiver.AdcQuantizer` that quantizes (with bits, not
bypassed) is a through in the noiseless pass, and its error, the time domain's rounding of each sample to its codes, is taken by its
own distribution: bounded, uniform on plus or minus LSB / 2, independent from sample to sample, as a signal and noise that cross many
codes make it. The Rx FFEs after it sum one such error per tap, each weighted by its tap, the cursor's included; a DFE feeds back
decisions, not the ADC's samples, and carries none. Each decision then takes, beside its Gaussian, the sum of independent uniform
errors of half-widths |c_i| LSB / 2 (``samples["uniform"]``; the budget's ``adc`` its RMS, LSB sqrt(sum c_i^2 / 12)), through the
core's bounded term: its error ratio from the largest error exactly and the others' sum binned
(:func:`~linkelf.core.analysis.patterns.pattern_error_probability`, whose module notes give the closed forms), and each level's PDF
convolved with the sum, each error binned exactly (:func:`~linkelf.core.analysis.slicer_noise.quantization_noise_pdf`, the annexes'
quantization noise through an FFE). The ADC's own declared source, its linear view's Gaussian of LSB^2 / 12, is left out of the
Gaussian budget, which would count it twice. The two agree in variance and part far down the tail, where the bounded error ends and
the Gaussian does not: where the ADC's error is a large part of the noise the Gaussian overstated the error ratio. On the 100G PAM4
pluggable's jitter-only model (:func:`~linkelf.profiles.pam4_pluggable.pam4_pluggable_profile`; the time domain's runs those that
the Gaussian was checked against): at a TIA noise of
180 pA/rtHz the Gaussian read 1.94 and 1.17 times the time domain's count with a 4-bit and a 5-bit ADC, the bounded term 1.00 and 0.97
times, and at 6 to 8 bits and with no ADC both inside; with the design's 5-bit ADC at 160 and 200 pA/rtHz the Gaussian read 1.43 and
1.11 times the count, above its 99 % interval, the bounded term 1.06 and 0.99, inside. The ADC's clipping and its full scale are as
before: not on the patterns. On that link a walk of the search's model (the transmitter's jitter and the laser's noise off) takes 4.4
s where it took 2.4 s, most of it the level PDFs' convolutions, one per group of patterns of one noise width, which are more with the
ADC's share out of the Gaussian, as the widths then spread wider; with the transmitter's jitter on 85 to 95 s where it took 83 s, and
with the laser's noise too 240 to 290 s where it took 230 s.

Not taken so, each said here: a bang-bang detector's decided signs (:func:`_bb_decided`) keep the ADC's linear view, a Gaussian of
the same variance, since they weigh decisions where the eye is near closed, far from the lock, at error ratios of 1e-3 and more,
which the tails do not set, and a bounded term at each of the curve's offsets would multiply the loop's cost; the linearized screen
(:func:`linearized_walk`) is a walk of a stand-in link, and takes an ADC as a walk does (:mod:`~linkelf.engines.statistical.walk`,
its notes).

**An inverting link**. A link whose signal at the decision falls as the symbol rises (a Mach-Zehnder at its default
bias, on its falling slope; a negative transimpedance; a pair swapped) is corrected by the receiver, as a trained receiver does (IEEE
P802.3dj D3.3 178B.7.7, a draft). After the noiseless pass, before a clock recovery reads it, the mean of each level's decisions at the
decision device's input (the DFE's input; with no DFE the samples after the Rx FFEs, whose implied slicer's levels rise) is read at the
sampler's own phase: where the top level's mean lies below the lowest's, the receiver's DSP reads the signal negated from its first
digital stage on (the first block after the sampler that is not an ADC), so the decisions, the DFE fed the symbols sent, the
Mueller-Muller detector's slicer input, the bang-bang detector's edge samples and the reflections' beat at the decisions are all the
corrected ones, and the run's warnings say so. A slicer's levels rise here (the noiseless pass runs the time domain's slicer, which
refuses others), so the figure, the error ratios and a loop's lock are the link's not inverted: to the bit where the inverse is a
negation after the sampler, as a negative transimpedance is; the reported levels and thresholds rise, as the slicer sees them. A
Mach-Zehnder at its default bias under a drive v gives the field of one biased at -V_pi / 2 under -v, and the patterns hold each
pattern's mirror, so the two links give one figure to rounding. Not served: a bang-bang loop behind an Rx FFE whose own cursor tap is
negative. The means see the FFE's inversion and the DSP reads negated from the FFE's input on, edges too, but the edge samples do not
cross the FFE: the decisions come out right and the edges negated against them, so the detector's curve is turned over and the loop
locks, if anywhere, where the right curve rises (an FFE that inverts its own cursor is not a receiver's design).

:func:`linearized_walk` is the labelled fast screen: the small-signal response of the nonlinear part (dispersion notches
included), cut after its last curve, put through the pulse path as a pulse response. It keeps the first-order term and drops
the signal-signal beating and the curves' compression, so its results are approximate and say so. Its optical noise is one Gaussian at
the decision at the mean power: the shot noise of the mean current through the photodiode's pole, and the laser's RIN and phase noise to first order on a carrier at
its mean field, through the optical filters' and the echoes' intensity and phase responses, a ring's resonator at its mean drive and a
Jones block's response per component. It takes the transmitter's jitter at its stand-in's sampler, as
the pulse path takes it, not symbol by symbol as the pattern path does. The transmitter's noise reaches
the decision from the transmitter's output after its DSP, as in the time domain and the walk: where the DSP stands
there, the stand-in's transmitter carries the DSP's small-signal taps and the stand-in's pulse is measured with the DSP taken out, so
the walk takes the noise through the pulse without them and the signal through both.

**The transmit DSP**. The level table, the memoryless DPD and the DPD FFE act on the symbols before any noise, so
the noiseless pass takes them as they are: each pattern maps to its drive. The small-signal passes scale the transmitter
(:meth:`PamTransmitter.small_signal <linkelf.blocks.transmitter.PamTransmitter.small_signal>`): a 2D LUT stands there as its linear
part, a level table that is not equally spaced is read per unit of its own levels, its second pass negated rather than mirrored,
and the linear tail is taken over its levels. The transmitter's noise joins the per-UI output after all of them and the DAC, so its
small-signal response is read with them taken out (step 3). The slicer's thresholds are the DFE's when it holds them
(``thresholds_v``), else midway between its levels.

**Precoding**. An enabled precoder or precoding decoder is taken as off, as the pulse path takes it
(:func:`~linkelf.engines.statistical.walk.precoding_off`), with the same warning: its noiseless and small-signal passes run with the
precoder off, since each decision is labelled by the symbol sent and precoding a de Bruijn sequence does not keep every window once.
The symbol and bit error ratios are then the detector's, not the decoded ones. A decoder in the receiver's chain is passed over: its
output is its input.

**A clock recovery loop**. A :class:`~linkelf.blocks.clock.base.ClockRecovery` wired as the time-domain engine runs
it (a timing route to the through path's sampler, the sampler's ``timing_input``, the slicer it observes; :func:`pattern_walk`'s Raises)
is read from the noiseless pass, not run in it: the pass records the waveform at the sampler's input, which the sampling phase does
not change, and the loop's lock, its detector's gain and the jitter it leaves come from it (:class:`PatternClock`):

- **Mueller-Muller.** The detector's mean output over the pass at each sampling offset, z_k = y_k a_(k-1) - y_(k-1) a_k on the
  slicer's input (after the Rx FFEs and the DFE, fed the symbols sent) and the decisions' levels, as the time-domain loop reads it
  (:func:`~linkelf.core.signal.dsp.cdr.mm_phase_detector`). Zero-mean noise does not move a mean, so the curve is exact for the
  patterns; its falling zero nearest the sampler's phase is the lock, and minus its slope there the gain.
- **Bang-bang.** Each window's edge sample, half a UI before its data sample, read from the pass as the sampler reads it, with that
  window's own Gaussian noise at its edge instant (the voltage sources before the sampler, the transmitter's noise through the
  small-signal response there from its output after its DSP, step 3, and each pattern's shot noise, laser RIN and phase noise before
  the Rx FFE, and the reflections' interference as a Gaussian of its variance), gives the window's probabilities of early and late,
  and its decisions of UIs k - 2, k - 1 and k, each its own slicer input at the offset with its noise there (no jitter), the
  detector's decided sign: the loop runs on its own decisions, and a DFE fed its own decisions carries each into the next (the walk's shared code,
  :func:`~linkelf.core.analysis.bb_detector.decided_signs`); their mean over the pass is the detector's curve with no jitter
  (:class:`~linkelf.core.analysis.bb_detector.BbEdgeCurve`). Its gain, the residual and the hunting
  are solved with the jitter on the clocks as the walk solves them
  (:func:`~linkelf.core.analysis.clock_path.bb_operating_point`), and a lock and gain measured on the link can be given instead
  (``clock=``).
- **The lock moves every instant.** The small-signal response and the window are read again at it, and the pass is made again when
  that window reads other symbols. Every decision, its slope, its dual-Dirac points and each pattern's noise are then read there.
- **The jitter**, as the walk takes it (:mod:`~linkelf.engines.statistical.walk`, "The clock"): the random jitter through the loop's
  error transfer |1 - H|^2 (:func:`~linkelf.core.signal.dsp.cdr.jitter_transfer` with its update, latency and decision delay, the
  last from the wiring, the Rx FFEs' cursors before the slicer, as every engine takes it; a declared one that is not
  it is refused), a bang-bang loop's own noise in quadrature and half its hunting's peak to peak on the dual-Dirac bound; a clock's timing
  spectra through |1 - H|^2 into the random jitter and its tones through |1 - H| onto the bound (a bang-bang loop's each at its own
  describing gain); the drifts a receiver sampler's loop follows (no residual); a phase interpolator's tones and rounding. The
  decisions then take that jitter as above, white from UI to UI (a narrow loop's residual nearly is; its correlation over UIs is not
  taken).
- **The loop's gains.** A loop runs at its gains times its detector's own gain over ``pd_gain``, as the time-domain loop divides its
  detector's output by ``pd_gain``: a bang-bang loop at its operating point's gain, a Mueller-Muller loop at the patterns' gain at
  its lock (:attr:`PatternClock.gain`), as the walk takes it on a pulse. For a Mueller-Muller loop the warnings give
  that gain and the loop's bandwidth there, and say when ``pd_gain`` is more than 10 % off it: the loop then does not run at the
  bandwidth it was designed for, in the time domain either.
- **Its limits.** A linear model of the loop: a limit cycle, a slip and a pull-in are time-domain only. A Mueller-Muller detector's own noise,
  the wander a noisy detector output gives the loop, is not modelled, as on the pulse path; a bang-bang detector's is. A
  Mueller-Muller detector's decisions are the symbols sent; a bang-bang detector's are its own (above). Under a drift a bang-bang loop
  is taken by its orbit, as on the pulse path (:func:`~linkelf.core.analysis.clock_path.bb_orbit`).

Not taken here, and refused: crosstalk, a sequence detector, a loop that adapts during a run (an adapter, a route other than a clock
recovery's timing route, a block that waits for a loop's settings), a clock recovery with no timing route or a second one, noise that
enters before a curve with memory after it (other than the transmitter's, taken through the small-signal response from its output
after its DSP, step 3), and a second transmitter, sampler or slicer, of which it reads one (:func:`~linkelf.engines.statistical.walk.second_blocks`); it runs every Rx FFE after the sampler and takes their taps together, so a
second Rx FFE is taken (the linearized screen's walk reads one, and refuses it).

Not taken, and said in the warnings: with no clock recovery on the link, any clock jitter beyond RJ and dual-Dirac, the transmitter's
or the sampler's (every ``jitter_extra`` level, tones and drifts included, and every ``jitter_sources`` spectrum), in one warning; the
pulse path takes more of a sampler's (tones, spectra, the drifts its clock recovery follows) and names what it leaves
and a drift that no clock recovery follows. With a clock recovery, the patterns take the clocks' tones, their timing
spectra and the drifts the loop follows, as the walk takes them, and the one warning names the levels left (a duty cycle, bounded
jitter). The linearized screen hands the sampler to the pulse path with the transmitter's RJ, dual-Dirac jitter, tones and timing
spectra on it, which takes them as on any link, and names the transmitter's levels it leaves out (duty cycle, bounded
jitter); a clock recovery goes to the pulse path with it (:func:`linearized_walk`).
"""

from __future__ import annotations

import copy
import dataclasses
import math
import warnings as _warnings
from dataclasses import dataclass, field
from typing import NamedTuple

import numpy as np
from scipy import optimize
from scipy.special import ndtr

from linkelf.blocks.base import Block, ProcessResult, Probe
from linkelf.blocks.linear import ConvolutionFIR, SampleDelay
from linkelf.blocks.noise import _noise_said_by_the_caller, _unplaced_block_noise, _unweighed_block_noise, _warn_noise_not_taken
from linkelf.blocks.optical import CwLaser, Eml, MicroRing, Photodetector, PmFiber, Reflections, SingleModeFiber
from linkelf.blocks.optical.common import _OpticalPower, _PowerReport, _electrical_run, _filtered
from linkelf.blocks.paths import (_is_rational, _voltage_sources, _zpks, clock_tones, jitter_levels, nonlinear_blocks, path_stages,
                                  pulse_filters, receiver_spectrum)
from linkelf.blocks.clock import ClockRecovery
from linkelf.blocks.receiver import (AdcQuantizer, DecisionFeedback, MlseDetector, SymbolFFE, decision_delay_refusal,
                                     wired_decision_delay)
from linkelf.blocks.stages import Decision, Filter, Source, TransferCurve
from linkelf.blocks.transmitter import JitterDoubleCountWarning, PamTransmitter
from linkelf.core.analysis import bb_detector as BB
from linkelf.core.analysis import patterns as PT
from linkelf.core.noise.jitter import FrequencyOffset, PeriodicJitter, SpreadSpectrum
from linkelf.core.noise.optical.laser import rin_density_per_hz
from linkelf.core.noise.optical.mpi import mpi_beat_phasors
from linkelf.core.noise.streams import pattern_noise_new
from linkelf.core.operators.distributions import BinnedPdf, pam_levels
from linkelf.core.operators.filters import zpk_response
from linkelf.core.signal.dsp import taps as E
from linkelf.core.signal.dsp.cdr import bb_transition_density
from linkelf.core.signal.dsp.detection import _interpolate
from linkelf.core.signal.optical.field import ELEMENTARY_CHARGE_C, SPEED_OF_LIGHT_M_S
from linkelf.core.types import Chunk, SettingUpdate, Stimulus, TimeBase
from linkelf.engines.statistical import candidate as CD
from linkelf.engines.statistical import walk as W
from linkelf.engines.statistical.engine import StatisticalEngine
from linkelf.engines.statistical.walk import precoding_off, precoding_stages, precoding_warning, _refuse_second_blocks
from linkelf.engines.base import _polarity_note

__all__ = ["PatternWindow", "PatternResult", "PatternClock", "LinearizedResult", "by_patterns", "pattern_walk", "linearized_walk",
           "PATTERN_LIMIT", "SEQUENCE_SYMBOLS", "SEQUENCE_PRECISION", "SEQUENCE_MAX_PASSES", "SEQUENCE_FLOOR", "TAIL_FRACTION",
           "WINDOW_TOLERANCE", "SMALL_SIGNAL", "ECHO_UI", "MIN_PERIOD", "FIT_LIMIT_UI"]

#: the largest de Bruijn pass, in symbols (patterns): 4^9 for PAM4, 2^18 for NRZ. About 2 million samples at 8 per UI, a few
#: seconds through an optical link; each step above it multiplies the pass by M
PATTERN_LIMIT = 4 ** 9
#: the symbols of the long random pass beyond :data:`PATTERN_LIMIT`
SEQUENCE_SYMBOLS = 1 << 17
#: the random pass is read again on independent symbols, pass after pass, while the symbol error ratio's standard error is above this
#: fraction of it: its 99 % band, +-2.6 times that, then no wider than a time-domain count's own of some 25 errors,
#: the counts the engines are compared on; on the pluggable at 12 pA/rtHz four seeds' figures scatter 44 % on one pass and 14 % read
#: to it, in two to six passes
SEQUENCE_PRECISION = 0.2
#: the most passes of :data:`SEQUENCE_SYMBOLS` (or ``sequence_symbols``) the random pass takes; past it the run's warnings say so
SEQUENCE_MAX_PASSES = 8
#: below this symbol error ratio the random pass is read once, its standard error reported: no count checks it (a time-domain run
#: of a billion bits counts to some 1e-9), and a margin read at a detector error ratio far above it does not move with rare patterns
SEQUENCE_FLOOR = 1e-9
#: the far cursors of a split window add up to at most this fraction of the main cursor; the default was set from the split's
#: measured error against the whole window
TAIL_FRACTION = 0.02
#: a cursor smaller than this fraction of the main one is outside the window
WINDOW_TOLERANCE = 1e-3
#: the transmitter's swing, relative, of the small-signal passes
SMALL_SIGNAL = 1e-4
#: a reflection pair whose round trip is at most this many UI is an echo, part of the signal; a longer one is MPI noise
ECHO_UI = 64
#: the shortest de Bruijn pass, in symbols: a small window's pass is lengthened (each of its patterns several times), so that the
#: symbols outside it, whose cursors are below the window's tolerance, vary and average out instead of repeating with the window
MIN_PERIOD = 4096
#: cursors fitted around the decision, to start with: precursors and postcursors, from the decision's own UI
_FIT = (32, 128)
#: the most cursors after the main one that the fit is widened to, where the link's response runs past the first range;
#: past it the run's warnings say what is left
FIT_LIMIT_UI = 1024
#: the linear tail of a split window is subtracted by its decisions' windows, a matrix, up to this many entries, and above it as a
#: convolution over the symbols
_TAIL_DIRECT = 1 << 26
#: a grown window's tail is convolved on a bin this many times finer than a split window's (the smallest spacing of the levels over
#: 4000, on which a cursor of 0.1 % of the main one is rounded by up to a quarter of itself)
_GROWN_TAIL_BINS = 16
#: a grown window's tail is built on a grid that rounds its cursors by at most this fraction of the tail's variance in all (many
#: equal cursors round the same way, so each must be resolved, not only their sum), then shared onto the tail's bin
_TAIL_RESOLVED = 0.002
#: the finest such grid, as a division of the tail's bin
_TAIL_FINEST = 1024
#: the cursors after the main one that a fit keeps room for, at least: nearer its last lag than this, the fit is moved onto the main
_FIT_ROOM = 16
#: the cursors before the main one that a fit which leaves more than the tolerance unexplained is read over once more, to find a
#: cursor that the 32 it keeps there do not hold
_FIT_PROBE_BEFORE = 128
#: the offsets a clock recovery's S-curve is given at (:class:`PatternClock`), the time-domain measurement's default grid
_S_OFFSETS = np.linspace(-0.5, 0.5, 41)
#: the step of a Mueller-Muller detector's slope at its lock, UI
_MM_STEP_UI = 0.005
#: the passes of the lock and the window read again at it, at most (:func:`_at_the_lock`)
_LOCK_PASSES = 3


@dataclass(frozen=True)
class PatternWindow:
    """The window of a pattern path and how its patterns were read.

    Attributes
    ----------
    pre, post : int
        The window: cursors from -pre (a later symbol) to post (an earlier one) around the decision's own symbol.
    exact_pre, exact_post : int
        The part read exactly; the rest is the linear tail.
    method : {"enumerate", "split", "sequence"}
        Every pattern of the whole window (a de Bruijn pass), the near part exact and the tail convolved on (a de Bruijn pass), or
        a long random pass.
    order : int
        The de Bruijn order; 0 for the random pass.
    n_samples : int
        The decisions averaged: every pattern of the exact part once with a de Bruijn pass, or several times when the pass is lengthened
        to :data:`MIN_PERIOD`.
    cursors_v : numpy.ndarray
        The small-signal cursors at the decision, per unit of symbol level, from -pre to post.
    tail_v : numpy.ndarray
        The far cursors taken as the tail.
    delay_ui : int
        The decision's delay behind the symbol it decides: the decision of UI k is symbol k - ``delay_ui``. Below 0 when the
        sampler's ``phase_samples`` counts past the link's own delay, so that its UI 0 decides a later symbol; the DFE is fed the
        symbols sent at this delay either way.
    fit : tuple of int
        The cursors the small-signal response was fitted over, before and after the main one: 32 and 128 about the
        decision's own UI to start with, widened and moved onto the main cursor where the link's response runs past that, or as
        ``span_ui`` gives it after the main one; before it, widened to hold the cursors a fit finds there.
    left_sum : float
        What the window leaves out within the fit: the sum of the magnitudes of the fitted cursors outside the window, over the main
        cursor. A de Bruijn pass's window is grown until it is at most the window's tolerance; a random pass realizes every cursor.
    left_rms : float
        The same cursors' root of the sum of squares, over the main cursor.
    unexplained_rms : float
        The part of the small-signal response the fitted cursors do not explain, as an RMS over the main cursor (the fit's residual
        over the RMS of the symbols' levels): cursors past the fit, and what a curve or a quantizer bends even at a small signal.
    beyond_sum : float
        The sum of the magnitudes of the cursors of at least the window's tolerance that a fit to :data:`FIT_LIMIT_UI` found past a
        span given with ``span_ui``, over the main cursor; 0 with no span given (the fit is widened to hold them) and where that fit
        was not needed.
    grown : bool
        The window was grown past the cursors of the tolerance each, to take the fitted cursors it left out as its linear tail
        (``left_sum`` was above the tolerance). The tail of such a window is convolved on a bin a sixteenth of a split window's,
        its cursors resolved on a finer grid first (to 0.2 % of the tail's variance), so that many cursors of a few bins each do
        not all round the same way.
    limited : bool
        The fit ends where the response has not, or may not have: a cursor of at least the window's tolerance at its first or last
        lags, or past a span given, or a fit at :data:`FIT_LIMIT_UI` that leaves more than the tolerance unexplained.
    """

    pre: int
    post: int
    exact_pre: int
    exact_post: int
    method: str
    order: int
    n_samples: int
    cursors_v: np.ndarray = field(repr=False)
    tail_v: np.ndarray = field(repr=False)
    delay_ui: int
    fit: tuple = _FIT
    left_sum: float = 0.0
    left_rms: float = 0.0
    unexplained_rms: float = 0.0
    beyond_sum: float = 0.0
    limited: bool = False
    grown: bool = False

    @property
    def size(self) -> int:
        return self.pre + 1 + self.post

    @property
    def exact_size(self) -> int:
        return self.exact_pre + 1 + self.exact_post


@dataclass
class PatternResult:
    """What the pattern path found (:func:`pattern_walk`).

    Attributes
    ----------
    margin_db : float
        The worst side of the worst eye: its distance to the threshold over the interference and noise at the detector error
        ratio, in dB (``margins``). For a linear link it is the channel operating margin. -inf where a side's threshold lies at or
        past its level.
    ser, ber : float
        The symbol and bit error ratios, the average of each pattern's error probability; one bit per error to a neighbouring
        level (Gray coding). At the detector: on a link that precodes, not the decoded error ratios.
    ser_error : float
        The standard error of ``ser`` from a random pass's finite sample, over every pass read; 0 with a de Bruijn pass.
    levels_v : numpy.ndarray
        Each level's mean decision sample, as the decision device sees it: on a link that inverts, after the receiver corrected the
        polarity, so the levels rise with the symbol and can be given to a slicer.
    thresholds_v : numpy.ndarray
        The slicer's thresholds, on the same axis.
    level_ser : numpy.ndarray
        The symbol error ratio given each level.
    margins : LevelMargins
    pdfs : list of BinnedPdf
        Each level's PDF, on one grid, each summing to its share.
    pdf : BinnedPdf
        Their sum: the decision's PDF.
    window : PatternWindow
    budget : dict
        RMS at the decision of each noise term, one value per level, in V: ``thermal``, ``tx``, ``shot``, ``rin``, ``phase``, ``rj``
        (the random jitter's: the sampling instant's, and a transmitter's symbol by symbol, the spread of each symbol's own error), ``tx_dd`` (with a transmitter's jitter: the dual-Dirac of the symbols beyond the exact block, the spread of their two
        points), ``mpi`` (the interference's), ``tail`` (the linear tail's), ``adc`` (an ADC's quantization error
        through the Rx FFE, LSB sqrt(sum c_i^2 / 12): a bounded term, not in the Gaussian; 0 with no ADC that quantizes).
    samples : dict
        Per decision: ``values`` (noiseless, shape (n, J) with J the jitter's instants), ``sigma`` (its Gaussian noise),
        ``level``, ``symbols`` (its window, the exact part); and, every decision alike, ``uniform``: the half-widths |c_i| LSB / 2 of the
        uniform errors an ADC's quantization puts on it beside the Gaussian (empty with no ADC that quantizes);
        ``jitter``: a transmitter's jitter beyond the Gaussian, each symbol of the reach by its own distribution
        (:class:`~linkelf.core.analysis.patterns.JitterTerms`; None where none is).
    warnings : tuple of str
    label : str
        ``"patterns"``.
    clock : PatternClock or None
        With a clock recovery on the link: where it locks, its detector's gain and the jitter it leaves, which the
        decisions above are read with; None otherwise.
    tx_jitter : dict or None
        With a transmitter's random or dual-Dirac jitter (the module notes, "The transmitter's jitter"): how its symbols
        were moved. ``mode`` (the transmitter's ``jitter_mode``), ``rj_ui`` and ``dd_ui`` (its sigma_RJ and A_DD), ``positions`` and
        ``edge_positions`` (the reach, first and last, about a decision's own symbol and about the symbol after an edge; a later symbol
        below 0), ``exact`` and ``edge_exact`` (the positions whose dual-Dirac is read exactly), ``step_ui`` (the slope passes' offset),
        ``passes`` (the passes run: ``plain``, ``code``, ``slope``), ``symbols`` (the symbols each pass ran),
        ``at_the_sampling_instant_ui``, ``(rj_ui, dd_ui)``: what the decisions took at the sampling instant, every sample alike;
        ``node_ui``, the hold's whole-sample spacing, ``model``, how the jitter beyond the exact block was taken, and ``mean_v``, each
        level's mean move under it. None otherwise.
    """

    margin_db: float
    ser: float
    ber: float
    ser_error: float
    levels_v: np.ndarray
    thresholds_v: np.ndarray
    level_ser: np.ndarray
    margins: PT.LevelMargins
    pdfs: list
    pdf: BinnedPdf
    window: PatternWindow
    budget: dict
    samples: dict = field(repr=False)
    warnings: tuple = ()
    label: str = "patterns"
    clock: object = None
    tx_jitter: dict | None = None


class PatternClock(NamedTuple):
    """A clock recovery loop on the pattern path (:func:`pattern_walk`): its lock, its detector's gain, the jitter it
    leaves.

    Attributes
    ----------
    detector : str
        ``"mm"`` (Mueller-Muller) or ``"bb"`` (bang-bang).
    lock_ui : float
        The lock point on the loop's phase axis, in UI from the sampler's ``phase_samples``, positive later: the falling zero of the
        detector's S-curve nearest 0. Every decision of the result is read there.
    gain : float
        Minus the S-curve's slope at the lock: V per UI for the Mueller-Muller detector, per UI for the bang-bang one (read with the
        jitter at its edges at its operating point, a transmitter's on the curve as its symbols move), what a
        :class:`~linkelf.blocks.clock.base.ClockRecovery`'s ``pd_gain`` stands for. The loop runs at its gains times this over
        ``pd_gain``.
    given : bool
        The lock and gain were given (``clock=``), not read from the patterns.
    offsets_ui, mean : numpy.ndarray
        The S-curve, the mean detector output at each offset, as the time-domain measurement gives it
        (:func:`~linkelf.engines.timedomain.s_curve.measure_s_curve`, decisions known): the Mueller-Muller detector's over the
        noiseless pass; the bang-bang detector's with the noise at its edges and the jitter there at its operating point. Empty when
        the lock and gain were given.
    edge_curve : BbEdgeCurve or None
        A bang-bang detector's curve from the patterns with the noise at its edge samples and no jitter of the sampling instant
        (:func:`~linkelf.core.analysis.bb_detector.bb_readout` reads it with any): a transmitter's random and dual-Dirac jitter are in
        it, its symbols moved by their own offsets; None otherwise.
    operating : BbOperatingPoint or None
        A bang-bang loop's operating point (:func:`~linkelf.core.analysis.clock_path.bb_operating_point`): its gain, residual and
        hunting solved together; None for a Mueller-Muller loop.
    interpolator : InterpolatorJitter or None
        What the loop's phase interpolator adds (:func:`~linkelf.core.analysis.clock_path.interpolator_jitter`); None with none.
    input_ui : tuple
        ``(rj_ui, dd_ui)``: the random jitter (RMS) and the dual-Dirac amplitude on the clocks, the transmitter's and the sampler's
        (:func:`~linkelf.blocks.paths.jitter_levels`), before the loop.
    jitter_ui : tuple
        ``(rj_ui, dd_ui)`` at the sampling instants, the loop's, a transmitter's included: the decisions take the transmitter's own
        random and dual-Dirac jitter symbol by symbol and the rest at the sampling instant (:attr:`PatternResult.tx_jitter`).
    """

    detector: str
    lock_ui: float
    gain: float
    given: bool
    offsets_ui: np.ndarray
    mean: np.ndarray
    edge_curve: object
    operating: object
    interpolator: object
    input_ui: tuple
    jitter_ui: tuple


@dataclass
class LinearizedResult:
    """The linearized screen (:func:`linearized_walk`): the pulse path's result on the small-signal response.

    Attributes
    ----------
    walk : WalkResult
        The pulse path's result.
    ser, ber : float
        From its PDF at the eye's half height, (2 (L - 1) / L) P(n < -A_s), and one bit per error.
    pulse_v : numpy.ndarray
        The small-signal pulse at the output of the last nonlinear block, per unit of symbol level, from the symbol's start.
    cut : str
        That block.
    warnings : tuple of str
        The screen's own note that it is approximate, then a precoded link's, the walk's and what the screen leaves out of the
        transmitter; a run's provenance carries them.
    label : str
        ``"linearized"``: approximate, the signal-signal beating and the curves' compression left out.
    """

    walk: object
    ser: float
    ber: float
    pulse_v: np.ndarray = field(repr=False)
    cut: str
    warnings: tuple = ()
    label: str = "linearized"


# ------------------------------------------------------------------ what the path takes and the quiet link

def by_patterns(link) -> bool:
    """Whether the statistical engine takes ``link`` by its patterns: a curve of it is not linear
    (:func:`~linkelf.blocks.paths.nonlinear_blocks`).

    Examples
    --------
    >>> from linkelf.blocks import ConvolutionFIR, Link, PamTransmitter, Sampler
    >>> from linkelf.blocks.stages import TransferCurve
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=1)
    >>> fir = ConvolutionFIR("drv", [1.0], tb)
    >>> link = Link.chain(PamTransmitter("tx", tb), fir, Sampler("smp", tb, phase_samples=0.0))
    >>> by_patterns(link), by_patterns(link.replace("drv", fir.with_curve(TransferCurve.compression(input_1db_v=0.5, source="sheet"))))
    (False, True)
    """
    return bool(nonlinear_blocks(link))


@dataclass(frozen=True)
class _Plan:
    tx: str
    sampler: str
    after: tuple                       # the through path from the sampler on, the sampler first
    ffes: tuple
    dfe: str | None
    pd: str | None
    cut: str                           # the last nonlinear block on the through path
    light: str | None                  # the source of light
    modulator: str | None = None       # the block whose output is the modulated field
    cdr: str | None = None             # the clock recovery, wired to the sampler by its timing route
    negate: bool = False               # the receiver corrects the polarity: its DSP reads the signal negated
    fit: tuple = _FIT                  # the lags the small-signal response is fitted over, before and after lag 0


def _unwired(name: str) -> str:
    """Why the pattern path refuses a clock recovery with no timing route: it runs the loop as the time-domain engine wires it.

    Examples
    --------
    >>> _unwired("cdr")[:60]
    'cdr: a clock recovery on a link taken by its patterns is the'
    """
    return (f"{name}: a clock recovery on a link taken by its patterns is the loop the time-domain engine runs, so it is wired as that "
            f"engine wires it: a timing route to the through path's sampler (link.add_route({name!r}, sampler, 'timing', latency_ui)) "
            "and a Sampler(timing_input=True); or take it off the link")


def _wired_loop(link, route, sampler: str, dfe: str | None, tx) -> None:
    """The checks of a clock recovery's wiring the time-domain engine makes, and what the pattern path reads of it:
    a route to the through path's sampler with its ``timing_input``, the loop's latency, a slicer to observe (a DFE), a bang-bang
    detector's edge samples, a declared decision delay that is the wiring's (the Rx FFEs' cursors before the slicer; any detector), the transmitter's levels."""
    cdr = link.blocks[route.source]
    smp = link.blocks[sampler]
    if not isinstance(cdr, ClockRecovery):                        # read through the clock recovery's contract
        raise NotImplementedError(f"{cdr.name}: a {type(cdr).__name__} is not a clock recovery; it has no S-curve from the patterns")
    pd = cdr.phase_detector
    if not (pd.edge_samples or pd.reads_slicer_input):           # a detector of a later model's that reads neither
        raise NotImplementedError(f"{cdr.name}: a {pd.label} detector has no S-curve from the patterns")
    if route.target != sampler:
        raise ValueError(f"the timing route of {cdr.name!r} goes to {route.target!r}, not to the through path's sampler {sampler!r}")
    if not smp.timing_input:
        raise ValueError(f"sampler {sampler!r} needs timing_input=True to take a CDR's phase")
    if route.latency_ui is not None and int(route.latency_ui) != cdr.latency_ui:
        raise ValueError(f"route latency {route.latency_ui} UI differs from the CDR's latency_ui {cdr.latency_ui}")
    through = list(link.through)
    observe = cdr.observe or through[-1]
    if getattr(link.blocks.get(observe), "takes_decisions", False):
        raise ValueError(f"the CDR observes {observe!r}, which decodes the decisions; a CDR reads the slicer's own: give it observe= "
                         "the block that decides")
    if dfe is None or observe != dfe:
        held = "the link has no slicer" if dfe is None else f"it observes {observe!r}"
        raise ValueError(f"{cdr.name}: a clock recovery reads the slicer's decisions (a DecisionFeedback after the sampler), and {held}")
    if int(cdr.n_levels) != int(tx.n_levels):
        raise ValueError(f"{cdr.name}: its n_levels ({cdr.n_levels}) is not the transmitter's ({tx.n_levels}), so its detector would "
                         "read the decisions at other levels")
    if pd.edge_samples and not smp.edge_samples:
        raise ValueError(f"a {pd.label} CDR needs edge samples: Sampler({sampler!r}, edge_samples=True)")
    why = decision_delay_refusal(cdr, link, sampler, dfe)        # the decisions' delay is the wiring's, any detector
    if why:
        raise ValueError(why)


def _plan(link) -> _Plan:
    through = list(link.through)
    if link.aggressors:
        raise NotImplementedError("crosstalk on a link that is not linear is not taken by its patterns: the aggressors' symbols "
                                  "would join the window; run it in the time domain")
    route = None
    if link.routes or link.adapters:
        timing = [r for r in link.routes if r.setting == "timing" and isinstance(link.blocks.get(r.source), ClockRecovery)]
        if len({r.source for r in timing}) > 1:                     # a second loop: one clock recovery is read
            _refuse_second_blocks(link, paths=path_stages(link, curves="any"), kinds=("clock recovery",))
        if link.adapters or len(timing) != 1 or len(link.routes) != 1:
            raise NotImplementedError("a loop that runs during a time-domain run has no place in a pattern's noiseless pass: settle it "
                                      "first (a clock recovery's own timing route to the sampler is taken)")
        route = timing[0]                                           # the clock recovery's own loop
    for n, b in link.blocks.items():                                # before the sampler that would wait for it
        if isinstance(b, ClockRecovery) and (route is None or n != route.source):
            raise NotImplementedError(_unwired(n))
    for n, b in link.blocks.items():
        if isinstance(b, MlseDetector):
            raise NotImplementedError(f"{n}: a sequence detector on a link that is not linear is not modelled by its patterns")
        timed = getattr(b, "timing_input", False) and (route is None or n != route.target)
        if getattr(b, "taps_input", False) or timed or getattr(b, "setting_input", False):
            raise NotImplementedError(f"{n} waits for a loop's settings, which a noiseless pass does not send")
    # one transmitter, sampler and slicer, which it reads; it runs every Rx FFE after the sampler and takes their taps together
    _refuse_second_blocks(link, paths=path_stages(link, curves="any"), kinds=("transmitter", "sampler", "slicer"))
    smp = [n for n in through if any(isinstance(s, Decision) and s.acts == "sample" for s in link.blocks[n].stages())]
    if not smp:
        raise ValueError("a link needs a sampler to reach a decision")
    after = tuple(through[through.index(smp[0]):])
    tx = through[0]
    if not isinstance(link.blocks[tx], PamTransmitter):
        raise NotImplementedError(f"{tx}: the pattern path scales a PamTransmitter's swing for its small-signal response")
    ffes = tuple(n for n in after if isinstance(link.blocks[n], SymbolFFE))
    dfes = [n for n in after if isinstance(link.blocks[n], DecisionFeedback)]
    for n in dfes:
        W._refuse_slicer_comparators(link.blocks[n])                 # its comparators, the time domain's
    pds = [n for n in through if isinstance(link.blocks[n], Photodetector) and not link.blocks[n].bypass]
    bent = [n for n in nonlinear_blocks(link) if n in through]
    if not bent:
        raise ValueError("every curve of this link is linear: it is walked by its pulse")
    if through.index(bent[-1]) > through.index(smp[0]):
        raise NotImplementedError(f"{bent[-1]}: a curve after the sampler is not modelled")
    light = next((n for n in [*(x for c in link.feeds.values() for x in c), *through] if isinstance(link.blocks[n], (CwLaser, Eml))), None)
    modulator = next((n for n in through if getattr(link.blocks[n], "output_domain", "") == "field"), None)
    if route is not None:
        _wired_loop(link, route, smp[0], dfes[0] if dfes else None, link.blocks[tx])
    return _Plan(tx, smp[0], after, ffes, dfes[0] if dfes else None, pds[-1] if pds else None, bent[-1], light, modulator,
                 None if route is None else route.source)


#: the seed of every noiseless pass (:func:`_td_pass`), whose generators (:func:`_quiet`) draw an echo's random phase
_PASS_SEED = 0


def _quiet(conf, plan: _Plan, delay_ui=None):
    """The configuration with every block quiet, the ADC as its linear view, the long reflections' copies left out (their MPI is
    noise), the DFE fed the symbols sent, and the sampler moved by any change of the transmitter's hold delay (none,
    the delay the same with jitter or without).

    An echo whose phase is ``"random"`` is given the number its block draws in a noiseless pass (the time-domain engine's generator of
    that block at :data:`_PASS_SEED`), so the noiseless field, the field's impulse response and the echo's field response take one
    draw: the link the patterns describe is one realization, its echo's phase part of it, and its noise is that
    link's.

    A modulator's own optical output filter (``optical_bandwidth_hz`` of a :class:`~linkelf.blocks.optical.MachZehnder` or an
    :class:`~linkelf.blocks.optical.Eml`) runs as a block of its own after it, :class:`_ModulatorFilter`, the modulator with none:
    every sample of a pass is as before, the field recorded at the modulator is its curve's, which the laser's noise
    rides on, and :func:`_field_impulse` from there starts with the filter.

    A clock recovery and its timing route are taken off, and the sampler samples at its own phase (``timing_input`` and its edge
    samples off): the loop is read from the pass, not run in it.

    A polarization-maintaining fiber whose birefringent phase is ``"random"`` is given the number the noiseless pass draws for it (the
    quiet link's generator of that block at :data:`_PASS_SEED`), so the pass is as before, to the bit, and the field's impulse
    response of two components (:func:`_field_impulse`) takes the same draw."""
    from linkelf.engines.timedomain.engine import _run_generators

    link = conf.link
    blocks = {n: b.quiet() for n, b in link.blocks.items()}
    routes = list(link.routes)
    if plan.cdr is not None:                                          # the loop off the pass
        del blocks[plan.cdr]
        routes = [r for r in routes if r.source != plan.cdr]
        blocks[plan.sampler] = dataclasses.replace(blocks[plan.sampler], timing_input=False, edge_samples=False)
    generators = None
    for n, b in link.blocks.items():
        if isinstance(b, Reflections):
            fs = 1 / b.timebase.dt_s
            echoes = tuple(k for k, p in enumerate(b.pairs) if (b.copied is None or k in b.copied)
                           and p.delay_s * fs <= ECHO_UI * b.timebase.samples_per_ui)
            pairs = b.pairs
            if any(pairs[k].phase_rad == "random" for k in echoes):
                if generators is None:
                    generators = _run_generators(link, _PASS_SEED)[1]
                draws = b.init_state(b.timebase, generators[n])["draws"]
                pairs = tuple(dataclasses.replace(p, phase_rad=float(draws[k])) if k in echoes and p.phase_rad == "random" else p
                              for k, p in enumerate(pairs))
            blocks[n] = dataclasses.replace(b, pairs=pairs, copied=echoes)
        if getattr(b, "adc", None) is not None:
            blocks[n] = b.with_settings(n_bits=None)
    shift = int(link.blocks[plan.tx].delay_samples) - int(blocks[plan.tx].delay_samples)
    smp = blocks[plan.sampler]
    blocks[plan.sampler] = smp.with_settings(phase_samples=float(smp.phase_samples) - shift)
    if plan.dfe is not None:
        # a pass reads nothing of the DFE: :func:`_decide` steps it over the recorded waveform, fed the symbols at the window's delay.
        # A delay below 0 (decisions that lead their symbols: the sampler's phase counts past the link's own delay) is given there
        known = None if delay_ui is None else max(int(delay_ui), 0)
        blocks[plan.dfe] = dataclasses.replace(blocks[plan.dfe], feedback="known", known_delay_ui=known)
    through = tuple(link.through)
    mod = blocks.get(plan.modulator) if plan.modulator is not None else None
    if getattr(mod, "optical", None) is not None:                     # its own optical output filter, a block after it
        own = _ModulatorFilter(f"{mod.name}.optical", mod.timebase, mod.optical)
        blocks[plan.modulator] = dataclasses.replace(mod, optical_bandwidth_hz=None)
        blocks[own.name] = own
        at = through.index(plan.modulator) + 1
        through = (*through[:at], own.name, *through[at:])
    quiet = dataclasses.replace(link, blocks=blocks, through=through, aggressors=list(link.aggressors), routes=routes)
    drawn = [n for n, b in blocks.items() if isinstance(b, PmFiber) and b.birefringent_phase_rad == "random"]
    for n, b in blocks.items():
        if isinstance(b, SingleModeFiber) and b.pmd_ps_per_sqrt_km and b.mean_dgd_ps > 0:
            raise NotImplementedError(f"{n}: a fiber whose PMD is drawn runs in the time domain; state its DGD (dgd_ps) here")
    if drawn:                                                         # the pass's own draw, held
        gens = _run_generators(quiet, _PASS_SEED)[1]
        held = {n: dataclasses.replace(blocks[n], birefringent_phase_rad=float(blocks[n].init_state(blocks[n].timebase, gens[n])["delta"]))
                for n in drawn}
        quiet = dataclasses.replace(quiet, blocks={**blocks, **held}, aggressors=list(quiet.aggressors), routes=list(quiet.routes))
    return dataclasses.replace(conf, link=quiet), shift


@dataclass
class _ModulatorFilter(_OpticalPower, Block):
    """A modulator's own optical output filter as a block of its own, after the modulator's curve.

    The modulator gives E_curve(t) sqrt(1 + n(t)) exp(j phi(t)), its curve's field with the laser's noise on it, and then filters
    that field (:meth:`MachZehnder.forward <linkelf.blocks.optical.MachZehnder.forward>`, :meth:`Eml.forward
    <linkelf.blocks.optical.Eml.forward>`): the noise crosses the filter. The pattern path's quiet link runs the modulator with no
    filter and this after it, the same filter object (``optical``, the modulator's :class:`~linkelf.blocks.linear.RationalFilter`)
    through the same code (its sections along the last axis, the state carried across chunks), so every sample after it is as the
    modulator gives it, and the field the noiseless pass records at the modulator is the curve's. Private to the pattern path."""

    name: str
    timebase: TimeBase
    optical: object = None
    views = frozenset({"process"})
    input_kinds = frozenset({"field"})
    output_kind = "field"
    input_domain = "field"
    output_domain = "field"

    def stages(self) -> tuple:
        return (Filter("optical", self.forward, form=self.optical.zpk, h=self.optical._h),)

    def forward(self, chunk: Chunk, state, settings: tuple = ()) -> ProcessResult:
        e, state = _filtered(self.optical, chunk.values, state)
        return ProcessResult(out=dataclasses.replace(chunk, values=e), state=state, consumed=chunk.n, observables=_PowerReport(e))


def _refuse_noise_before_curves(path, plan: _Plan) -> None:
    """Voltage noise that a curve with memory after it would bend: not modelled."""
    last = max(i for i, s in enumerate(path.steps) if s.block.name == plan.cut)
    early = sorted({d.source_id for i, d in _voltage_sources(path) if i <= last})
    if early:
        raise NotImplementedError(f"noise before a curve with memory after it is not taken by the patterns ({', '.join(early)}): declare it "
                                  "after the last curve, or run the link in the time domain")


# ------------------------------------------------------------------ passes through the time-domain engine

def _td_pass(conf, plan: _Plan, symbols, *, swing=1.0, cut=False):
    """One noiseless pass over ``symbols``: the sampler's input, and the photodiode's current and power (or the cut's output). With a
    photodiode, the modulator's output field; a ring's also its drive (its input) and the carrier its side chain gives it, which its
    propagator along the pass is built from (:func:`_ring_pass`)."""
    from linkelf.engines.timedomain.engine import TimeDomainEngine

    link = conf.link
    if swing != 1.0:
        tx = link.blocks[plan.tx]
        blocks = dict(link.blocks)
        blocks[plan.tx] = tx.small_signal(swing)
        conf = dataclasses.replace(conf, link=dataclasses.replace(link, blocks=blocks, aggressors=[], routes=[]))
    record = [Probe(plan.sampler, point="in", kind="waveform")]
    feed = None
    if plan.pd is not None:
        record += [plan.pd, Probe(plan.pd, "power_w"), Probe(plan.pd, point="in", kind="waveform")]
        if plan.modulator is not None:
            record.append(plan.modulator)
            if isinstance(link.blocks[plan.modulator], MicroRing) and f"{plan.modulator}.carrier" in link.feeds:
                feed = link.feeds[f"{plan.modulator}.carrier"][-1]
                record += [Probe(plan.modulator, point="in", kind="waveform"), feed]
    if cut:
        record.append(plan.cut)
    with _noise_said_by_the_caller():                # a block's noise not taken is said by the walk, of its own link, once
        r = TimeDomainEngine().run(conf, Stimulus("symbols", symbols=np.asarray(symbols)), int(np.size(symbols)), record=tuple(record),
                                   seed=_PASS_SEED, skip_ui=0)
    out = {"wave": r.values["inputs"][plan.sampler]}
    if plan.pd is not None:
        out["current"] = r.values["outputs"][plan.pd]
        out["power"] = r.values["observed"][plan.pd]["power_w"]
        out["field_rx"] = r.values["inputs"][plan.pd]
        if plan.modulator is not None:
            out["field_tx"] = r.values["outputs"][plan.modulator]
        if feed is not None:
            out["drive"] = r.values["inputs"][plan.modulator]
            out["carrier"] = r.values["outputs"][feed]
    if cut:
        out["cut"] = r.values["outputs"][plan.cut]
    return out


def _pattern_pass(conf, plan: _Plan, symbols, held: int, m: int):
    """:func:`_td_pass` over ``symbols`` with each record cut to the pattern's own samples, the ``symbols.size`` UIs after the
    transmitter's hold delay of ``held`` samples (none before it), so a mean over a record is the pattern's: the
    pass runs as many symbols more as the delay reaches into, and the records start at the first symbol's start. The screen's means
    (the photocurrent, the received power, a field's covariance, a ring's drive) read it."""
    s = np.asarray(symbols)
    if held <= 0:
        return _td_pass(conf, plan, s)
    got = _td_pass(conf, plan, np.r_[s, s[:-(-held // m)]])
    lo, hi = held, held + s.size * m
    return {k: (max(int(start), lo), np.asarray(a)[..., max(lo - int(start), 0):max(hi - int(start), 0)]) for k, (start, a) in got.items()}


def _decide(quiet_link, plan: _Plan, wave, symbols, *, tau_ui=0.0, through_dfe=True, delay_ui=0, until_ffe=False):
    """The receiver's blocks from the sampler on, stepped over a recorded waveform with the sampling instant moved by ``tau_ui``:
    the decision samples (the DFE's slicer input; with ``until_ffe`` the Rx FFE's input) by UI, from their first. A block that
    takes the decisions of the one before it (a precoding decoder) is passed over: its output is its input. With ``plan.negate`` the
    receiver corrects the polarity: from the first block after the sampler that is not an ADC (its first digital
    stage) on, its DSP reads the signal negated."""
    start, values = wave
    smp = quiet_link.blocks[plan.sampler]
    tb = smp.timebase
    x = Chunk(np.asarray(values), int(start), tb, "waveform", "V")
    rng = np.random.default_rng(0)
    negate = getattr(plan, "negate", False)
    for name in plan.after:
        b = quiet_link.blocks[name]
        settings = ()
        if getattr(b, "takes_decisions", False):
            continue
        if negate and name != plan.sampler and not isinstance(b, AdcQuantizer):
            x, negate = dataclasses.replace(x, values=-np.asarray(x.values)), False
        if until_ffe and (name in plan.ffes or isinstance(b, DecisionFeedback)):
            break
        if name == plan.sampler:
            b = b.with_settings(phase_samples=float(b.phase_samples) + tau_ui * tb.samples_per_ui)
        if isinstance(b, DecisionFeedback):
            if not through_dfe:
                break
            # the slicer UI k decides symbol k - delay_ui; a block's known delay is 0 or more, so decisions that lead their symbols
            # (a delay below 0) are fed the symbols from the lead on, at a delay of 0: the same pairing
            lead = max(-int(delay_ui), 0)
            b = dataclasses.replace(b, feedback="known", known_delay_ui=max(int(delay_ui), 0))
            settings = (SettingUpdate("known", np.asarray(symbols, dtype=np.int64)[lead:], 0),)
        r = b.runner()(x, b.init_state(tb, rng), settings) if settings else b.runner()(x, b.init_state(tb, rng))
        x = r.out
    if negate:                                                          # no digital stage after the sampler and its ADC
        return int(x.start), -np.asarray(x.values, dtype=float)
    return int(x.start), np.asarray(x.values, dtype=float)


def _jitter(quiet_link, plan, wave, symbols, ks, taps, rj_ui, dd_ui, step_ui, *, max_points=16, lock_ui=None):
    """Each decision's sampled jitter, as the sampler draws it: independent from UI to UI, so through the Rx FFE each tap's sample
    moves by its own. Random jitter through each sample's slope (first order): its variance at the decision. The dual-Dirac part
    exactly: each sample read at +-A_DD, the taps' two-point terms combined (those of the largest effect; the others at their mean).
    With ``lock_ui`` (a clock recovery's lock) the instants move about it.

    Returns the variance (n,) and the offsets (n, J) to add to the decision at no jitter, J equally likely."""
    c = np.ones(1) if taps is None else np.asarray(taps, dtype=float)
    idx = ks[:, None] - np.arange(c.size)[None, :]                     # the FFE's input of each tap, by UI

    def x_at(tau):
        k0, x = _decide(quiet_link, plan, wave, symbols, tau_ui=tau if lock_ui is None else lock_ui + tau, until_ffe=True)
        return x[idx - k0]

    var = np.zeros(ks.size)
    offsets = np.zeros((ks.size, 1))
    if rj_ui:
        slope = (x_at(step_ui) - x_at(-step_ui)) / (2 * step_ui)
        var = rj_ui ** 2 * np.sum((c[None, :] * slope) ** 2, axis=1)
    if dd_ui:
        base = x_at(0.0)
        up, down = c * (x_at(dd_ui) - base), c * (x_at(-dd_ui) - base)
        reach = np.max(np.abs(up - down), axis=0)
        n_exact = int(min(np.floor(np.log2(max_points)), c.size))
        chosen = np.argsort(reach)[::-1][:n_exact]
        rest = np.setdiff1d(np.arange(c.size), chosen)
        mean_rest = np.sum((up[:, rest] + down[:, rest]) / 2, axis=1) if rest.size else np.zeros(ks.size)
        signs = np.array(np.meshgrid(*[[0, 1]] * chosen.size, indexing="ij")).reshape(chosen.size, -1).T
        offsets = mean_rest[:, None] + np.stack([np.sum(np.where(s[None, :] == 0, up[:, chosen], down[:, chosen]), axis=1)
                                                 for s in signs], axis=1)
    return var, offsets


# ------------------------------------------------------------------ the small-signal response and the window

def _lagged(levels, first, n, lags) -> np.ndarray:
    """Columns a[k - j] for k = first .. first + n - 1 and each lag j."""
    k = first + np.arange(n)
    return np.stack([levels[k - j] for j in lags], axis=1)


def _noisy(tx) -> bool:
    """Whether the transmitter adds noise of its own: ``snr_tx_db`` or ``noise_rms_v`` given, and an RMS above 0."""
    return bool(tx.has_tx_noise and float(tx.tx_noise_rms_v))


def _dsp_shapes(tx) -> bool:
    """Whether the transmit DSP stands between the symbols' small-signal response and the response from where the transmitter's
    noise enters: a Tx FFE other than one tap of 1, a 2D LUT, a memoryless DPD acting, or a level table that is not
    equally spaced. The time domain adds the noise to the per-UI output after all of them (and after the DAC, which the small-signal
    passes leave out), so with any of them the noise has a response of its own (:func:`_after_dsp`); without, the symbols' is it."""
    return bool(tx.tx_ffe.is_lut or tx.dpd_on or not tx.equal_levels
                or not np.array_equal(np.asarray(tx.ffe_taps, dtype=float), np.ones(1)))


def _after_dsp(quiet, plan: _Plan):
    """The quiet configuration whose small-signal response is the one from the transmitter's per-UI output after its DSP, where the
    time domain adds its noise, to the decision: its transmitter with the transmit DSP taken out (the Tx FFE one tap
    of 1, no 2D LUT, memoryless DPD, DAC or precoder, the levels equally spaced) and all else as it is (its swing, hold, edge and a
    driver's DDJ, so its hold's delay too, and every block after it), so the response is read at the same operating point, the small
    swing about the drive's zero. The configuration itself where the DSP does not shape the response (:func:`_dsp_shapes`): no extra
    pass, every result as before."""
    tx = quiet.link.blocks[plan.tx]
    if not _dsp_shapes(tx):
        return quiet
    plain = dataclasses.replace(tx, ffe=None, ffe_taps=(1.0,), floating_banks=(), n_fixed=None, dpd=None, dac=None, levels=None,
                                precoder=None)
    blocks = {**quiet.link.blocks, plan.tx: plain}
    link = dataclasses.replace(quiet.link, blocks=blocks, aggressors=list(quiet.link.aggressors), routes=list(quiet.link.routes))
    return dataclasses.replace(quiet, link=link)


def _dsp_taps(tx, n_levels, *, n_symbols=4096, seed=7) -> np.ndarray:
    """The transmit DSP's small-signal taps: the change of its per-UI output, over its swing, per unit of symbol level
    by lag, read from its own code (:meth:`PamTransmitter.transmit_dsp
    <linkelf.blocks.transmitter.PamTransmitter.transmit_dsp>`) at the small-signal passes' swing as :func:`_small_signal` reads the
    link: two runs, one with the symbols mirrored (a level table's negated), so the even orders cancel. The Tx FFE's taps (a 2D LUT's
    linear part, as :meth:`~linkelf.blocks.transmitter.PamTransmitter.small_signal` takes it) times a memoryless DPD's slope there;
    the linearized screen's stand-in transmitter carries them (:func:`linearized_walk`)."""
    small = tx.small_signal(SMALL_SIGNAL)
    sym = np.random.default_rng(seed).integers(0, n_levels, n_symbols)
    if tx.equal_levels:
        lev = pam_levels(n_levels)
        d = small.transmit_dsp(sym).drive_v - small.transmit_dsp(n_levels - 1 - sym).drive_v
    else:
        lev = tx.level_table
        d = small.transmit_dsp(sym).drive_v - tx.small_signal(-SMALL_SIGNAL).transmit_dsp(sym).drive_v
    d = np.asarray(d, dtype=float) / (2 * SMALL_SIGNAL * float(tx.amplitude_v))
    lags = np.arange(np.size(tx.ffe_taps))
    first = int(lags[-1])                                     # from rest: the first full window
    g, *_ = np.linalg.lstsq(_lagged(lev[sym], first, sym.size - first, lags), d[first:], rcond=None)
    return g


def _small_signal(quiet, plan: _Plan, n_levels, *, cut=False, n_symbols=6144, seed=7, until_ffe=False, tx_noise=False):
    """The cursors at the decision (before the DFE) per unit of symbol level, from two passes of a small swing, one with the symbols
    mirrored, so the even orders cancel; with ``cut``, also the full-rate pulse at the last nonlinear block's output; with
    ``until_ffe``, the cursors at the sampler (the Rx FFE's input) instead. With ``tx_noise``, also the same from the transmitter's
    per-UI output after its DSP, where its noise enters: ``"h_tx"`` (and with ``cut`` ``"pulse_tx"``), per unit of
    symbol level of the transmitter with its DSP taken out (:func:`_after_dsp`), two passes more where the DSP shapes the response,
    else the symbols' own (the same arrays)."""
    tb = quiet.link.blocks[plan.sampler].timebase
    m = tb.samples_per_ui
    fir_ui = max([int(np.ceil(np.size(getattr(b, "taps", None) if getattr(b, "taps", None) is not None else 0) / m))
                  for b in quiet.link.blocks.values()] + [0])
    smp_ui = int(np.ceil(float(quiet.link.blocks[plan.sampler].phase_samples) / m))
    fit = plan.fit                                         # the lags fitted, before and after lag 0
    n_symbols = max(int(n_symbols), 6 * (fit[0] + fit[1] + 1))          # a wider fit reads more symbols; the first range as before
    warm = max(fit[1], 0) + smp_ui + fir_ui + 64
    sym = np.random.default_rng(seed).integers(0, n_levels, n_symbols + 2 * warm)
    tx = quiet.link.blocks[plan.tx]
    eps = SMALL_SIGNAL
    plus = _td_pass(quiet, plan, sym, swing=eps, cut=cut)
    if tx.equal_levels:
        lev = pam_levels(n_levels)
        minus = _td_pass(quiet, plan, n_levels - 1 - sym, swing=eps, cut=cut)
        k0m, ym = _decide(quiet.link, plan, minus["wave"], n_levels - 1 - sym, through_dfe=False, until_ffe=until_ffe)
    else:                                                  # a level table: per unit of its levels, the second pass negated
        lev = tx.level_table
        minus = _td_pass(quiet, plan, sym, swing=-eps, cut=cut)
        k0m, ym = _decide(quiet.link, plan, minus["wave"], sym, through_dfe=False, until_ffe=until_ffe)
    k0p, yp = _decide(quiet.link, plan, plus["wave"], sym, through_dfe=False, until_ffe=until_ffe)
    n = min(yp.size, ym.size)
    d = (yp[:n] - ym[:n]) / (2 * eps)
    lags = np.arange(-fit[0], fit[1] + 1)
    first = max(warm, k0p + max(fit[1], 0))
    count = min(k0p + n - max(fit[0], 0), sym.size - max(fit[0], 0)) - first
    a = _lagged(lev[sym], first, count, lags)
    h, *_ = np.linalg.lstsq(a, d[first - k0p: first - k0p + count], rcond=None)
    out = {"lags": lags, "h": h, "residual": float(np.sqrt(np.mean((a @ h - d[first - k0p: first - k0p + count]) ** 2))),
           "rows": int(count), "fit": tuple(fit), "level_rms": float(np.sqrt(np.mean(np.square(lev[sym[first: first + count]]))))}
    if cut:
        (cs, cp), (_, cm) = plus["cut"], minus["cut"]
        c = (np.asarray(cp, dtype=float) - np.asarray(cm, dtype=float)) / (2 * eps)
        k_cut = max(fit[1], 0) + fir_ui + 16
        pulse = np.zeros(k_cut * m)
        cl = np.arange(0, k_cut)
        rows = np.arange(warm + k_cut, sym.size - warm)
        for phase in range(m):
            at = rows * m + phase - int(cs)
            ok = at < c.size
            hp, *_ = np.linalg.lstsq(_lagged(lev[sym], int(rows[0]), int(np.count_nonzero(ok)), cl), c[at[ok]], rcond=None)
            pulse[cl * m + phase] = hp
        out["pulse"] = pulse
    if tx_noise:                                            # from where the transmitter's noise enters
        own = _after_dsp(quiet, plan)
        noise = out if own is quiet else _small_signal(own, plan, n_levels, cut=cut, n_symbols=n_symbols, seed=seed, until_ffe=until_ffe)
        out["h_tx"] = noise["h"]
        if cut:
            out["pulse_tx"] = noise["pulse"]
    return out


def _unexplained(ss, main) -> float:
    """The part of a small-signal response its fitted cursors do not explain, as an RMS over the main cursor: the fit's residual
    over the RMS of the symbols' levels. Cursors past the fit's lags leave that much (on independent symbols a cursor c adds c^2
    times the levels' mean square to the residual's), and so does what a curve or a quantizer bends even at a small signal."""
    return float(ss["residual"]) / (float(ss.get("level_rms", 1.0)) * main) if main else 0.0


def _seen(ss, window_tolerance) -> float:
    """The size, over the main cursor, from which a fitted cursor is one of the link's and not the fit's own scatter: the window's
    tolerance, or 5 standard errors of a fitted cursor where the fit leaves a part unexplained (a cursor outside the fit's lags
    leaves a residual r, and each of the fit's cursors then scatters by r over the root of the fit's rows)."""
    h = ss["h"]
    main = float(np.max(np.abs(h)))
    scatter = _unexplained(ss, main) / math.sqrt(max(int(ss.get("rows", 6144)), 1))
    return max(float(window_tolerance), 5.0 * scatter)


def _ends(ss, window_tolerance, *, seen=None) -> tuple:
    """Whether a fitted small-signal response may run on before its fit and after it: a cursor of at least the window's tolerance
    (``seen``: of that size instead, :func:`_seen`) at the fit's first lags; a cursor of the tolerance at its last lags, or the
    main cursor within :data:`_FIT_ROOM` of them."""
    h, lags, fit = ss["h"], ss["lags"], ss.get("fit", _FIT)
    j0 = int(np.argmax(np.abs(h)))
    main, delay = abs(h[j0]), int(lags[j0])
    head = bool(np.any(np.abs(h[: _FIT_ROOM // 4]) >= (window_tolerance if seen is None else seen) * main))
    tail = bool(np.any(np.abs(h[-_FIT_ROOM // 2:]) >= window_tolerance * main)) or fit[1] - delay < _FIT_ROOM
    return head, tail


def _window(ss, *, n_levels, n_dfe, exact, limit, tail_fraction, window_tolerance, method) -> PatternWindow:
    """The window of a small-signal response (:class:`PatternWindow`; the module notes, step 1 and "The window and what it leaves
    out")."""
    lags, h = ss["lags"], ss["h"]
    fit = ss.get("fit", _FIT)
    j0 = int(np.argmax(np.abs(h)))
    main = abs(h[j0])
    delay = int(lags[j0])
    c = lags - delay                                                   # cursor of each lag
    big = np.flatnonzero(np.abs(h) >= window_tolerance * main)
    pre = int(max(0, -c[big].min()))
    post = int(max(n_dfe, c[big].max()))
    pre, post = min(pre, fit[0] + delay), min(post, fit[1] - delay)
    # the sum of what a window may leave out: what one cursor may be, the default at least (a tighter tolerance
    # brings more cursors in; the fit's own floor, some 1e-9 of the main cursor each, is not a cursor left out)
    left_tolerance = max(float(window_tolerance), WINDOW_TOLERANCE)

    def left(pre, post):
        out = np.abs(h[(c < -pre) | (c > post)])
        return float(np.sum(out)) / main, float(np.sqrt(np.sum(out ** 2))) / main

    def build(pre, post, keep=None) -> PatternWindow:
        """The window of ``pre`` and ``post`` cursors; ``keep``: its exact part as a first window had it, the rest its tail."""
        full = h[(c >= -pre) & (c <= post)]
        cursors = np.zeros(pre + 1 + post)
        cursors[c[(c >= -pre) & (c <= post)] + pre] = full

        def far(ep, eq):
            inside = np.zeros(cursors.size, dtype=bool)
            inside[pre - ep: pre + eq + 1] = True
            return cursors[~inside]

        n_full = pre + 1 + post
        if keep is not None:
            ep, eq = keep
        elif exact is not None:                                             # the exact part as given
            ep, eq = (int(exact[0]), int(exact[1])) if np.ndim(exact) else (min(pre, int(exact) // 2), None)
            if eq is None:
                eq = min(post, int(exact) - 1 - ep)
            ep, eq = min(ep, pre), max(min(eq, post), min(n_dfe, post))
        elif method in ("auto", "enumerate") and (n_levels ** n_full <= limit or method == "enumerate"):
            ep, eq = pre, post                                              # every pattern of the window
        else:                                                               # the largest exact part within the limit, the largest cursors first
            ep, eq = 0, min(n_dfe, post)
            while n_levels ** (ep + eq + 2) <= limit and (ep < pre or eq < post):
                nxt_pre = abs(cursors[pre - ep - 1]) if ep < pre else -1.0
                nxt_post = abs(cursors[pre + eq + 1]) if eq < post else -1.0
                if nxt_pre >= nxt_post:
                    ep += 1
                else:
                    eq += 1
        tail = far(ep, eq)
        if method == "sequence" or (method == "auto" and exact is None and np.sum(np.abs(tail)) > tail_fraction * main):
            return PatternWindow(pre, post, pre, post, "sequence", 0, 0, cursors, np.zeros(0), delay)
        whole = ep == pre and eq == post
        if n_levels ** (ep + eq + 1) > limit:
            raise ValueError(f"an exact window of {ep + eq + 1} symbols needs {n_levels ** (ep + eq + 1)} patterns, above the limit of {limit}")
        order = ep + eq + 1
        while n_levels ** order < max(MIN_PERIOD, 4 * (pre + post + 1)) and n_levels ** (order + 1) <= max(limit, MIN_PERIOD):
            order += 1                                                     # a period long enough that the far symbols vary
        return PatternWindow(pre, post, ep, eq, "enumerate" if whole and method != "split" else "split", order, n_levels ** order,
                             cursors, tail, delay)

    def reported(win) -> PatternWindow:
        left_sum, left_rms = left(win.pre, win.post)
        return dataclasses.replace(win, fit=(int(fit[0] + delay), int(fit[1] - delay)), left_sum=left_sum, left_rms=left_rms,
                                   unexplained_rms=_unexplained(ss, main), limited=any(_ends(ss, window_tolerance)))

    first = build(pre, post)
    # what the window leaves out. Within the tolerance: the window of the cursors at least the tolerance each, as
    # before. A random pass realizes every cursor, and a whole window asked exact stays whole (the run says what it leaves).
    if first.method == "sequence" or method == "enumerate" or left(pre, post)[0] <= left_tolerance:
        return reported(first)
    # Above it, the fitted cursors left out join the window, the larger side first, until what is left adds to the tolerance at most.
    # The exact part stays; the cursors that joined are its linear tail, their part subtracted from each pattern's value and their
    # distribution convolved on; a tail above ``tail_fraction`` of the main cursor sends the window to a random pass, as it did.
    lo, hi = int(fit[0] + delay), int(fit[1] - delay)
    while left(pre, post)[0] > left_tolerance and (pre < lo or post < hi):
        before = float(np.sum(np.abs(h[c < -pre]))) if pre < lo else -1.0
        after = float(np.sum(np.abs(h[c > post]))) if post < hi else -1.0
        if before >= after:
            pre += 1
        else:
            post += 1
    grown = build(pre, post, keep=(first.exact_pre, first.exact_post))
    if grown.method == "sequence":                          # the random pass, over the window of the cursors of the tolerance each
        return reported(dataclasses.replace(first, exact_pre=first.pre, exact_post=first.post, method="sequence", order=0, n_samples=0,
                                            tail_v=np.zeros(0)))
    return dataclasses.replace(reported(grown), grown=True)


def _grown_tail_masses(cursors, n_levels, bin_v, levels=None) -> tuple:
    """A grown window's linear tail as point masses on the grid ``bin_v`` (:func:`~linkelf.core.analysis.patterns.linear_tail_masses`), its cursors resolved first. A tail of many small cursors rounded one by one to the grid is biased: 110 cursors
    of 3.84 bins each all round to 4, and the tail's variance reads 8.5 % high. So the masses are built on a grid finer by a whole
    factor k, chosen so that the rounding changes the tail's variance by :data:`_TAIL_RESOLVED` of it at most (a mass a c moved by
    half a fine bin changes the variance by at most abs(a c) times the bin, so the bin is that fraction of sum c^2 / sum abs c
    times the levels' mean square over their mean magnitude; k at most :data:`_TAIL_FINEST`), and each mass is then shared between the two bins of
    ``bin_v`` either side of it in proportion, which keeps the distribution's mean and adds at most a quarter of a bin squared to
    its variance, once. With k of 1 the masses are the function's own."""
    c = np.asarray(cursors, dtype=float).ravel()
    weight = float(np.sum(np.abs(c)))
    if not weight:
        return PT.linear_tail_masses(c, n_levels, bin_v, levels=levels)
    a = np.abs(pam_levels(int(n_levels)) if levels is None else np.asarray(levels, dtype=float))
    fine = _TAIL_RESOLVED * float(np.sum(c ** 2)) / weight * float(np.mean(a ** 2)) / max(float(np.mean(a)), 1e-300)
    k = int(min(max(math.ceil(bin_v / fine), 1), _TAIL_FINEST)) if fine > 0 else _TAIL_FINEST
    v, p = PT.linear_tail_masses(c, n_levels, bin_v / k, levels=levels)
    if k == 1:
        return v, p
    at = v / bin_v
    lo = np.floor(at + 1e-9).astype(np.int64)
    share = np.clip(at - lo, 0.0, 1.0)
    y = np.bincount(lo - lo.min(), weights=p * (1.0 - share), minlength=int(lo.max() - lo.min()) + 2)
    y += np.bincount(lo - lo.min() + 1, weights=p * share, minlength=y.size)
    keep = y > 0
    return (lo.min() + np.arange(y.size))[keep] * bin_v, y[keep] / y[keep].sum()


def _span_given(span_ui):
    """The cursors after the main one that ``span_ui`` gives a pattern walk; None for a range that follows the link (None, or
    ``"link"``). The pulse walk's ``"firs"`` has no meaning here and is refused by name."""
    if span_ui is None or (isinstance(span_ui, str) and span_ui == "link"):
        return None
    if isinstance(span_ui, str):
        raise ValueError(f'span_ui={span_ui!r}: a link walked by its patterns takes None or "link" (a range of cursors that follows the '
                         'link) or a number of cursors after the main one; "firs" is the span of a pulse walk\'s pulse, in UI from the '
                         "transmitter's start, and a pattern walk forms no such pulse")
    given = int(math.ceil(float(span_ui)))
    if given < 1:
        raise ValueError(f"span_ui is a number of UI above 0, not {span_ui!r}")
    return given


def _fitted(quiet, plan: _Plan, n_levels, window_of, span_ui, window_tolerance, **measured) -> tuple:
    """The small-signal response over a range of cursors that follows the link, and its window (the module notes,
    "The window and what it leaves out").

    The first fit is 32 cursors before and 128 after the decision's own UI, and a link it holds keeps it, to the bit. Where the
    response has not ended there (a cursor of the window's tolerance at the fit's last lags, or the main cursor near them), or the
    fit leaves more than the tolerance (RMS) unexplained, the response is fitted once to :data:`FIT_LIMIT_UI` after the main cursor.
    A cursor of the tolerance it finds past the first range widens the fit: the range, doubled until it holds the last such cursor
    with room after it, is moved onto the main cursor and fitted again. With none (the unexplained part is a curve's or a
    quantizer's, not a far cursor's) the first fit stays. A fit at the limit that still leaves more than the tolerance unexplained,
    or ends on a cursor, is marked ``limited``.

    Before the main cursor a fit moved onto it keeps 32 cursors, or as many as hold the earliest cursor of the tolerance that a fit
    holding the main cursor has found, with room before it (a fit that leaves more unexplained than the main cursor itself has
    not found it, and says nothing of what lies before; where a fit leaves a part unexplained its cursors scatter, and one counts
    from 5 standard errors, :func:`_seen`). A fit that still leaves more than the tolerance unexplained is read once more over
    128 cursors before the main one, and a cursor found there is kept the same way (none found: the fit stays, to the bit).
    Where the fit so found has a cursor at its first lags, the range before the main cursor is doubled, to :data:`FIT_LIMIT_UI` at
    most, until none lies there; one that still does at the limit leaves the fit ``limited``. A cursor before every fit's first
    lag is not seen: it shows in ``unexplained_rms``.

    ``span_ui`` given: that many cursors after the main one, as given; the fit to the limit is then made only to say what lies past
    the span (``beyond_sum``).

    Returns ``(plan, small signal, window)``, the plan with the fit's range."""
    before = [_FIT[0]]                                     # the cursors a fit moved onto the main cursor keeps before it

    def at(plan):
        ss = _small_signal(quiet, plan, n_levels, **measured)
        win = window_of(ss)
        if win.unexplained_rms < 1:                        # the main cursor is in it: the earliest cursor before it, with room
            h, lags = ss["h"], ss["lags"]
            j0 = int(np.argmax(np.abs(h)))
            first = lags[np.abs(h) >= _seen(ss, window_tolerance) * abs(h[j0])].min()
            before[0] = max(before[0], int(lags[j0] - first) + _FIT_ROOM // 4)
        return plan, ss, win

    def moved(plan, win, post, pre=0):
        return dataclasses.replace(plan, fit=(max(before[0], pre) - int(win.delay_ui), int(post) + int(win.delay_ui)))

    def after(plan):
        """The fit over the range after the main cursor that the link asks for, or as given."""
        plan, ss, win = at(plan)
        if given is not None and win.fit[1] != given:
            plan, ss, win = at(moved(plan, win, given))
            if win.fit[1] != given:                       # the main cursor lay outside the first range
                plan, ss, win = at(moved(plan, win, given))
        if not (_ends(ss, window_tolerance)[1] or win.unexplained_rms > window_tolerance) or win.fit[1] >= FIT_LIMIT_UI:
            return plan, ss, win
        far = at(moved(plan, win, FIT_LIMIT_UI))
        h, lags = far[1]["h"], far[1]["lags"]
        j0 = int(np.argmax(np.abs(h)))
        c = lags - lags[j0]
        found = np.abs(h) >= _seen(far[1], window_tolerance) * abs(h[j0])       # (not the scatter of a fit that leaves a part out)
        last = int(c[found].max())
        if given is not None:                             # as given: what the fit to the limit finds past it is said
            past = found & (c > given)
            return plan, ss, dataclasses.replace(win, beyond_sum=float(np.sum(np.abs(h[past])) / abs(h[j0])),
                                                 limited=win.limited or bool(np.any(past)))
        if int(lags[j0]) == int(win.delay_ui) and last + _FIT_ROOM <= win.fit[1] and (before[0] == _FIT[0] or before[0] <= win.fit[0]):
            return plan, ss, dataclasses.replace(win, limited=_ends(ss, window_tolerance)[0])   # nothing past the first range: it stays
        post = _FIT[1]
        while post < min(last + _FIT_ROOM, FIT_LIMIT_UI):
            post *= 2
        if post >= FIT_LIMIT_UI:                           # at the limit: said where the response may run past it
            return far[0], far[1], dataclasses.replace(far[2], limited=far[2].limited or far[2].unexplained_rms > window_tolerance)
        return at(moved(far[0], far[2], post))

    def again(plan, win):
        """The same range after the main cursor with the cursors now kept before it; what the fit to the limit said stays said."""
        beyond = win.beyond_sum
        plan, ss, win = at(moved(plan, win, win.fit[1]))
        return plan, ss, dataclasses.replace(win, beyond_sum=beyond, limited=win.limited or beyond > 0 or (
            win.fit[1] >= FIT_LIMIT_UI and win.unexplained_rms > window_tolerance))

    given = _span_given(span_ui)
    plan, ss, win = after(plan)
    # more than the tolerance still unexplained, the main cursor found: read once over more cursors before it, and keep any found
    if window_tolerance < win.unexplained_rms < 1 and win.fit[0] < min(_FIT_PROBE_BEFORE, FIT_LIMIT_UI):
        at(moved(plan, win, win.fit[1], min(_FIT_PROBE_BEFORE, FIT_LIMIT_UI)))
        if before[0] > win.fit[0]:                         # found: the range after the main cursor again, from a fit that holds it
            plan, ss, win = after(moved(plan, win, max(win.fit[1], _FIT[1]) if given is None else given))
    # a cursor at the fit's first lags: more before the main cursor, the range after it kept
    while win.unexplained_rms < 1 and _ends(ss, window_tolerance, seen=_seen(ss, window_tolerance))[0] and win.fit[0] < FIT_LIMIT_UI:
        before[0] = min(2 * max(before[0], win.fit[0]), FIT_LIMIT_UI)
        plan, ss, win = again(plan, win)
    return plan, ss, win


def _window_said(win: PatternWindow, window_tolerance: float, given: bool, head: bool = False) -> list:
    """What a fit or a window that leaves out too much says: a fit that ends where the response has not, at
    :data:`FIT_LIMIT_UI` or at the span given; one that begins where the response already has (``head``: a cursor at its first
    lags with the range before the main cursor at the limit); a whole window asked exact that leaves fitted cursors out."""
    out = []
    if head and win.limited and win.fit[0] >= FIT_LIMIT_UI:
        out.append(f"the pattern walk's small-signal response has begun before the {win.fit[0]} UI before the main cursor that the fit "
                   f"is widened to at most: a cursor of at least {window_tolerance:g} of the main one lies at the fit's first lags, and "
                   "what lies before them is in no window; the time domain runs the link itself")
    if win.limited and (given or win.fit[1] >= FIT_LIMIT_UI):
        where = f"the {win.fit[1]} UI after the main cursor that " + ("span_ui gives" if given else "the fit is widened to at most")
        what = (f"cursors of at least {window_tolerance:g} of the main one lie past it, {win.beyond_sum:.3g} of it in sum" if win.beyond_sum
                else (f"the cursors fitted, from {win.fit[0]} UI before the main one, leave {win.unexplained_rms:.3g} of it (RMS) unexplained, "
                      "which cursors past the fit or before it do") if win.unexplained_rms > window_tolerance
                else f"a cursor of at least {window_tolerance:g} of the main one lies at the fit's first or last lags")
        how = ("the random pass realizes them, and the transmitter's noise and the reach of its jitter take the fitted cursors only"
               if win.method == "sequence" else "a de Bruijn pass holds them as one draw per pattern: method='sequence' realizes them")
        out.append(f"the pattern walk's small-signal response has not ended at {where}: {what}; {how}"
                   + ("; give a longer span_ui, or None for a range that follows the link" if given else ""))
    if win.method == "enumerate" and win.left_sum > max(float(window_tolerance), WINDOW_TOLERANCE):
        out.append(f"the pattern walk's window, every pattern exact, leaves out fitted cursors that add to {win.left_sum:.3g} of the "
                   f"main one: the de Bruijn pass holds them as one draw per pattern; method='auto' takes them as the linear tail")
    return out


# ------------------------------------------------------------------ responses for the noise that follows the signal

def _filter_response(step, f) -> np.ndarray:
    """A Filter's response as the time-domain engine applies it (the discretized filter, ``h``), since the noise that follows the
    signal crosses the blocks themselves; its analytical form where it gives no ``h``."""
    st = step.stage
    if st.h is not None:
        return st.h(f)
    if _is_rational(st):
        return np.prod([zpk_response(f, z) for z in _zpks(st)], axis=0)
    if st.form is None:
        return np.ones(f.size, dtype=complex)
    return step.block.linear(f).h


def _response_after(path, plan: _Plan, *, from_pd_filter: bool, fs: float, n: int) -> np.ndarray:
    """The impulse response, per sample at ``fs``, from the photodiode (its square law with ``from_pd_filter``, else its output) to
    the sampler's input."""
    steps = path.steps
    at = [i for i, s in enumerate(steps) if s.block.name == plan.pd]
    smp = next(i for i, s in enumerate(steps) if s.block.name == plan.sampler)
    first = at[0] if from_pd_filter else at[-1] + 1
    f = np.arange(n // 2 + 1) * fs / n
    h = np.ones(f.size, dtype=complex)
    for s in pulse_filters(steps[first:smp]):
        h = h * _filter_response(s, f)
    return np.fft.irfft(h, n)


def _echo_copies(quiet_link, plan) -> dict:
    """The echoes' copies as the noiseless pass applies them (:func:`_quiet`): for each reflections block on the field that copies a
    pair, its sample rate and, per copied pair, the copy's field over the signal's, a_k p_k exp(j theta_k) (its
    :attr:`~linkelf.blocks.optical.passive.ReflectionPair.copy_amplitude`, polarization factor and phase, ``"carrier"`` as the block
    takes it at the carrier), and its delay in whole samples, as the block applies it."""
    src = quiet_link.blocks[plan.light]
    carrier = SPEED_OF_LIGHT_M_S / (src.wavelength_nm * 1e-9)
    out = {}
    for n in quiet_link.through:
        b = quiet_link.blocks[n]
        if not isinstance(b, Reflections) or b.bypass or not b.copied:
            continue
        delays = b.delays_samples()
        copies = []
        for k in b.copied:
            p = b.pairs[k]
            if p.phase_rad == "random":
                raise RuntimeError(f"{n}: an echo's random phase is drawn by the quiet link (_quiet) before its copies are read")
            theta = float(np.mod(-2.0 * np.pi * float(carrier) * p.delay_s, 2.0 * np.pi)) if p.phase_rad == "carrier" else float(p.phase_rad)
            copies.append((p.copy_amplitude * p.polarization_factor * np.exp(1j * theta), int(delays[k])))
        out[n] = (1 / b.timebase.dt_s, tuple(copies))
    return out


def _field_response(path, link, plan, f, echoes=None):
    """The field response of the optical filters between the light's source and the photodiode, on ``f``, ``0`` and ``-f``: a
    modulator's filters after its curve (its own optical output filter, which the laser's noise crosses in the time domain) and every filter of a block on the field. An echo's copies (``echoes``, from :func:`_echo_copies`) by their own response
    relative to the signal's, 1 + sum_k c_k exp(-j 2 pi f d_k / f_s); the blocks' main-path loss, a constant, is left
    out, since the responses below read it relative to H(0). A filter with no response of its own and no copies (a ring's resonator,
    which moves with the drive, and a Jones matrix or a PM fiber, which have no one-component response) is taken as flat, as is an echo
    when ``echoes`` is not given. The field method takes all of them as the blocks act (:func:`_laser_noise_on_the_field`);
    these responses are the linearized screen's form, to which the screen adds a ring's resonator at its mean drive and, on two
    components, the Jones blocks per component (:func:`_screen_responses`)."""
    src = link.blocks[plan.light]
    wavelength = src.wavelength_nm * 1e-9
    grid = np.r_[f, 0.0, -f]
    total = np.ones(grid.size, dtype=complex)
    curved = set()
    for s in path.steps:
        b = s.block
        if b.name == plan.pd:
            break
        if isinstance(s.stage, TransferCurve):
            curved.add(b.name)
        if not isinstance(s.stage, Filter) or getattr(b, "output_domain", "") != "field":
            continue
        if b.input_domain != "field" and b.name not in curved:
            continue                                                   # a modulator's electrode, before its curve
        if hasattr(b, "fir_at"):                                       # a fiber: its FIR, less the delay the signal has too
            taps = b.fir_at(wavelength).taps
            n = np.arange(taps.size) - b.delay_samples_at(wavelength)
            total = total * (np.exp(-2j * np.pi * grid[:, None] * n[None, :] * b.timebase.dt_s) @ taps)
        elif s.stage.h is not None:
            total = total * s.stage.h(grid)
        elif echoes and b.name in echoes:                              # an echo: the signal and its delayed copies
            fs_b, copies = echoes[b.name]
            total = total * (1.0 + np.sum([c * np.exp(-2j * np.pi * grid * d / fs_b) for c, d in copies], axis=0))
    return total[: f.size], total[f.size], total[f.size + 1:]


def _intensity_response(path, link, plan, f, echoes=None) -> np.ndarray:
    """What the optical filters do to a small intensity change of the carrier, relative: [H(f) H*(0) + H*(-f) H(0)] / (2 |H(0)|^2),
    cos(pi lambda^2 D L f^2 / c) for a dispersive fiber, and for an echo of copy c a delay d later
    [(1 + Re c) + (Re c + |c|^2) exp(-j 2 pi f d / f_s)] / |1 + c|^2: its copy carries the RIN of d earlier, and H(f) for a modulator's
    own pole, whose impulse response is real. The laser's RIN rides on the field through them. The form of a carrier at its mean field:
    a pattern's own field changes it, so the linearized screen takes it at the mean power (with a ring or a Jones block,
    :func:`_screen_responses`), and the walk only where the field method gives up, a pass that records no modulator field
    (field of two components and a ring go by the field method)."""
    h, h0, hm = _field_response(path, link, plan, f, echoes)
    return (h * np.conj(h0) + np.conj(hm) * h0) / (2 * abs(h0) ** 2)


def _phase_response(path, link, plan, f, echoes=None) -> np.ndarray:
    """What they turn a small phase change of the carrier into, in relative intensity per rad: j [H(f) H*(0) - H*(-f) H(0)] / |H(0)|^2,
    2 sin(pi lambda^2 D L f^2 / c) for a dispersive fiber, and -2 Im(c) (exp(-j 2 pi f d / f_s) - 1) / |1 + c|^2 for an echo: how the
    laser's phase noise reaches the photodiode, on the linearized screen and where the field method gives up."""
    h, h0, hm = _field_response(path, link, plan, f, echoes)
    return 1j * (h * np.conj(h0) - np.conj(hm) * h0) / abs(h0) ** 2


def _phase_noise_response(path, link, plan, linewidth_hz, *, fs, n, echoes=None) -> np.ndarray:
    """The response from the laser's phase noise, as a white noise of unit density, to the sampler's input: the Wiener phase's
    one-sided density pi linewidth / (fs^2 sin^2(pi f / fs)) (the per-sample random walk of variance 2 pi linewidth / fs), turned
    into intensity by the optical filters and the echoes (``echoes``, :func:`_echo_copies`), then the photodiode's pole and what
    follows it."""
    f = np.arange(n // 2 + 1) * fs / n
    with np.errstate(divide="ignore"):
        psd = np.pi * float(linewidth_hz) / (fs ** 2 * np.sin(np.pi * f / fs) ** 2)
    pm = _phase_response(path, link, plan, f, echoes)
    shaped = np.where(f > 0, np.sqrt(np.where(f > 0, psd, 0.0)) * pm, 0.0)
    h = np.fft.rfft(_response_after(path, plan, from_pd_filter=True, fs=fs, n=n))
    return np.fft.irfft(h * shaped, n)


def _rin_response(path, link, plan, rin, *, fs, n, echoes=None, intensity=None) -> np.ndarray:
    """The response from the laser's relative intensity noise, as a white noise of unit density, to the sampler's input: the RIN's
    shape, the optical filters' and the echoes' (``echoes``, :func:`_echo_copies`) intensity response, the photodiode's pole and
    what follows it. ``intensity``: that intensity response on the grid k fs / n, k = 0 .. n / 2, given (the linearized screen's with
    a ring or a Jones block, :func:`_screen_responses`); None: :func:`_intensity_response`."""
    f = np.arange(n // 2 + 1) * fs / n
    h = np.fft.rfft(_response_after(path, plan, from_pd_filter=True, fs=fs, n=n))
    i = _intensity_response(path, link, plan, f, echoes) if intensity is None else intensity
    return np.fft.irfft(h * np.sqrt(rin_density_per_hz(rin, f)) * i, n)


def _rin_autocorrelation(rin, fs, lags, n=1 << 15) -> np.ndarray:
    """The relative intensity noise's autocorrelation R(l) = int_0^{f_s/2} S(f) cos(2 pi f l / f_s) df, l = 0 .. lags - 1, from its
    one-sided density S on the grid k f_s / n (:func:`~linkelf.core.noise.optical.laser.rin_density_per_hz`, the grid
    :func:`_rin_response` takes); a flat S gives S f_s / 2 at l = 0 and nothing else."""
    n = max(int(n), 1 << int(np.ceil(np.log2(2 * max(int(lags), 1)))))
    f = np.arange(n // 2 + 1) * fs / n
    return fs / 2 * np.fft.irfft(rin_density_per_hz(rin, f), n)[: int(lags)]


def _field_impulse(quiet_link, plan, carrier_hz, n, components=1) -> np.ndarray | None:
    """The field's impulse response from the modulator's curve (a ring's output) to the photodiode's input, by running the quiet
    optical blocks between the modulator and the photodiode on an impulse (their own code): the modulator's own optical output filter
    first, a block of its own in the quiet link (:func:`_quiet`), then the blocks after it.

    One component: shape (n,); None when one of the blocks treats the polarization components apart (a link that holds one carries
    two). Two: shape (2, 2, n), ``[d, c]`` the response at the photodiode's component d to an impulse on component c at
    the modulator, one run of the blocks per c, so a Jones matrix, a PM fiber's delay and coupling and an echo's rotated copy are
    each the block's own; the random draws are the noiseless pass's (:func:`_quiet`)."""
    through = list(quiet_link.through)
    names = through[through.index(plan.modulator) + 1: through.index(plan.pd)]
    tb = quiet_link.blocks[plan.pd].timebase
    if components == 1:
        x = Chunk(np.r_[1.0 + 0j, np.zeros(n - 1, dtype=complex)], 0, tb, "field", "sqrt(W)", carrier_hz=carrier_hz)
        rng = np.random.default_rng(0)
        for name in names:
            b = quiet_link.blocks[name]
            if b.polarization_dependent:
                return None
            x = b.runner()(x, b.init_state(tb, rng)).out
        return np.asarray(x.values, dtype=complex)
    out = np.zeros((2, 2, n), dtype=complex)
    for c in range(2):
        e = np.zeros((2, n), dtype=complex)
        e[c, 0] = 1.0
        x = Chunk(e, 0, tb, "field", "sqrt(W)", carrier_hz=carrier_hz)
        rng = np.random.default_rng(0)
        for name in names:
            b = quiet_link.blocks[name]
            x = b.runner()(x, b.init_state(tb, rng)).out
        out[:, c, :] = np.asarray(x.values, dtype=complex)
    return out


#: the ring's memory the propagator keeps: its amplitude's decay over the samples it reaches back, exp(-(1 / tau) k dt), at least down
#: to this (:func:`_ring_pass`)
_RING_TAIL = 1e-12


class _RingPass(NamedTuple):
    """A ring's recursion along a noiseless pass (:func:`_ring_pass`), per sample s from ``start``: a[s + 1] = e[s] a[s] + kappa g[s]
    x[s], read at the step's middle, y[s] = x[s] - kappa (eh[s] a[s] + kappa gh[s] x[s])
    (:func:`~linkelf.core.signal.optical.microring.micro_ring_read`), and the carrier x its side chain gives it, from
    ``carrier_start``."""

    start: int
    e: np.ndarray                  # exp(lambda_s dt), lambda_s = j w0(v_s) - 1/tau
    g: np.ndarray                  # (exp(lambda_s dt) - 1) / lambda_s
    eh: np.ndarray                 # exp(lambda_s dt / 2): the same step over half a sample, to the read at its middle
    gh: np.ndarray                 # (exp(lambda_s dt / 2) - 1) / lambda_s
    kappa2: float                  # kappa^2 = 2 / tau_e
    carrier_start: int
    carrier: np.ndarray            # (n,) or (2, n)
    te_only: bool
    memory: int                    # the samples its propagator reaches back beyond the receiver's and the filters' memory


def _ring_pass(quiet_link, plan, got, carrier_hz) -> _RingPass | None:
    """A ring modulator's recursion along the noiseless pass: the junction's voltage from the ring's recorded drive through its own
    junction filter (:meth:`MicroRing.forward <linkelf.blocks.optical.MicroRing.forward>`'s ``_electrical_run``), the resonance it moves
    to (:meth:`~linkelf.blocks.optical.MicroRing.detuning_at`), and each sample's step of the coupled-mode equation as the block takes
    it (:func:`~linkelf.core.signal.optical.microring.micro_ring_read`: the drive and the field held over a sample, the step exact, the
    output read at the step's middle).
    The ring is linear in the field for a given drive, so a small change of its input field reaches its output through these steps
    (:func:`_through_the_ring`). None when the modulator is not a ring, or the pass did not record its drive."""
    ring = quiet_link.blocks[plan.modulator]
    if not isinstance(ring, MicroRing) or "drive" not in got or "carrier" not in got:
        return None
    (s_d, drive), (s_c, carrier) = got["drive"], got["carrier"]
    v, _ = _electrical_run(ring.junction, np.asarray(drive, dtype=float), None)
    rates = ring.rates(carrier_hz)
    dt = ring.timebase.dt_s
    lam = 1j * 2.0 * np.pi * np.asarray(ring.detuning_at(v), dtype=float) - rates.total_per_s
    step = lam * dt
    memory = int(np.ceil(np.log(1.0 / _RING_TAIL) / (rates.total_per_s * dt)))
    return _RingPass(int(s_d), np.exp(step), np.expm1(step) / lam, np.exp(0.5 * step), np.expm1(0.5 * step) / lam,
                     2.0 * float(rates.coupling_per_s), int(s_c), np.asarray(carrier, dtype=complex), bool(ring.te_only), memory)


def _through_the_ring(bs, n_b, tk, n_w, rp: _RingPass) -> np.ndarray:
    """The field method's x_k(s) on a ring: the decision's sensitivity to the ring's output field, ``bs`` (one per
    component, ``b_k(t_k - w)``, None where the output carries nothing), taken back through the ring's propagator along the pass to its
    input, where the laser's noise rides on the carrier: x_k(s) = sum_c E_c(s) (K^T b_c)(s), s = t_k - w, w = 0 .. ``n_w`` - 1.

    The propagator of a perturbation x on the ring's input, read at each step's middle: y[t] = (1 - kappa^2 gh[t])
    x[t] - kappa^2 eh[t] sum_{s < t} g[s] prod_{s < j < t} e[j] x[s], so (K^T b)(s) = (1 - kappa^2 gh[s]) b(s) - kappa^2 g[s] q(s) with
    q(s) = sum_{t > s} eh[t] b(t) prod_{s < j < t} e[j], which is the adjoint recursion q(s) = eh[s + 1] b(s + 1) + e[s + 1] q(s + 1),
    run backwards from the decision once (in w: q[w] = eh(t_k - w + 1) b[w - 1] + e(t_k - w + 1) q[w - 1], q[0] = 0), every decision
    of the chunk at once; ``n_b`` of the w hold b, the rest the ring's memory alone. A TE-only ring blocks the second component, so
    nothing on it reaches the output."""
    s = tk[:, None] - np.arange(n_w)[None, :]
    if int(s.min()) < max(rp.start, rp.carrier_start):
        raise RuntimeError("the noiseless pass is too short for its window: the ring's memory reaches before its start")
    e, g, eh, gh = (v[s - rp.start] for v in (rp.e, rp.g, rp.eh, rp.gh))
    carrier = rp.carrier if rp.carrier.ndim == 2 else rp.carrier[None, :]
    x = np.zeros(s.shape, dtype=complex)
    for c, b in enumerate(bs):
        if b is None or (c > 0 and rp.te_only):
            continue
        bb = np.zeros(s.shape, dtype=complex)
        bb[:, :n_b] = b
        q = np.zeros(s.shape, dtype=complex)
        for k in range(1, n_w):
            q[:, k] = eh[:, k - 1] * bb[:, k - 1] + e[:, k - 1] * q[:, k - 1]
        x = x + carrier[c][s - rp.carrier_start] * ((1.0 - rp.kappa2 * gh) * bb - rp.kappa2 * g * q)
    return x


def _laser_noise_on_the_field(quiet_link, plan, path, got, at, taps, m, fs, *, rin, linewidth, chunk=1024):
    """The laser's RIN and phase noise at each decision, to first order, through the optical filters as they act on the modulated
    field.

    A small perturbation v(s) of the field at the modulator's curve E_tx(s) (1 + v), RIN's n / 2 or the phase noise's j phi, reaches
    the photodiode through the field's impulse response h, the modulator's own optical output filter at its head (the
    time domain filters the field that carries the laser's noise, and :func:`_quiet` records the curve's field), and the photocurrent's
    change is R 2 Re(E_rx*(t) (h * (E_tx v))(t)), E_rx the field the photodiode receives; the receiver r (its pole on, through the Rx
    FFE) takes it to the decision. So the decision moves by sum_s v(s) g_k(s) with
    g_k(s) = R Re(c E_tx(s) sum_t r(t_k - t) E_rx*(t) h(t - s)), c = 1 for RIN and 2 j for the phase. White RIN of density RIN gives
    the variance (RIN f_s / 2) sum_s g_k(s)^2; a RIN given as a table or a function, of autocorrelation R(l)
    (:func:`_rin_autocorrelation`), gives sum_l R(l) C_k(l) over the lags of g_k's own autocorrelation C_k; the
    Wiener phase, whose steps are white of variance 2 pi linewidth / f_s, gives (2 pi linewidth / f_s) sum_s' G_k(s')^2,
    G_k(s') = sum_{s >= s'} g_k(s). With no filter between the curve and the photodiode this is R^2 P^2 RIN through r for a flat RIN
    and nothing for the phase; at a constant drive through a pole of real impulse response p it is P^2 (RIN f_s / 2) sum_n p[n]^2
    through r, and nothing for the phase, which a real response keeps in quadrature with the field; through an echo of copy c a delay
    d later, the RIN of the copy rides on its own field and the received power is no longer the carrier of either (see
    :func:`_intensity_response` for the carrier's form).

    **Two polarization components**. The laser's noise is one scalar v(s) riding on every component of the field at the
    curve, and the photodiode adds the components' powers, so the photocurrent moves by R 2 Re(sum_d E_rx,d*(t) sum_c (h_dc *
    (E_tx,c v))(t)), h_dc the response at the photodiode's component d to component c at the modulator (:func:`_field_impulse`, the
    Jones blocks' own code): g_k(s) = R Re(c sum_c E_tx,c(s) B_k,c(s)), B_k,c(s) = sum_d sum_t r(t_k - t) E_rx,d*(t) h_dc(t - s).
    Each component's term is its field's beat with its own noise response, and they are summed before the variance is taken: the
    components carry the same noise, so their terms are correlated (a split into two parts at one instant counts as one field). A
    component that holds no field over the pass, at the modulator or at the photodiode, adds nothing and is not computed.

    **A ring's resonator**. A ring has no curve the noise rides on after: the noise rides on its input, the carrier E_c
    of its side chain, and the ring is linear in the field for a given drive, so it reaches the ring's output through the ring's
    propagator along that pattern's own drive (:func:`_ring_pass`, :func:`_through_the_ring`): g_k(s) = R Re(c sum_c E_c,c(s)
    (K^T B_k,c)(s)), K the ring's recursion linearized along the pass (its own step, sample by sample, at the junction's voltage
    there, read at the step's middle). B_k,c is read from the ring's output on (h from there), and K^T is its
    adjoint, run backwards once per decision over the receiver's, the filters' and the ring's memory (the last to an amplitude of
    :data:`_RING_TAIL`). At a drive held still over many photon lifetimes it is the ring taken as a fixed filter at that drive.

    First order in the noise: RIN's n / 2 and the phase j phi, the phase's change over the memory the filters and the ring mix small.
    None when the modulator's field was not recorded (a link with no photodiode or no modulator, where no laser noise reaches a
    decision)."""
    if plan.modulator is None or "field_tx" not in got:
        return None
    pd = quiet_link.blocks[plan.pd]
    src = quiet_link.blocks[plan.light]
    carrier = SPEED_OF_LIGHT_M_S / (src.wavelength_nm * 1e-9)
    (s_tx, e_tx), (s_rx, e_rx) = got["field_tx"], got["field_rx"]
    if np.ndim(e_tx) != np.ndim(e_rx) or np.ndim(e_rx) not in (1, 2):
        return None
    two = np.ndim(e_rx) == 2
    r = _with_ffe(_response_after(path, plan, from_pd_filter=True, fs=fs, n=1 << 15), taps, m)
    e_r = np.cumsum(r ** 2)
    r = r[: int(np.searchsorted(e_r, e_r[-1] * (1 - 1e-12))) + 1]
    h = _field_impulse(quiet_link, plan, carrier, 1 << 13, components=2 if two else 1)
    if h is None or np.ndim(h) != (3 if two else 1):
        return None
    e_h = np.cumsum(np.sum(np.abs(h) ** 2, axis=(0, 1)) if two else np.abs(h) ** 2)
    h = h[..., : int(np.searchsorted(e_h, e_h[-1] * (1 - 1e-12))) + 1]
    u, v = r.size, h.shape[-1]
    n_fft = 1 << int(np.ceil(np.log2(u + v - 1)))
    hf = np.fft.fft(h, n_fft)
    resp = float(pd.responsivity_a_per_w)
    e_tx, e_rx = np.asarray(e_tx, dtype=complex), np.asarray(e_rx, dtype=complex)
    ring = _ring_pass(quiet_link, plan, got, carrier)
    n_b = u + v - 1
    w = np.arange(n_b if ring is None else n_b + ring.memory)
    if two:                                                     # the components that hold a field
        lit_rx = [bool(np.any(e_rx[d])) for d in range(2)]
        if ring is None:
            lit = [bool(np.any(e_tx[c])) for c in range(2)]
        else:
            held = ring.carrier if ring.carrier.ndim == 2 else ring.carrier[None, :]
            lit = [c < held.shape[0] and bool(np.any(held[c])) and (c == 0 or not ring.te_only) for c in range(2)]
    var_rin, var_pn = np.zeros(at.size), np.zeros(at.size)
    spectrum = rin is not None and not np.isscalar(rin)
    rin_per = 0.0 if rin is None or spectrum else 10.0 ** (float(rin) / 10.0) * fs / 2
    corr = _rin_autocorrelation(rin, fs, w.size) if spectrum else None
    n_corr = 1 << int(np.ceil(np.log2(2 * w.size)))
    step = 2 * np.pi * float(linewidth) / fs
    for a0 in range(0, at.size, chunk):
        tk = at[a0: a0 + chunk]
        rows = tk[:, None] - np.arange(u)[None, :] - int(s_rx)
        if not two:
            a = r[None, :] * np.conj(e_rx[rows])                                                # A_k at t = t_k - u
            bs = [np.fft.ifft(np.fft.fft(a, n_fft, axis=1) * hf[None, :], axis=1)[:, : n_b]]   # B_k at s = t_k - w
        else:                                                   # B_k,c = sum_d A_k,d * h_dc
            af = [np.fft.fft(r[None, :] * np.conj(e_rx[d][rows]), n_fft, axis=1) if lit_rx[d] else None for d in range(2)]
            bs = []
            for c in range(2):
                terms = [af[d] * hf[d, c][None, :] for d in range(2) if af[d] is not None] if lit[c] else []
                bs.append(np.fft.ifft(sum(terms[1:], terms[0]), axis=1)[:, : n_b] if terms else None)
        if ring is not None:                                    # back through the ring to its input
            x = _through_the_ring(bs, n_b, tk, w.size, ring)
        elif not two:
            x = e_tx[tk[:, None] - w[None, :] - int(s_tx)] * bs[0]
        else:
            idx = tk[:, None] - w[None, :] - int(s_tx)
            x = np.zeros(idx.shape, dtype=complex)
            for c in range(2):
                if bs[c] is not None:
                    x = x + e_tx[c][idx] * bs[c]
        if rin_per:
            var_rin[a0: a0 + chunk] = rin_per * np.sum((resp * x.real) ** 2, axis=1)
        elif spectrum:                                                                          # C_k(l) of g_k, then sum_l R(l) C_k(l)
            c = np.fft.irfft(np.abs(np.fft.rfft(resp * x.real, n_corr, axis=1)) ** 2, n_corr, axis=1)[:, : w.size]
            var_rin[a0: a0 + chunk] = c[:, 0] * corr[0] + 2.0 * (c[:, 1:] @ corr[1:])
        if step:
            g = -2 * resp * x.imag                                                              # Re(2 j x)
            var_pn[a0: a0 + chunk] = step * np.sum(np.cumsum(g, axis=1) ** 2, axis=1)           # s >= s' is w <= w'
    return var_rin, var_pn


def _with_ffe(r, taps, m) -> np.ndarray:
    """r through a symbol-spaced FFE: sum_i c_i r[u - i M]."""
    if taps is None or not np.size(taps):
        return r
    out = np.zeros(r.size + (len(taps) - 1) * m)
    for i, c in enumerate(taps):
        out[i * m: i * m + r.size] += c * r
    return out


def _ffe_taps(link, plan: _Plan):
    """The taps of the Rx FFEs after the sampler, convolved, which weight the noise at each decision; None with none. A bypassed FFE
    is a through, as the noiseless pass runs it, and weights nothing."""
    taps = None
    for n in plan.ffes:
        if link.blocks[n].bypass:
            continue
        t = np.asarray(link.blocks[n].taps, dtype=float)
        taps = t if taps is None else np.convolve(taps, t)
    return taps


def _adcs(link, plan: _Plan) -> list:
    """The ADCs after the sampler that quantize: an :class:`~linkelf.blocks.receiver.AdcQuantizer` with bits, not bypassed."""
    return [n for n in plan.after if isinstance(link.blocks[n], AdcQuantizer) and not link.blocks[n].bypass
            and link.blocks[n].adc is not None]


def _adc_errors(link, plan: _Plan) -> np.ndarray:
    """The half-widths of the uniform errors an ADC's quantization puts on each decision: each ADC's LSB / 2 times
    the magnitude of each tap of the Rx FFEs after it (their taps convolved; none: 1), every tap the cursor's included, as the time
    domain's FFE sums one quantized sample per tap. A DFE feeds back decisions, not the ADC's samples, so its taps carry none. Empty
    with no ADC that quantizes."""
    out = []
    for name in _adcs(link, plan):
        taps = np.ones(1)
        for n in plan.after[plan.after.index(name) + 1:]:
            if n in plan.ffes and not link.blocks[n].bypass:
                taps = np.convolve(taps, np.asarray(link.blocks[n].taps, dtype=float))
        w = np.abs(taps) * float(link.blocks[name].adc.lsb_v) / 2.0
        out.append(w[w > 0])
    return np.concatenate(out) if out else np.zeros(0)


def _without_adc_noise(path, link, plan: _Plan):
    """The path with the quantization noise the ADCs declare left out, which the pattern path takes as its bounded error
    (:func:`_adc_errors`): the linear view's Gaussian of LSB^2 / 12 would count it twice."""
    adcs = {id(link.blocks[n]) for n in _adcs(link, plan)}
    if not adcs:
        return path
    return path._replace(steps=tuple(s for s in path.steps if not (id(s.block) in adcs and isinstance(s.stage, Source))))


def _thermal_variance(path, link, plan, m, f_b, num_ui=4096) -> float:
    """Additive noise at the decision, as the pulse path carries it to the sampler, through the Rx FFE."""
    s = receiver_spectrum(path, num_ui, m, f_b)
    r = E.psd_to_autocorr(s, f_b)
    taps = _ffe_taps(link, plan)
    if taps is None:
        return float(r[0])
    lag = np.abs(np.arange(taps.size)[:, None] - np.arange(taps.size)[None, :])
    return float(taps @ r[lag] @ taps)


def _rin_source(link, plan):
    src = link.blocks.get(plan.light) if plan.light else None
    return None if src is None else src.rin_db_per_hz


def _linewidth(src) -> float:
    """The laser's linewidth, the phase noise these patterns take: its ``linewidth_hz``, or the linewidth of a phase-noise profile
    that is white frequency noise at every offset; a shaped profile is refused, as only the time domain draws one."""
    if src is None:
        return 0.0
    profile = getattr(src, "phase_noise", None)
    if profile is not None:
        if profile.white_fm_linewidth_hz is not None:
            return float(profile.white_fm_linewidth_hz)
        raise ValueError(f"{src.name}: its phase noise is a shaped profile, which the time-domain engine draws; these patterns take "
                         "a linewidth, or a profile that is white frequency noise at every offset")
    return float(getattr(src, "linewidth_hz", 0.0))


def _mpi_pairs(link, plan):
    """The reflection pairs whose round trip is longer than an echo: (copy amplitude, round trip in s, phase or None)."""
    out = []
    for n in link.through:
        b = link.blocks[n]
        if not isinstance(b, Reflections) or b.bypass:
            continue
        fs = 1 / b.timebase.dt_s
        for k, p in enumerate(b.pairs):
            if (b.copied is None or k in b.copied) and p.delay_s * fs > ECHO_UI * b.timebase.samples_per_ui:
                theta = None if p.phase_rad == "random" else p.phase_rad
                out.append((p.copy_amplitude * p.polarization_factor, p.delay_s, theta))
    return out


# ------------------------------------------------------------------ the noiseless pass and the noise per decision

@dataclass
class _Pass:
    """One noiseless pass for a window: the quiet configuration (its DFE fed at the window's delay), the sequence's period, the
    slack the pass holds beyond it, the symbols and what the pass recorded (:func:`_td_pass`); ``moves``, the passes with the
    transmitter's symbols moved (:func:`_tx_moves`), made once for the pass when a transmitter declares jitter."""

    win: PatternWindow
    quiet: object
    period: int
    span: int
    symbols: np.ndarray
    got: dict
    moves: object = None


def _noiseless_pass(conf, plan: _Plan, win: PatternWindow, n_levels: int, sequence_symbols: int, seed: int) -> _Pass:
    """The sequence for ``win`` and one noiseless pass over it: a de Bruijn sequence in a random order, or a long random one."""
    quiet, _ = _quiet(conf, plan, win.delay_ui)
    smp = conf.link.blocks[plan.sampler]
    m = smp.timebase.samples_per_ui
    if win.method == "sequence":
        period = int(sequence_symbols)
        seq = np.random.default_rng(seed).integers(0, n_levels, period)
    else:
        seq = PT.random_de_bruijn(n_levels, win.order, seed=seed)
        period = seq.size
    span = win.size + max(plan.fit[1], 0) + int(np.ceil(float(smp.phase_samples) / m)) + 64
    reps = 1 + int(np.ceil((period + 2 * span) / period))
    symbols = np.tile(seq, reps)
    return _Pass(win, quiet, period, span, symbols, _td_pass(quiet, plan, symbols))


def _decisions(p: _Pass, k0: int, n_out: int, margin: int) -> np.ndarray:
    """The decisions a pass reads, one period of them, ``margin`` UIs short of its last (the UIs a moved instant may not have)."""
    end = min(k0 + n_out - margin, p.symbols.size - p.win.pre + p.win.delay_ui)
    first = end - p.period
    if first - p.win.delay_ui - p.win.post < 0 or first < k0 + p.span:
        raise RuntimeError("the noiseless pass is too short for its window")
    return np.arange(first, end)


# ------------------------------------------------------------------ the transmitter's jitter, symbol by symbol

#: the positions whose moves a decision and a bang-bang detector's edge take (:func:`_tx_reach`): those whose first-order
#: sensitivity, from the small-signal response's slope, is at least this fraction of the largest
_REACH_TOLERANCE = 5e-3
#: the fewest consecutive positions about each decision whose dual-Dirac offsets are read exactly, in every combination
#: (:func:`_tx_moves`): the decision's own symbol and its two neighbours, whose pulses (or transitions) share its two edges
_EXACT = 3
#: the most such positions (2^5 code passes)
_EXACT_MAX = 5
#: the exact block grows past :data:`_EXACT`, toward :data:`_EXACT_MAX`, while a position beyond it moves a decision by at least this
#: fraction of the largest move of a symbol (each position's RMS sensitivity over the decisions)
_EXACT_FRACTION = 0.5
#: how the pattern path takes the transmitter's jitter (the record tool's diagnosis sets the others): ``"exact"`` the
#: exact block's size (None: by :data:`_EXACT_FRACTION`), ``"beyond"`` the other positions' dual-Dirac (``"two_point"``, each its own
#: two points; ``"gaussian"``, the Gaussian of A^2 sum s_c^2), ``"rj"`` the random jitter (``"second"``, each position by its
#: own distribution through the hold's moves; ``"first"``, the Gaussian), ``"shift"`` the other positions' second-order shift
#: under the dual-Dirac (True: kept, as the moves give it; False: taken off, the diagnosis's), ``"units"`` where the moved units sit
#: (True: each where it carries its symbol, :func:`_moved_unit_shift`; False: the first order's, at its symbol whatever the transmitter's FFE)
_TX_MODEL = {"exact": None, "beyond": "two_point", "rj": "second", "shift": True, "units": True}


def _takes_tx_jitter(tx) -> bool:
    """Whether the pattern path moves a transmitter's symbols by their own offsets: it declares random or dual-Dirac
    jitter (``jitter_rj_ui``, ``jitter_dd_ui``), which its jittered hold draws symbol by symbol."""
    return bool(getattr(tx, "jitter_rj_ui", 0.0) or getattr(tx, "jitter_dd_ui", 0.0))


@dataclass
class _HeldOffsets(PamTransmitter):
    """The transmitter with its jitter set, not drawn: symbol n of a pass moved by ``offsets_ui[n]``, through the transmitter's own
    jittered hold (its ``jitter_mode``: each symbol's whole pulse, or each transition; its ``jitter_point``), so every other part of
    its output is as the time-domain engine gives it. Private to the pattern path."""

    offsets_ui: object = None

    @property
    def has_jitter(self) -> bool:
        return True

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        state = super().init_state(timebase, rng)
        state["jitter"] = pattern_noise_new(np.asarray(self.offsets_ui, dtype=float))
        return state


def _offset_pass(quiet, plan: _Plan, symbols, offsets_ui) -> np.ndarray:
    """A noiseless pass over ``symbols`` with each symbol moved by its offset (:class:`_HeldOffsets`), up to the sampler: the waveform
    at the sampler's input, the hold's delay taken off, so that its samples line up with a quiet pass's over the same symbols (the
    blocks after the sampler are left out: the receiver from the sampler on is linear in the quiet link, :func:`_decide`)."""
    from linkelf.blocks.link import Link
    from linkelf.engines.timedomain.engine import TimeDomainEngine

    link = quiet.link
    tx = link.blocks[plan.tx]
    held = _HeldOffsets(**{f.name: getattr(tx, f.name) for f in dataclasses.fields(tx) if f.init}, offsets_ui=offsets_ui)
    through = list(link.through)
    upto = through[: through.index(plan.sampler) + 1]
    blocks = {n: b for n, b in link.blocks.items() if n not in through or n in upto}
    blocks[plan.tx] = held
    blocks[plan.sampler] = SampleDelay(plan.sampler, 0, link.blocks[plan.sampler].timebase)
    prefix = Link(blocks, tuple(upto), [], [r for r in link.routes if r.source in blocks and r.target in blocks],
                  adapters={}, feeds=dict(link.feeds), feed_symbols=dict(link.feed_symbols))
    with _noise_said_by_the_caller():                # as _td_pass: the walk says it, once
        r = TimeDomainEngine().run(dataclasses.replace(quiet, link=prefix), Stimulus("symbols", symbols=np.asarray(symbols)),
                                   int(np.size(symbols)), record=(plan.sampler,), seed=_PASS_SEED, skip_ui=0)
    start, values = r.values["outputs"][plan.sampler]
    if int(start) != 0:
        raise RuntimeError("a pass's waveform starts at its first sample")
    return np.asarray(values, dtype=float)[int(held.delay_samples) - int(tx.delay_samples):]


class _TxMoves(NamedTuple):
    """The passes with a transmitter's symbols moved by set offsets (:func:`_tx_moves`), over the last ``n`` symbols
    of a pass, from ``first`` on, their waveforms at the sampler's input against a pass with none (float32: they are differences)."""

    mode: str
    rj_ui: float
    dd_ui: float
    step_ui: float
    first: int                         # the moved passes' first symbol in the pass
    period: int                        # P: the stride of the slope passes, the size of each reach
    lo: int                            # the decisions' reach: positions lo .. lo + P - 1 (0 the decision's own symbol, later below)
    lo_edge: int                       # the edges' reach, about the symbol after each edge
    block: tuple                       # the decisions' exact positions, consecutive ones
    code: object                       # (2^E, L): the waveforms with every symbol moved by +-A as the code sets (None with no A)
    slopes: object                     # (P, L): per residue r, the waveform's change per UI of offset of the symbols n = r mod P
    passes: dict                       # the passes run, by kind
    curves: object = None              # (P, L): per residue r, the change at +step plus the change at -step; or,
    #                                    read at the decisions ``curve_at`` (their UIs and the instant), (P, n)
    curve_at: object = None            # (ks, lock_ui) where ``curves`` holds reads; None: waveforms
    shift: int = 0                     # the moved unit's UIs after its symbol (:func:`_moved_unit_shift`)


def _code_signs(q, symbols, n_exact: int = _EXACT) -> np.ndarray:
    """The sign each symbol (its index in the pass) is moved by in code pass ``q`` (:func:`_tx_moves`): bit ``n mod E`` of q, E the
    exact block's size, so that any E consecutive symbols take every combination of signs over the 2^E passes; ``q`` an integer, or one
    per read broadcast against ``symbols``."""
    return 1.0 - 2.0 * (np.right_shift(np.asarray(q, dtype=np.int64), np.asarray(symbols, dtype=np.int64) % int(n_exact)) % 2)


def _tx_reach(conf, plan: _Plan, win: PatternWindow, n_levels: int, mode: str, step_ui: float) -> tuple:
    """The positions whose moves reach a decision and a bang-bang detector's edge, from the small-signal response's
    slope: the cursors at the decision (through the Rx FFE) and at the edge sample (half a UI earlier, at the sampler), each measured at
    the sampling instant moved by +-``step_ui``. A symbol's move changes a sample by its pulse's slope there (``"pulse"``); a
    transition's by the impulse response, the slopes summed from the earliest cursor on (``"edge"``). The reach of each is the span of
    positions at least :data:`_REACH_TOLERANCE` of its largest; P, the larger span, at least :data:`_EXACT`. The decisions' exact block
    is the :data:`_EXACT` consecutive positions of the largest summed sensitivity; the edge's, the symbols either side of it (positions
    0 and 1).

    Returns ``(lo, lo_edge, P, block)``: positions in the window's convention (0 the decision's own symbol, or the symbol after the
    edge; a later symbol below 0)."""
    base = conf.link.blocks[plan.sampler]
    m = base.timebase.samples_per_ui

    def sensitivity(at, until_ffe):
        h = []
        for s in (1, -1):
            moved = dataclasses.replace(conf, link=conf.link.replace(plan.sampler, base.with_settings(
                phase_samples=float(base.phase_samples) + at + s * step_ui * m)))
            h.append(_small_signal(_quiet(moved, plan)[0], plan, n_levels, until_ffe=until_ffe))
        slope = (h[0]["h"] - h[1]["h"]) / (2 * step_ui)
        return h[0]["lags"] - int(win.delay_ui), np.abs(np.cumsum(slope) if mode == "edge" else slope)

    def span(c, s, keep=()):
        on = np.r_[c[s >= _REACH_TOLERANCE * float(np.max(s))], keep].astype(np.int64)
        return int(on.min()), int(on.max())

    def start(c, s, size, keep=()):
        """The first of ``size`` consecutive positions holding ``keep`` of the largest summed sensitivity."""
        sums = np.convolve(s, np.ones(size), mode="valid")             # positions c[i] .. c[i] + size - 1
        ok = np.ones(sums.size, dtype=bool) if not keep else (c[: sums.size] <= min(keep)) & (c[: sums.size] + size - 1 >= max(keep))
        return int(c[int(np.argmax(np.where(ok, sums, -1.0)))])

    shift = _moved_unit_shift(conf.link.blocks[plan.tx])
    c_d, s_d = sensitivity(0.0, False)
    c_e, s_e = sensitivity(-m / 2, True)
    c_d, c_e = c_d - shift, c_e - shift                                  # the moved units' positions
    pair = (-shift, 1 - shift)                                          # the units either side of an edge
    lo, hi = span(c_d, s_d)
    lo_e, hi_e = span(c_e, s_e, keep=pair)
    # P, the larger reach, at most the window's size: a longer reach keeps the positions that reach most
    period = min(max(hi - lo + 1, hi_e - lo_e + 1, _EXACT), max(int(win.size), _EXACT))
    lo = start(c_d, np.where((c_d >= lo) & (c_d <= hi), s_d, 0.0), period) if hi - lo + 1 > period else lo
    lo_e = start(c_e, np.where((c_e >= lo_e) & (c_e <= hi_e), s_e, 0.0), period, keep=pair) if hi_e - lo_e + 1 > period else lo_e
    within = np.where((c_d >= lo) & (c_d < lo + period), s_d, 0.0)
    size = _exact_size(c_d, within, period)
    first = start(c_d, within, size)
    first = min(max(first, lo), lo + period - size)
    return lo, lo_e, period, tuple(range(first, first + size))


def _moved_unit_shift(tx) -> int:
    """How many UIs after its symbol a transmitter's moved unit carries the symbol's main part: 0 where its hold moves
    each symbol (``jitter_point="symbol"``, or an FFE of one tap); where it moves each UI of its FFE's output, D, the index of the
    FFE's largest tap, since output UI n carries symbol n - D through it (with :data:`_TX_MODEL`'s ``"units"`` False, 0 whatever the FFE)."""
    taps = np.atleast_1d(np.asarray(getattr(tx, "ffe_taps", (1.0,)), dtype=float))
    if not _TX_MODEL.get("units", True) or str(getattr(tx, "jitter_point", "symbol")) != "output" or taps.size <= 1:
        return 0
    return int(np.argmax(np.abs(taps)))


def _exact_size(c, s, period: int) -> int:
    """The exact block's size: :data:`_TX_MODEL`'s, or from :data:`_EXACT` on, grown by one while a position outside
    the block of that size with the largest summed sensitivity moves a decision by at least :data:`_EXACT_FRACTION` of the largest
    move, at most :data:`_EXACT_MAX` and the reach; ``s`` each position's sensitivity (0 outside the reach)."""
    given = _TX_MODEL.get("exact")
    if given is not None:
        return int(min(given, period))
    top = float(np.max(s))
    size = _EXACT
    while size < min(_EXACT_MAX, period):
        sums = np.convolve(s, np.ones(size), mode="valid")
        i = int(np.argmax(sums))
        outside = np.r_[s[:i], s[i + size:]]
        if not outside.size or float(np.max(outside)) < _EXACT_FRACTION * top:
            break
        size += 1
    return size


def _tx_moves(conf, plan: _Plan, p: _Pass, tx, n_levels: int, step_ui: float, at=None) -> _TxMoves:
    """The passes with the transmitter's symbols moved by set offsets, over the pass's last period and the slack before it (the module notes, "The transmitter's jitter"):

    - **The code passes** (with a dual-Dirac A): 2^E, E the exact block's size (:func:`_tx_reach`), every symbol moved
      by +-A, symbol n by bit ``n mod E`` of the pass's number (:func:`_code_signs`), so that the E consecutive symbols about any
      decision, or the two about any edge, take each of their combinations once. Each decision and each edge is read in every pass:
      the moves of the symbols beyond the exact ones are taken off (:func:`_tx_decisions`, :class:`_TxEdges`).
    - **The slope passes**: for each residue r of P, two, the symbols n = r mod P moved by +-``step_ui``: within a reach of P positions
      each decision and each edge sees one symbol moved, so the central difference is its sensitivity to that symbol's offset, and the
      changes at +-``step_ui`` added (``curves``, with a dual-Dirac or the random jitter to second order) its curvature at whole-sample
      offsets.
    - **The pass with no offset**, with a dual-Dirac or the curvature to read.

    A move is read against a pass with no offset over the same symbols (the same hold, so the same delay); the receiver from the
    sampler on is linear in the quiet link, so a decision's change is the change of the waveform through it. Each pass runs the blocks
    up to the sampler (:func:`_offset_pass`)."""
    mode, rj, dd = str(tx.jitter_mode), float(tx.jitter_rj_ui), float(tx.jitter_dd_ui)
    lo, lo_e, period, block = _tx_reach(conf, plan, p.win, n_levels, mode, step_ui)
    first = max(0, p.symbols.size - p.period - 2 * p.span - 64)
    symbols = p.symbols[first:]
    index = first + np.arange(symbols.size)
    size = len(block)
    second = bool(dd) or bool(rj and _TX_MODEL["rj"] == "second")       # each position's curvature is read
    passes = {"plain": 1, "code": 0, "slope": 2 * period}
    code = None
    plain = _offset_pass(p.quiet, plan, symbols, np.zeros(symbols.size)) if (dd or second) else None
    if dd:
        code = np.stack([(_offset_pass(p.quiet, plan, symbols, dd * _code_signs(q, index, size)) - plain).astype(np.float32)
                         for q in range(1 << size)])
        passes["code"] = 1 << size
    if plain is None:
        passes["plain"] = 0
    read = None
    if at is not None:                                                  # the decisions known: the curvature read at them, not kept
        ks, lock_ui = at

        def read(wave):
            k0, z = _decide(p.quiet.link, plan, (0, wave), symbols, tau_ui=float(lock_ui), through_dfe=False, delay_ui=p.win.delay_ui)
            return z[np.asarray(ks) - first - k0]

    slopes, curves = [], []
    for r in range(period):
        on = (index % period) == r
        up = _offset_pass(p.quiet, plan, symbols, np.where(on, step_ui, 0.0))
        down = _offset_pass(p.quiet, plan, symbols, np.where(on, -step_ui, 0.0))
        slopes.append(((up - down) / (2 * step_ui)).astype(np.float32))
        if second:                                                       # the change at +h plus that at -h
            change = (up + down - 2.0 * plain).astype(np.float32)
            curves.append(change if read is None else read(change))
    return _TxMoves(mode, rj, dd, float(step_ui), int(first), int(period), int(lo), int(lo_e), block, code, np.stack(slopes), passes,
                    np.stack(curves) if curves else None, None if read is None else (np.asarray(at[0]), float(at[1])),
                    _moved_unit_shift(tx))


def _positions(moves: _TxMoves, symbol, lo: int) -> np.ndarray:
    """For each residue r of the slope passes (rows) and each read (columns, its symbol ``symbol``), the position of the symbol moved
    within the reach lo .. lo + P - 1: symbol - c = r mod P."""
    s = np.asarray(symbol, dtype=np.int64)
    return lo + (s[None, :] - np.arange(moves.period)[:, None] - lo) % moves.period


def _by_position(moves: _TxMoves, values, symbol, lo: int) -> np.ndarray:
    """The slope passes' reads (rows by residue, ``values[r, j, ...]``) reordered by position (rows ``c - lo``)."""
    pos = _positions(moves, symbol, lo) - lo
    out = np.empty_like(values)
    cols = np.arange(values.shape[1])
    for r in range(moves.period):
        out[pos[r], cols] = values[r]
    return out


def _node_square(step_ui: float, node_ui: float) -> float:
    """u^2 at ``step_ui`` read as the hold reads it, linearly between the whole-sample offsets m h (``node_ui``): the change at +-step
    of a response whose values at the nodes are s u + k u^2 / 2 add to k times this."""
    m = np.floor(step_ui / node_ui)
    return float(m * m * node_ui * node_ui + (2 * m + 1) * node_ui * (step_ui - m * node_ui))


class _TxAtDecisions(NamedTuple):
    """The transmitter's jitter at the decisions (:func:`_tx_decisions`)."""

    points: np.ndarray                 # (n, 2^E) the exact block's dual-Dirac combinations, the others' moves taken off; (n, 1) with no A
    slope: np.ndarray                  # (P, n) s_c: each position's sensitivity at no offset
    curvature: np.ndarray              # (P, n) k_c: its second derivative at whole-sample offsets (0 where not read)
    exact: np.ndarray                  # (P,) bool: the exact block's positions
    random: np.ndarray                 # (n,) sigma_RJ^2 sum s_c^2, the random jitter at first order
    spread: np.ndarray                 # (n,) A^2 sum s_c^2 over the others, their dual-Dirac at first order


def _tx_decisions(moves: _TxMoves, p: _Pass, plan: _Plan, ks, lock_ui, rj_ui, dd_ui, node_ui) -> _TxAtDecisions:
    """The transmitter's jitter at the decisions ``ks`` read at ``lock_ui``: each decision's dual-Dirac on its
    exact positions, every combination of their offsets as the code passes read it with the other positions' moves taken off (the
    2^E points, equally likely); s_c, the slope passes' sensitivity of the decision to the offset of the symbol at position c, and k_c,
    its curvature at whole-sample offsets (``node_ui`` apart), from the changes at +-``step`` and the pass with none. The other positions'
    moves are taken off the code passes as each moves the decision: s_c D + k_c-term at D = +-A, the hold's own interpolation of
    s u + k u^2 / 2 (:func:`~linkelf.core.analysis.patterns.moved_symbol_error`), so that their own two points carry their second-order
    shift; or, with :data:`_TX_MODEL`'s ``"beyond"`` ``"gaussian"`` (the first order's model), at first order, the shift left in the points (or
    taken off too, its ``"shift"`` False). ``rj_ui`` and ``dd_ui`` are the transmitter's sigma_RJ and A (the code passes move by
    ``moves.dd_ui``, the same)."""
    d = p.win.delay_ui
    symbols = p.symbols[moves.first:]

    def at_lock(wave):
        k0, z = _decide(p.quiet.link, plan, (0, wave), symbols, tau_ui=float(lock_ui), through_dfe=False, delay_ui=d)
        return z[np.asarray(ks) - moves.first - k0]

    own = np.asarray(ks) - d                                           # each decision's symbol
    s = _by_position(moves, np.stack([at_lock(w) for w in moves.slopes]), own, moves.lo)     # (P, n): positions lo ..
    k = np.zeros_like(s)
    if moves.curves is not None:
        read_at = moves.curve_at
        if read_at is not None and np.array_equal(read_at[0], np.asarray(ks)) and read_at[1] == float(lock_ui):
            reads = moves.curves                                        # read at these decisions already
        elif read_at is not None:
            raise RuntimeError("the curvature was read at other decisions than these")
        else:
            reads = np.stack([at_lock(w) for w in moves.curves])
        k = _by_position(moves, reads, own, moves.lo) / _node_square(moves.step_ui, node_ui)
    random = float(rj_ui) ** 2 * np.sum(s ** 2, axis=0)
    c = moves.lo + np.arange(moves.period)
    exact = np.isin(c, moves.block)
    if moves.code is None:
        return _TxAtDecisions(np.zeros((own.size, 1)), s, k, exact, random, np.zeros(own.size))
    rest = ~exact
    spread = float(dd_ui) ** 2 * np.sum(s[rest] ** 2, axis=0)
    size = len(moves.block)
    whole = _TX_MODEL["beyond"] == "two_point" or not _TX_MODEL["shift"]     # each other position's move taken off whole
    points = np.empty((own.size, 1 << size))
    for q in range(1 << size):
        signs = _code_signs(q, own[None, :] - c[rest][:, None], size)   # the code's sign of each other position
        if whole:
            off = PT.moved_symbol_error(s[rest], k[rest], float(dd_ui) * signs, node_ui)
            points[:, q] = at_lock(moves.code[q]) - np.sum(off, axis=0)
        else:
            points[:, q] = at_lock(moves.code[q]) - float(dd_ui) * np.sum(signs * s[rest], axis=0)
    return _TxAtDecisions(points, s, k, exact, random, spread)


def _tx_terms(at: _TxAtDecisions, rj_ui: float, dd_ui: float, node_ui: float) -> tuple:
    """What of the transmitter's jitter stays in each decision's Gaussian, and the terms read by their own distributions (:class:`~linkelf.core.analysis.patterns.JitterTerms`), as :data:`_TX_MODEL` says:

    - the random jitter, ``"second"``: each position by its own distribution, its error the hold's interpolation of s u + k u^2 / 2
      between whole samples; a position whose curvature is 0 at every decision, and which takes no dual-Dirac here, is linear, a
      Gaussian of sigma_RJ^2 s_c^2, so that with no curvature anywhere the decisions are the first order's to the bit; ``"first"``:
      sigma_RJ^2 sum s_c^2 in the Gaussian;
    - the other positions' dual-Dirac, ``"two_point"``: each position's own two points about its move, with the random jitter on
      them; ``"gaussian"``: A^2 sum s_c^2 in the Gaussian.

    Returns ``(terms or None, random variance (n,), dual-Dirac variance (n,), {"rj", "tx_dd"}: the terms' variances (n,))``, the two
    variances those left in the Gaussian."""
    s, k = at.slope.T, at.curvature.T                                   # (n, P)
    n = s.shape[0]
    second = _TX_MODEL["rj"] == "second" and rj_ui > 0
    two = (~at.exact) & (dd_ui > 0) & (_TX_MODEL["beyond"] == "two_point")
    zero = {"rj": np.zeros(n), "tx_dd": np.zeros(n)}
    if not second:
        random = at.random
        spread = at.spread if not np.any(two) else np.zeros(n)
        if not np.any(two):
            return None, random, spread, zero
        terms = PT.JitterTerms(np.where(two, s, 0.0), np.where(two, k, 0.0), 0.0, float(dd_ui), two, node_ui)
        return terms, random, spread, {"rj": np.zeros(n), "tx_dd": PT._jitter_moments(np.arange(n), terms)[1]}
    linear = np.all(k == 0, axis=0) & ~two                              # a position whose error is linear: Gaussian, first order
    random = float(rj_ui) ** 2 * np.sum(s[:, linear] ** 2, axis=1) if np.any(linear) else np.zeros(n)
    if np.all(linear):
        random = at.random                                              # the first order's own sum, to the bit
    spread = at.spread if (dd_ui > 0 and _TX_MODEL["beyond"] == "gaussian") else np.zeros(n)
    if np.all(linear):
        return None, random, spread, zero
    keep = ~linear
    terms = PT.JitterTerms(np.where(keep, s, 0.0), np.where(keep, k, 0.0), float(rj_ui), float(dd_ui), two,
                           node_ui)
    rows = np.arange(n)
    rj_only = PT.JitterTerms(terms.slope, terms.curvature, float(rj_ui), float(dd_ui), np.zeros_like(two), node_ui)   # about +-A
    var_rj = PT._jitter_moments(rows, rj_only)[1]
    var_dd = np.zeros(n)
    if np.any(two):
        dd_only = PT.JitterTerms(np.where(two, s, 0.0), np.where(two, k, 0.0), 0.0, float(dd_ui), two, node_ui)
        var_dd = PT._jitter_moments(rows, dd_only)[1]
    return terms, random, spread, {"rj": var_rj, "tx_dd": var_dd}


class _TxEdges:
    """The transmitter's jitter at a bang-bang detector's edges, for :func:`_bb_edge_curve`: at each offset, each
    edge's sample with the two symbols either side of it moved by their own dual-Dirac offsets, in each of the four combinations (the
    code passes, the other positions' moves taken off at first order), and the variance the random jitter and the other positions'
    dual-Dirac add, at first order. Both are read from the moved passes' samples about each edge: the changes the moves make by the
    sampler's own interpolation between them, as the sampler reads a moved waveform, the sensitivities linearly between them, as they
    change slowly against the edge's sign."""

    def __init__(self, moves: _TxMoves, p: _Pass, plan: _Plan, edge_ui, span_ui: float):
        smp = p.quiet.link.blocks[plan.sampler]
        self.m = m = smp.timebase.samples_per_ui
        self.interp = smp.interp
        self.sign = -1.0 if getattr(plan, "negate", False) else 1.0
        self.moves = moves
        pos = np.asarray(edge_ui) * m + (float(smp.phase_samples) - m / 2) - moves.first * m     # in the moved passes' samples
        self.frac = float(np.mod(float(smp.phase_samples) - m / 2, 1.0))                        # each edge's place between samples
        at = np.rint(pos - self.frac).astype(np.int64)
        k = int(np.ceil(span_ui * m))
        self.j0 = -k - 2
        near = at[:, None] + np.arange(self.j0, k + 3)[None, :]         # the samples about each edge, over the span and a few more
        own = np.asarray(edge_ui) - p.win.delay_ui                     # the symbol after each edge
        reads = np.stack([w[near] for w in moves.slopes])               # (P, n, samples)
        self.s = np.ascontiguousarray(np.moveaxis(_by_position(moves, reads, own, moves.lo_edge), 2, 0), dtype=np.float32)
        self.size = near.shape[1]
        c = moves.lo_edge + np.arange(moves.period)
        pair = (-moves.shift, 1 - moves.shift)                          # the units either side of the edge
        self.rest = ~np.isin(c, pair)
        self.code = None
        if moves.code is not None:
            # the passes giving each combination of the two symbols' signs, the block's other symbols at +A
            size = len(moves.block)
            r0, r1 = (own + moves.shift) % size, (own + moves.shift - 1) % size
            q = np.stack([(b0 << r0) | (b1 << r1) for b0 in (0, 1) for b1 in (0, 1)])                 # (4, n)
            self.signs = np.stack([_code_signs(qq, own[None, :] - c[self.rest][:, None], size) for qq in q])  # (4, rest, n)
            self.code = np.ascontiguousarray(np.moveaxis(moves.code[q[:, :, None], near[None, :, :]], 2, 0))     # (samples, 4, n)

    def __call__(self, tau):
        """``(moved (J, n), variance (n,))``: each combination's change of the edge samples at offset ``tau`` (J = 4, or 1 with no
        dual-Dirac), as the receiver's DSP reads them, and the variance the first-order terms add."""
        u = self.frac + float(tau) * self.m - self.j0                  # from the first sample read, in samples
        i = int(min(max(np.floor(u), 0), self.size - 2))
        f = min(max(u - i, 0.0), 1.0)
        s = (1.0 - f) * self.s[i] + f * self.s[i + 1]                   # (P, n)
        mv = self.moves
        variance = mv.rj_ui ** 2 * np.sum(s ** 2, axis=0, dtype=float)
        if self.code is None:
            return np.zeros((1, s.shape[1])), variance
        rest = s[self.rest]
        variance = variance + mv.dd_ui ** 2 * np.sum(rest ** 2, axis=0, dtype=float)
        if self.interp == "linear":
            moved = (1.0 - f) * self.code[i] + f * self.code[i + 1]
        else:                                                           # the sampler's cubic (detection._interpolate)
            j = int(min(max(np.floor(u), 1), self.size - 3))
            v = u - j
            moved = (-v * (v - 1) * (v - 2) / 6 * self.code[j - 1] + (v + 1) * (v - 1) * (v - 2) / 2 * self.code[j]
                     - (v + 1) * v * (v - 2) / 2 * self.code[j + 1] + (v + 1) * v * (v - 1) / 6 * self.code[j + 2])
        moved = moved - mv.dd_ui * np.einsum("jcn,cn->jn", self.signs, rest)
        return self.sign * moved, variance


#: where a photodiode's shot noise arises: in the junction, before the diode's pole, which shapes it with the signal
#: (density 2 q i abs(H_pd)^2). False: after the pole, white at the diode's output on the filtered current, as the package took it
#: before; a private switch, for the tests that hold the earlier figures to the bit
_SHOT_AT_JUNCTION = True


def _junction_current(pd, got) -> tuple:
    """A pass's photocurrent where its shot noise arises, in the junction before the diode's pole: the square law's
    current, R times the received power, with the dark current. ``(first sample, current)``."""
    s0, p = got["power"]
    return s0, float(pd.responsivity_a_per_w) * np.asarray(p, dtype=float) + float(pd.dark_current_a)


def _optical_variances(quiet_link, plan: _Plan, path, link, got, at, taps, m, fs) -> dict:
    """Shot noise, the laser's RIN and its phase noise of each decision, at its instant ``at`` (a sample of the pass) through the Rx
    FFE's ``taps`` (None: at the sampler): ``shot``, ``rin`` and ``phase``, each only when the link has it. Shot noise 2 q (i + I_d) of
    each pattern's own current in the junction, before the diode's pole and through it; every RIN and the phase noise by the field method, on one component or two and
    through a ring's propagator; the filters' responses only where it gives up, a pass that records no modulator
    field."""
    out = {}
    pd = link.blocks[plan.pd]
    n_fft = 1 << 15
    if pd.shot_noise:
        # shot noise arises in the junction, before the diode's pole: its density is 2 q i |H_pd|^2, i the square law's current
        # with the dark current, before the pole; through the pole and what follows it to the decision
        r = _with_ffe(_response_after(path, plan, from_pd_filter=_SHOT_AT_JUNCTION, fs=fs, n=n_fft), taps, m)
        s0, i = _junction_current(pd, got) if _SHOT_AT_JUNCTION else got["current"]
        per = 2 * ELEMENTARY_CHARGE_C * np.maximum(np.asarray(i, dtype=float), 0.0) * fs / 2
        out["shot"] = PT.nonstationary_variance(per, r, at - int(s0))
    rin = _rin_source(link, plan)
    linewidth = _linewidth(link.blocks[plan.light]) if plan.light else 0.0
    echoes = _echo_copies(quiet_link, plan) if plan.light else {}
    field = None
    if rin is not None or linewidth:
        field = _laser_noise_on_the_field(quiet_link, plan, path, got, at, taps, m, fs, rin=rin, linewidth=linewidth)
    if field is not None:
        out["rin"], out["phase"] = field
    if rin is not None and field is None:
        r = _with_ffe(_rin_response(path, link, plan, rin, fs=fs, n=n_fft, echoes=echoes), taps, m)
        s0, p = got["power"]
        per = (pd.responsivity_a_per_w * np.asarray(p, dtype=float)) ** 2 * fs / 2
        out["rin"] = PT.nonstationary_variance(per, r, at - int(s0))
    if field is None and linewidth:
        r = _with_ffe(_phase_noise_response(path, link, plan, linewidth, fs=fs, n=n_fft, echoes=echoes), taps, m)
        s0, p = got["power"]
        per = (pd.responsivity_a_per_w * np.asarray(p, dtype=float)) ** 2 * fs / 2
        out["phase"] = PT.nonstationary_variance(per, r, at - int(s0))
    return out


# ------------------------------------------------------------------ a clock recovery loop on the patterns

def _mm_mean(p: _Pass, plan: _Plan, ks, levels, tau) -> float:
    """A Mueller-Muller detector's mean output over the noiseless pass, the sampling instant moved by ``tau`` UI: z_k = y_k a_(k-1)
    - y_(k-1) a_k, y the slicer's input (after the Rx FFEs and the DFE, fed the symbols sent) and a the decisions' levels
    (``pam_levels``), as the time-domain loop reads it (:func:`~linkelf.core.signal.dsp.cdr.mm_phase_detector`)."""
    k0, y = _decide(p.quiet.link, plan, p.got["wave"], p.symbols, tau_ui=float(tau), delay_ui=p.win.delay_ui)
    a = levels[p.symbols]
    d = p.win.delay_ui
    return float(np.mean(y[ks - k0] * a[ks - 1 - d] - y[ks - 1 - k0] * a[ks - d]))


def _mm_lock(p: _Pass, plan: _Plan, ks, n_levels: int, name: str) -> tuple:
    """A Mueller-Muller loop's lock and gain from the noiseless pass: its S-curve on :data:`_S_OFFSETS`, the falling zero nearest the
    sampler's own phase (refined by Brent's method) and minus the slope there (a central difference of :data:`_MM_STEP_UI`). Zero-mean
    noise does not move the mean, so the curve is exact for the patterns (the window's symbols independent and equally likely).

    Returns ``(lock_ui, gain, mean)``."""
    levels = pam_levels(int(n_levels))

    def s(tau):
        return _mm_mean(p, plan, ks, levels, tau)

    mean = np.array([s(t) for t in _S_OFFSETS])
    falling = np.flatnonzero((mean[:-1] > 0) & (mean[1:] <= 0))
    if falling.size == 0:
        raise ValueError(f"{name}: the Mueller-Muller detector's S-curve over the patterns has no falling zero crossing within half a "
                         "UI of the sampler's phase: move the sampler's phase_samples towards the eye's centre")
    i = int(falling[np.argmin(np.abs(_S_OFFSETS[falling]))])
    lo, hi = float(_S_OFFSETS[i]), float(_S_OFFSETS[i + 1])
    lock = hi if mean[i + 1] == 0 else float(optimize.brentq(s, lo, hi, xtol=1e-9))
    gain = (s(lock - _MM_STEP_UI) - s(lock + _MM_STEP_UI)) / (2 * _MM_STEP_UI)
    return lock, float(gain), mean


def _edges_at(p: _Pass, plan: _Plan, ks_edge, tau) -> np.ndarray:
    """The noiseless edge samples of sampler UIs ``ks_edge``, the instant moved by ``tau`` UI: half a UI before each data sample, read
    from the pass's waveform at the sampler's input as the sampler reads it (its interpolation, its arithmetic); negated where the
    receiver corrects the polarity, as its DSP reads them (``plan.negate``)."""
    smp = p.quiet.link.blocks[plan.sampler]
    m = smp.timebase.samples_per_ui
    s0, wave = p.got["wave"]
    pos = ks_edge * m + (float(smp.phase_samples) - m / 2) + float(tau) * m
    edges = _interpolate(np.asarray(wave, dtype=float), pos, int(s0), smp.interp)
    return -edges if getattr(plan, "negate", False) else edges


def _bb_edge_curve(p: _Pass, plan: _Plan, ks, delay_ui: int, n_levels: int, transitions: str, sigma_v, *, span_ui=1.0,
                   min_step_ui=1e-5, max_knots=4000, decided=None, moves=None) -> BB.BbEdgeCurve:
    """A bang-bang detector's mean output over the noiseless pass against the sampling offset, with each window's own Gaussian noise at
    its edge sample (``sigma_v``, one per decision) and no jitter: a :class:`~linkelf.core.analysis.bb_detector.BbEdgeCurve`.

    The decision of UI k pairs the levels a_(k-1), a_k with the edge sample of sampler UI k - ``delay_ui`` (the loop's declared
    decision delay), as the time-domain detector does (:func:`~linkelf.core.signal.dsp.cdr.bb_phase_detector`); on a transition it uses
    it reports sign(a_(k-1) - a_k) sign(e + n), whose mean over the noise is sign(a_(k-1) - a_k) (2 Phi(e / sigma) - 1). With
    ``decided`` (:func:`_bb_decided`) the two decisions are the loop's own: each window's sign is the detector's decided
    sign over their error ratio at the offset (:func:`~linkelf.core.analysis.bb_detector.bb_decided_sign`), on every window, a
    transition or not. The mean over the period, zeros on the UIs it does not use, is the curve, at knots refined as
    :func:`~linkelf.core.analysis.bb_detector.bb_edge_curve` refines them (a quarter sample, halved where two knots differ by more
    than p_t / 200, down to ``min_step_ui``).

    With ``moves`` (:func:`_tx_moves`) the transmitter's jitter is on the curve as its symbols move, not as a jitter of
    the sampling instant: each edge's sample with the symbols either side of it at their dual-Dirac offsets, the four combinations
    equally likely, and the random jitter and the other symbols' dual-Dirac at first order in its Gaussian (:class:`_TxEdges`), as
    :func:`~linkelf.core.analysis.bb_detector.bb_edge_curve` takes a transmitter's offsets on the walk (``tx_offsets_ui``). The
    transmitter's jitter is then not to smooth the curve again. That curve is smooth on the scale of the jitter, so its knots start a
    sample apart and an interval is halved where its midpoint lies more than p_t / 4000 off the line between its ends (the knots of a
    curve with no jitter, refined by their differences, would be some ten times as many)."""
    lv = pam_levels(int(n_levels))
    d = p.win.delay_ui
    ap, a = lv[p.symbols[ks - 1 - d]], lv[p.symbols[ks - d]]
    used = ((np.abs(ap + a) <= 1e-9) & (a != 0)) if transitions == "symmetric" else (ap * a < 0)
    if decided is not None:                                    # every window, weighted by its decided sign
        used = np.ones(ks.size, dtype=bool)
    sign = np.sign(ap - a)[used]
    at = (ks - int(delay_ui))[used]
    sigma = np.asarray(sigma_v, dtype=float)[used]
    pos = sigma > 0
    safe = np.where(pos, sigma, 1.0)
    n = ks.size

    def mean(tau):
        e = _edges_at(p, plan, at, tau)
        z = np.where(pos, 2.0 * ndtr(e / safe) - 1.0, np.sign(e))
        weight = sign if decided is None else decided(tau)
        return float(np.sum(weight * z) / n)

    m = p.quiet.link.blocks[plan.sampler].timebase.samples_per_ui
    pt = bb_transition_density(n_levels, transitions)
    if moves is not None:                                      # the transmitter's symbols moved
        # a window whose decided sign stays below 1e-12 at every offset of the decided signs' grid (two decisions alike, rarely in
        # error) adds less than that to the curve: it is left out
        keep = np.ones(at.size, dtype=bool)
        if decided is not None:
            grid = np.arange(-int(np.ceil(span_ui * m)) - 1, int(np.ceil(span_ui * m)) + 2) / m
            keep = np.max(np.abs(np.stack([decided(t) for t in grid])), axis=0) > 1e-12
        at_k, sigma_k = at[keep], sigma[keep]
        edges = _TxEdges(moves, p, plan, at_k, span_ui)

        def moved_mean(tau):
            e = _edges_at(p, plan, at_k, tau)
            g, extra = edges(tau)
            s = np.sqrt(sigma_k ** 2 + extra)
            x = e[None, :] + g
            live = s > 0
            if np.all(live):
                z = 2.0 * np.mean(ndtr(x / s), axis=0) - 1.0
            else:
                z = np.mean(np.where(live, 2.0 * ndtr(x / np.where(live, s, 1.0)) - 1.0, np.sign(x)), axis=0)
            weight = sign[keep] if decided is None else decided(tau)[keep]
            return float(np.sum(weight * z) / n)

        return _refined_curve(moved_mean, span_ui, 1.0 / m, pt / 4000, min_step_ui, max_knots, pt, n_levels, transitions,
                              "known" if decided is None else "decision-directed")
    tol = pt / 200
    step = 1.0 / (4 * m)
    k = int(np.ceil(span_ui / step))
    values = {float(t): mean(t) for t in np.linspace(-k * step, k * step, 2 * k + 1)}
    while len(values) < max_knots:
        t = np.array(sorted(values))
        s = np.array([values[x] for x in t])
        split = np.flatnonzero((np.abs(np.diff(s)) > tol) & (np.diff(t) > 2 * min_step_ui))
        if split.size == 0:
            break
        for i in split[: max_knots - len(values)]:
            mid = 0.5 * (t[i] + t[i + 1])
            values[float(mid)] = mean(mid)
    t = np.array(sorted(values))
    return BB.BbEdgeCurve(t, np.array([values[x] for x in t]), float(pt), int(n_levels), transitions,
                          "known" if decided is None else "decision-directed")


def _refined_curve(mean, span_ui, step, tol, min_step_ui, max_knots, pt, n_levels, transitions, decisions) -> BB.BbEdgeCurve:
    """A smooth curve's knots (:func:`_bb_edge_curve` with the transmitter's symbols moved): ``step`` apart over the span, then each
    interval halved while its midpoint lies more than ``tol`` off the line between its ends, down to ``min_step_ui``."""
    k = int(np.ceil(span_ui / step))
    values = {float(t): mean(t) for t in np.linspace(-k * step, k * step, 2 * k + 1)}
    todo = sorted(values)
    todo = list(zip(todo[:-1], todo[1:]))
    while todo and len(values) < max_knots:
        nxt = []
        for a, b in todo:
            if b - a <= 2 * min_step_ui or len(values) >= max_knots:
                continue
            mid = 0.5 * (a + b)
            values[mid] = mean(mid)
            if abs(values[mid] - 0.5 * (values[a] + values[b])) > tol:
                nxt += [(a, mid), (mid, b)]
        todo = nxt
    t = np.array(sorted(values))
    return BB.BbEdgeCurve(t, np.array([values[x] for x in t]), float(pt), int(n_levels), transitions, decisions)


def _bb_decided(p: _Pass, plan: _Plan, link, ks, n_levels: int, transitions: str, sigma_v, *, span_ui=1.0):
    """Each window's decided sign at any offset, for :func:`_bb_edge_curve`: the loop runs on its own decisions, so a
    window's decisions about its edge take their error ratio at the offset from their slicer input there (the DFE fed the symbols
    sent, as the pass takes it) and their noise at the data sample (``sigma_v``, each decision's own, with no jitter), between the
    slicer's thresholds; a DFE fed its own decisions carries the decision before each through its first tap
    (:func:`~linkelf.core.analysis.bb_detector.decided_signs`, the walk's shared code).

    The slicer's input is read at every sample of offset within ``span_ui`` and a sample more (:func:`_decide`), and the decided sign
    is linear between those offsets. Returns a function of the offset giving one sign per decision of ``ks``; None with no slicer to
    read (a link with no DFE) or levels other than the transmitter's."""
    if plan.dfe is None:
        return None
    dfe = link.blocks[plan.dfe]
    lv = pam_levels(int(n_levels))
    if np.size(dfe.levels_v) != lv.size:
        return None
    m = p.quiet.link.blocks[plan.sampler].timebase.samples_per_ui
    d = p.win.delay_ui
    grid = np.arange(-int(np.ceil(span_ui * m)) - 1, int(np.ceil(span_ui * m)) + 2) / m
    uis = ks[:, None] + np.array([-2, -1, 0])[None, :]          # each window's decisions of symbols k - 2, k - 1 and k
    sent = p.symbols[uis - d]
    k0, y0 = _decide(p.quiet.link, plan, p.got["wave"], p.symbols, delay_ui=d)
    means = np.array([np.mean(y0[uis - k0][sent == j]) for j in range(lv.size)])
    up = 1.0 if means[-1] >= means[0] else -1.0                  # a link may invert (a Mach-Zehnder past its quadrature)
    given = getattr(dfe, "thresholds_v", None)
    if given is not None:
        thresholds = np.sort(up * np.asarray(given, dtype=float))
    else:
        levels = np.sort(up * np.asarray(dfe.levels_v, dtype=float))
        thresholds = (levels[:-1] + levels[1:]) / 2
    sent_up = sent if up > 0 else lv.size - 1 - sent
    sigma = np.asarray(sigma_v, dtype=float)
    sigma = np.stack([np.r_[sigma[:2], sigma[:-2]], np.r_[sigma[:1], sigma[:-1]], sigma], axis=1)
    taps = np.asarray(getattr(dfe, "taps", ()), dtype=float)
    f1 = float(taps[0]) * float(np.max(np.abs(np.asarray(dfe.levels_v, dtype=float)))) if taps.size else 0.0
    propagates = getattr(dfe, "feedback", "decisions") == "decisions"
    rows = []
    for tau in grid:
        k1, y = _decide(p.quiet.link, plan, p.got["wave"], p.symbols, tau_ui=float(tau), delay_ui=d)
        # on the axis where the levels rise the decided signs are the link's times its sign
        rows.append(up * BB.decided_signs(up * y[uis - k1], sent_up, sigma, thresholds, n_levels, transitions, feedback_v=f1,
                                          propagates=propagates))
    rows = np.asarray(rows)

    def decided(tau):
        u = (float(tau) - grid[0]) * m
        i = int(min(max(np.floor(u), 0), grid.size - 2))
        f = min(max(u - i, 0.0), 1.0)
        return (1.0 - f) * rows[i] + f * rows[i + 1]

    return decided


def _decision_sigma(plan: _Plan, path, link, tx, p: _Pass, ss, ks, n_levels):
    """The Gaussian noise at each decision's data sample with no jitter, as :func:`pattern_walk` takes it there (the additive noise
    through the Rx FFE, the transmitter's through the small-signal response from its output after its DSP, ``ss["h_tx"]``, and each pattern's optical noise), for the decided sign of a bang-bang detector's curve (:func:`_bb_decided`); the
    reflections' interference is left out."""
    smp = p.quiet.link.blocks[plan.sampler]
    tb = smp.timebase
    m, f_b, fs = tb.samples_per_ui, 1 / tb.ui_s, 1 / tb.dt_s
    var = np.full(ks.size, _thermal_variance(path, link, plan, m, f_b))
    if tx.has_tx_noise and float(tx.tx_noise_rms_v):
        var = var + (float(tx.tx_noise_rms_v) / float(tx.amplitude_v)) ** 2 * float(np.sum(ss["h_tx"] ** 2))
    if plan.pd is not None:
        phase = int(round(float(smp.phase_samples)))
        for v in _optical_variances(p.quiet.link, plan, path, link, p.got, ks * m + phase, _ffe_taps(link, plan), m, fs).values():
            var = var + v
    return np.sqrt(var)


def _edge_variance(conf, plan: _Plan, path, link, tx, p: _Pass, ks, n_levels, *, delay_ui, mpi):
    """The Gaussian noise at a bang-bang detector's edge samples, each decision's own, read at the sampler's own edge instant: the
    voltage sources before the sampler carried to it (a per-UI source after it reaches no edge), the transmitter's noise through the
    small-signal response at the edge from its output after its DSP (:func:`_after_dsp`), and each pattern's optical
    noise at its edge instant before the Rx FFE (shot noise, the laser's RIN and phase noise, the reflections' interference as a
    Gaussian of its variance)."""
    smp = p.quiet.link.blocks[plan.sampler]
    tb = smp.timebase
    m, f_b, fs = tb.samples_per_ui, 1 / tb.ui_s, 1 / tb.dt_s
    var = np.full(ks.size, W._edge_noise_v(path, None, None, 0, m, f_b, 4096) ** 2)
    if tx.has_tx_noise and float(tx.tx_noise_rms_v):
        base = conf.link.blocks[plan.sampler]
        early = dataclasses.replace(conf, link=conf.link.replace(plan.sampler, base.with_settings(
            phase_samples=float(base.phase_samples) - m / 2)))
        h = _small_signal(_after_dsp(_quiet(early, plan)[0], plan), plan, n_levels, until_ffe=True)["h"]
        var = var + (float(tx.tx_noise_rms_v) / float(tx.amplitude_v)) ** 2 * float(np.sum(h ** 2))
    if plan.pd is not None:
        data = int(round(float(smp.phase_samples)))
        edge = int(round(float(smp.phase_samples) - m / 2))
        ks_edge = ks - int(delay_ui)
        for v in _optical_variances(p.quiet.link, plan, path, link, p.got, ks_edge * m + edge, None, m, fs).values():
            var = var + v
        pairs = _mpi_pairs(link, plan)
        if pairs:
            mains = ks - p.win.delay_ui
            offsets, v = _mpi(link, plan, path, p.got, pairs, ks_edge, mains, p.symbols[mains], edge, m, fs, n_levels,
                              exact=mpi == "exact", ffe=False, own_phase=data)
            var = var + v + np.var(offsets, axis=1)
    return np.sqrt(var)


def _same_pass(a: PatternWindow, b: PatternWindow) -> bool:
    """Whether a pass made for window ``a`` serves window ``b``: the same symbols read, exactly and as a tail."""
    return (a.method, a.order, a.pre, a.post, a.exact_pre, a.exact_post) == (b.method, b.order, b.pre, b.post, b.exact_pre, b.exact_post)


def _the_loop(conf, plan: _Plan, path, link, tx, p: _Pass, ss, window_of, *, n_levels, clock, mpi, sequence_symbols, seed,
              jitter_step_ui) -> tuple:
    """A clock recovery on the patterns: its lock and gain from the noiseless pass, the window read again at the lock
    (and the pass made again when it changes), and the jitter the loop leaves, as the walk takes it.

    The lock moves every sampling instant, so the small-signal response, and the window and delay it gives, are measured again there;
    a pass is made again when that window reads other symbols, and the lock is read again on it, at most :data:`_LOCK_PASSES` times.

    Returns ``(pass, small signal, PatternClock, margin, warnings)``: ``margin`` the UIs the lock's decisions kept short of the pass's
    last."""
    cdr = link.blocks[plan.cdr]
    if cdr.decision_delay_ui is None:                              # its decisions' delay, from the wiring
        cdr = dataclasses.replace(cdr, decision_delay_ui=wired_decision_delay(link, plan.sampler, plan.dfe))
    smp = link.blocks[plan.sampler]
    tb = smp.timebase
    m, f_b = tb.samples_per_ui, 1 / tb.ui_s
    rj_in, dd_in = jitter_levels(path)
    tones = clock_tones(path)
    reach = rj_in * 8 + dd_in + float(sum(abs(a) for a, _ in tones)) + 1.5     # the lock, an edge half a UI early, the jitter
    margin = int(np.ceil(max(reach, jitter_step_ui))) + 2
    pd = cdr.phase_detector                                         # through the clock recovery's contract
    if clock is not None and not pd.sign:
        raise NotImplementedError(f"{cdr.name}: a given lock point and gain are for a bang-bang detector; a {pd.label} detector's "
                                  "are read from the patterns")
    interp = W._interpolator(cdr)
    rotation = None if interp is None else W.clock_rotation(path)
    pi_tones = () if interp is None or not pd.sign else W._dominant(interp, rotation.ppm, f_b)
    # the transmitter's jitter on a bang-bang detector's curve as its symbols move: the curve holds it, so the jitter
    # that smooths the curve at the operating point is the other clocks' (a path with the transmitter's random and dual-Dirac taken off)
    moved = pd.edge_samples and clock is None and _takes_tx_jitter(tx)
    tx_dd = float(tx.jitter_dd_ui) if moved else 0.0
    smoothed = path_stages(link.replace(plan.tx, dataclasses.replace(tx, jitter_rj_ui=0.0, jitter_dd_ui=0.0)), curves="any")[0] if moved \
        else path
    said = []
    settled = False
    curve = operating = loop = None
    mean = np.zeros(0)
    sigma = None
    for _ in range(_LOCK_PASSES):
        k0, z0 = _decide(p.quiet.link, plan, p.got["wave"], p.symbols, delay_ui=p.win.delay_ui)
        ks = _decisions(p, k0, z0.size, margin)
        if pd.reads_slicer_input:
            lock, gain, mean = _mm_lock(p, plan, ks, n_levels, cdr.name)
        else:
            if clock is None:
                sigma = _edge_variance(conf, plan, path, link, tx, p, ks, n_levels, delay_ui=cdr.decision_delay_ui, mpi=mpi)
                decided = _bb_decided(p, plan, link, ks, n_levels, pd.transitions,          # on its own decisions
                                      _decision_sigma(plan, path, link, tx, p, ss, ks, n_levels))
                if moved and p.moves is None:
                    p = dataclasses.replace(p, moves=_tx_moves(conf, plan, p, tx, n_levels, jitter_step_ui))
                curve = _bb_edge_curve(p, plan, ks, cdr.decision_delay_ui, n_levels, pd.transitions, sigma, decided=decided,
                                       moves=p.moves if moved else None)
            operating, loop, _ = W._bb_clock(smoothed, None, 0.0, m, n_levels, cdr, f_b, clock=clock, interpolator_tones=pi_tones,
                                             curve=curve)
            lock, gain = float(operating.lock_ui), float(operating.gain)
        if lock == 0.0:
            settled = True
            break
        base = conf.link.blocks[plan.sampler]
        moved = dataclasses.replace(conf, link=conf.link.replace(plan.sampler, base.with_settings(
            phase_samples=float(base.phase_samples) + lock * m)))
        ss = _small_signal(_quiet(moved, plan)[0], plan, n_levels, tx_noise=_noisy(tx))
        win = window_of(ss)
        same = _same_pass(win, p.win) and win.delay_ui == p.win.delay_ui
        if not _same_pass(win, p.win):
            p = _noiseless_pass(conf, plan, win, n_levels, sequence_symbols, seed)
        elif win.delay_ui != p.win.delay_ui:                         # its moved passes' positions are about the decisions' symbols
            p = dataclasses.replace(p, win=win, quiet=_quiet(conf, plan, win.delay_ui)[0], moves=None)
        else:
            p = dataclasses.replace(p, win=win)                       # its cursors at the lock
        if same:
            settled = True
            break
    if not settled:
        said.append(f"{cdr.name}: the lock and the window read at it did not settle in {_LOCK_PASSES} passes: the pattern path takes the "
                    "last lock on the last window")
    if abs(lock) > float(smp.max_offset_ui):
        said.append(f"{cdr.name}: its lock, {lock:+.4f} UI, is beyond the sampler's max_offset_ui ({float(smp.max_offset_ui):g} UI), "
                    "where the time-domain loop's phase is clipped")
    if pd.reads_slicer_input:                                      # the loop at the patterns' gain over pd_gain, as it runs
        rj, clocked, interpolated, notes = W._mm_loop_jitter(path, cdr, gain, lock, interp, rotation, f_b, rj_in)
        dd = dd_in
        said.extend(notes)
    else:
        # the transmitter's dual-Dirac on the curve as its symbols move: an orbit's curve is smoothed by the other clocks'
        rj, dd, clocked, interpolated, notes, _ = W._bb_loop_jitter(path, cdr, operating, loop, pi_tones, interp, rotation, f_b, n_levels,
                                                                    rj_in, dd_in, curve=curve,
                                                                    edge_dd_ui=max(dd_in - tx_dd, 0.0) if moved else None)
        said.extend(notes)
        if curve is not None:
            mean = BB.bb_curve_at(curve, _S_OFFSETS, rj_ui=float(operating.edge_ui), dd_ui=max(float(dd_in) - tx_dd, 0.0),
                                  tones_ui=tuple(operating.tones_ui))[0]
    rj, dd = W._with_clock_jitter(clocked, rj, dd)
    said.extend(clocked.notes)
    out = PatternClock(pd.name, float(lock), float(gain), clock is not None, _S_OFFSETS.copy() if mean.size else np.zeros(0),
                       mean, curve, operating, interpolated, (float(rj_in), float(dd_in)), (float(rj), float(dd)))
    return p, ss, out, margin, said


def _not_on_the_patterns(tx, smp) -> list:
    """With a clock recovery on the link, the clock jitter levels the patterns do not take: a transmitter's other
    than its tones, a sampler's other than its tones and the drifts its loop follows, by type, each once."""
    names = [type(lv).__name__ for lv in tx.jitter_extra if not isinstance(lv, PeriodicJitter)]
    names += [type(lv).__name__ for lv in getattr(smp, "jitter_extra", ()) if not isinstance(lv, (PeriodicJitter, FrequencyOffset, SpreadSpectrum))]
    return list(dict.fromkeys(names))


def _polarity(plan: _Plan, ss, p: _Pass, n_levels: int) -> tuple:
    """The receiver's reading of the link's polarity, and its correction: the mean of each level's decisions at the
    decision device's input (the DFE's input, or the sampler's output through the Rx FFEs where no DFE decides, whose implied slicer's
    levels rise), read on the noiseless pass at the sampler's own phase, before a clock recovery reads the pass. The pattern path takes
    a slicer's levels rising (a time-domain pass refuses others), so where the top level's mean lies below the lowest's the link inverts
    against them, and the receiver's DSP reads the signal negated from its first digital stage on (``plan.negate``): every decision
    sample, the edges a bang-bang detector reads and the reflections' beat at the decisions. The small-signal cursors already read are
    negated with it. Returns ``(plan, ss, p, warnings)``."""
    k0, x = _decide(p.quiet.link, plan, p.got["wave"], p.symbols, delay_ui=p.win.delay_ui, through_dfe=False)
    ks = _decisions(p, k0, x.size, 2)
    level = p.symbols[ks - p.win.delay_ui]
    means = np.array([np.mean(x[ks - k0][level == k]) for k in range(n_levels)])
    if not means[-1] < means[0]:
        return plan, ss, p, []
    plan = dataclasses.replace(plan, negate=True)
    ss = {**ss, "h": -np.asarray(ss["h"])}
    p = dataclasses.replace(p, win=dataclasses.replace(p.win, cursors_v=-p.win.cursors_v, tail_v=-p.win.tail_v))
    block = plan.dfe if plan.dfe is not None else f"the decision after {plan.sampler}"
    how = (f"the mean of its input on the top symbol, {means[-1]:.4g} V, below that on the lowest, {means[0]:.4g} V, over the patterns' "
           "noiseless pass")
    after = next((n for n in plan.after[1:] if not isinstance(p.quiet.link.blocks[n], AdcQuantizer)), None)
    return plan, ss, p, [_polarity_note(block, how, negated_from=f"the input of {after}" if after else f"the output of {plan.sampler}")]


# ------------------------------------------------------------------ the walk

def pattern_walk(conf, *, der_target: float = 1e-4, bin_v: float = 1e-5, exact=None, method: str = "auto", limit: int = PATTERN_LIMIT,
                 sequence_symbols: int = SEQUENCE_SYMBOLS, tail_fraction: float = TAIL_FRACTION,
                 window_tolerance: float = WINDOW_TOLERANCE, jitter_step_ui: float = 0.01, mpi: str = "exact", seed: int = 0,
                 bin_centre: bool = False, clock=None, span_ui=None) -> PatternResult:
    """A configured link whose curves are not all linear, by its symbol patterns: see the module notes.

    Parameters
    ----------
    conf : ConfiguredLink
    der_target : float, default 1e-4
        The detector error ratio the margins are read at.
    bin_v : float, default 1e-5
        The PDFs' largest bin; it is 1/1000 of the smallest half eye when that is smaller, as on the pulse path, and at least
        :data:`~linkelf.engines.statistical.candidate.PDF_BIN_FLOOR` of half the spread of the decision samples, with a warning
        (:func:`~linkelf.engines.statistical.candidate.pdf_bin`).
    exact : int or (int, int), optional
        The exact part of the window, in symbols or as (precursors, postcursors). Default: as ``tail_fraction`` sets it.
    method : {"auto", "enumerate", "split", "sequence"}, default "auto"
        How the patterns are read; ``"auto"`` chooses by the window, ``limit`` and ``tail_fraction``.
    limit : int, default PATTERN_LIMIT
        The longest de Bruijn pass, in symbols.
    sequence_symbols : int, default SEQUENCE_SYMBOLS
        The random pass's length: it is read again on independent symbols, pass after pass, while its standard error is above
        :data:`SEQUENCE_PRECISION` of the symbol error ratio, at most :data:`SEQUENCE_MAX_PASSES` passes, and once below
        :data:`SEQUENCE_FLOOR`.
    tail_fraction : float, default TAIL_FRACTION
        How much the far cursors of a split window may add up to, as a fraction of the main one.
    window_tolerance : float, default WINDOW_TOLERANCE
        A cursor below this fraction of the main one is outside the window.
    jitter_step_ui : float, default 0.01
        The step of each pattern's slope, in UI, and of each symbol's offset in the slope passes of a transmitter's jitter.
    mpi : {"exact", "gaussian"}, default "exact"
        The interference of the reflection pairs: its distribution per level, or a Gaussian of its variance.
    seed : int, default 0
        Of the random pass, and of the de Bruijn pass's order.
    bin_centre : bool, default False
        Verification switch (``noise-ani-bin-centre``), given here since a link's run takes no sheet's switches:
        True reads each side's margin at the centre of the first bin past ``der_target``
        (:func:`~linkelf.core.analysis.patterns.level_side_margins`); by default it is read between the bins, as A_ni is.
    clock : optional
        A bang-bang clock recovery's lock point and gain, measured on the link (the time-domain measurement's
        :class:`~linkelf.engines.timedomain.s_curve.SCurve`), computed (:class:`~linkelf.core.analysis.bb_detector.BbSCurve`), or
        ``(lock_ui, gain)``, a pair or a mapping with those keys, as :func:`~linkelf.engines.statistical.walk.walk` takes them: used
        in place of the curve from the patterns. Default: read from the patterns.
    span_ui : float or "link", optional
        The cursors after the main one that the small-signal response is fitted over, in UI (the module notes, "The
        window and what it leaves out"). Default None, or ``"link"``: 128 about the decision's own UI, widened while the response
        has not ended there, up to :data:`FIT_LIMIT_UI`. A number: that many, as given. The result's ``window`` says what was
        fitted (``fit``) and what the window leaves out (``left_sum``, ``left_rms``), and the warnings name a fit that ends where
        the response has not. It counts from the main cursor: the pulse walk's option of the same name
        (:func:`~linkelf.engines.statistical.walk.walk`) counts from the transmitter's start, and its ``"firs"`` is refused here.

    Returns
    -------
    PatternResult
        With a clock recovery on the link, its ``clock`` holds the loop (:class:`PatternClock`) and every decision is read at its lock;
        with a transmitter's random or dual-Dirac jitter, its ``tx_jitter`` says how its symbols were moved.

    Raises
    ------
    TypeError
        A link that is not configured.
    ValueError
        A link with no sampler, one whose curves are all linear, an exact window above ``limit``, an unknown ``method`` or ``mpi``; a
        ``span_ui`` that is not above 0, or a text other than ``"link"`` (``"firs"`` is the pulse walk's); a
        clock recovery wired otherwise than the time-domain engine takes it (its route to another block than the through path's
        sampler, a sampler without ``timing_input``, a route latency other than the loop's, no slicer to observe or another block
        observed, levels other than the transmitter's, a bang-bang detector with no edge samples, a declared decision delay other
        than the Rx FFEs' cursors, any detector), a Mueller-Muller S-curve with no falling zero within half a UI of
        the sampler's phase, a bang-bang one with none, or a given ``clock`` on a link with no clock recovery.
    NotImplementedError
        Crosstalk, a clock recovery with no timing route to the sampler, a second clock recovery, a detector other than the
        Mueller-Muller and the bang-bang ones, a given ``clock`` with a Mueller-Muller detector, a sequence detector, any other loop
        during the run (an adapter, another route, a block that waits for a loop's settings), a curve after the sampler, a first
        block that is not a :class:`~linkelf.blocks.transmitter.PamTransmitter`, or voltage noise before a curve.
    RuntimeError
        A noiseless pass too short for its window: its first decision comes too late, or the window's last period would reach
        before the pass's start (the pass is sized from the window, so this is a check of the walk itself), or a ring modulator's
        memory, with the receiver's and the optical filters', would (a loaded Q in the tens of thousands at these rates).

    Warns
    -----
    BlockNoiseNotTakenWarning
        A block on the link's paths holds sources in its ``noise`` that it declares on none of its stages (a
        :class:`~linkelf.blocks.analog.TxDriver`'s or a :class:`~linkelf.blocks.analog.Ctle`'s ``noise``): the walk weighs that
        noise nowhere, so it is not in the result (:class:`~linkelf.blocks.noise.BlockNoiseNotTakenWarning`). Once
        per block, naming it (the walk's own noiseless passes raise none); the same text is in the result's ``warnings``.

    Notes
    -----
    **The transmitter's noise** (the module notes, step 3). SNR_TX's (or ``noise_rms_v``'s) noise per symbol reaches each
    decision from the transmitter's output after its DSP, as the time domain adds it there and the walk takes it: through the link's
    small-signal response with the transmit DSP taken out (no Tx FFE, 2D LUT, memoryless DPD or DAC, the levels equally spaced), at
    the operating point of the symbols' own, its variance (sigma / A)^2 times the sum of that response's squared cursors; at a bang-bang
    detector's decisions and edges too. Where the DSP stands there (a Tx FFE other than one tap of 1, a 2D LUT, a memoryless DPD, a
    level table not equally spaced) that response is measured by two more small-signal passes (at each lock a clock recovery reads);
    without, it is the symbols' own.

    **The laser's noise** (the module notes, step 3). Its RIN, a number, a table or a function, and its phase noise are taken to first
    order on each pattern's own noiseless field, as the time domain applies them: on the field at the modulator's curve, through the
    modulator's own optical output filter and the optical blocks after it as they act on the field; on a field
    of two polarization components, each component's own noise response summed before the variance (the Jones blocks' own code); and
    through a ring modulator's resonator, the ring's propagator along that pattern's own drive. First order: in RIN's
    n / 2 and in the phase's change over the memory the filters and the ring mix, so at a wide linewidth a time-domain run shows the
    second order above it (2.2 % at 20 MHz and 5.5 % at 50 MHz through a chirped EML's 40 GHz pole).

    **The transmitter's jitter** (the module notes). Its random and dual-Dirac jitter move its symbols, each
    by its own offset, under its own ``jitter_mode`` (each symbol's whole pulse, or each transition): each decision with the dual-Dirac
    offsets of its exact block (its own symbol and its neighbours, three to five) in every combination, every other symbol's by its own
    two points and the random jitter of every symbol by its own distribution, each through the hold's moves of its own response to
    second order, read by the saddle point; a bang-bang detector's edges with the two symbols either side at their offsets and the rest
    at first order; all from noiseless passes with the offsets set. The sampling instant's jitter, the sampler's and what a clock
    recovery leaves, moves every sample alike.

    **The random pass** (the module notes, step 2): read again on independent symbols while its standard error is above
    :data:`SEQUENCE_PRECISION` of the symbol error ratio and the ratio at least :data:`SEQUENCE_FLOOR`, at most
    :data:`SEQUENCE_MAX_PASSES` passes.

    **An ADC's quantization error** (the module notes). An ADC that quantizes is a through in the noiseless pass and its
    error a bounded term beside each decision's Gaussian: uniform errors of half-widths |c_i| LSB / 2, one per tap of the Rx FFEs after
    it, none for a DFE's, in the error ratios and convolved onto each level's PDF; its linear view's Gaussian of LSB^2 / 12 is left out.
    """
    if not hasattr(conf, "link"):
        raise TypeError("a link is walked configured: configure(link) first")
    if method not in ("auto", "enumerate", "split", "sequence"):
        raise ValueError(f"method is 'auto', 'enumerate', 'split' or 'sequence', not {method!r}")
    if mpi not in ("exact", "gaussian"):
        raise ValueError(f"mpi is 'exact' or 'gaussian', not {mpi!r}")
    precoded = precoding_stages(conf.link)                     # taken as off, its noiseless pass too
    link = precoding_off(conf.link).with_sections(rules=conf.engine.section_rules)    # as the time-domain engine builds them
    plan = _plan(link)
    if clock is not None and plan.cdr is None:
        raise ValueError("a clock's lock point and gain were given, and the link has no clock recovery")
    conf = dataclasses.replace(conf, link=link)
    path = path_stages(link, curves="any")[0]
    _refuse_noise_before_curves(path, plan)
    tx = link.blocks[plan.tx]
    n_levels = int(tx.n_levels)
    lev = pam_levels(n_levels) if tx.equal_levels else tx.level_table
    smp = link.blocks[plan.sampler]
    tb = smp.timebase
    m, f_b, fs = tb.samples_per_ui, 1 / tb.ui_s, 1 / tb.dt_s
    warnings = [precoding_warning(precoded)] if precoded else []
    warnings += _unplaced_block_noise(link)                         # a declared noise nothing placed
    unweighed = _unweighed_block_noise(link)                        # a block's noise declared on no stage: said and raised
    warnings += unweighed
    _warn_noise_not_taken(unweighed)
    if tx.jitter_extra or getattr(tx, "jitter_sources", ()) or getattr(smp, "jitter_extra", ()) or getattr(smp, "jitter_sources", ()):
        if plan.cdr is None:
            warnings.append("jitter beyond RJ and dual-Dirac (duty cycle, bounded, periodic, shaped) is not on the patterns: a time-domain run shows it")
        elif _not_on_the_patterns(tx, smp):                    # a loop's: its tones, spectra and drifts are taken
            warnings.append(f"jitter beyond RJ, dual-Dirac, tones and timing spectra ({', '.join(_not_on_the_patterns(tx, smp))}) is not "
                            "on the patterns: a time-domain run shows it")

    quiet, shift = _quiet(conf, plan)
    n_dfe = 0 if plan.dfe is None else len(link.blocks[plan.dfe].taps)

    def window_of(ss):
        return _window(ss, n_levels=n_levels, n_dfe=n_dfe, exact=exact, limit=limit, tail_fraction=tail_fraction,
                       window_tolerance=window_tolerance, method=method)

    # the small-signal response over a range that follows the link, and its window; and the transmitter's noise's
    # own response
    plan, ss, win = _fitted(quiet, plan, n_levels, window_of, span_ui, window_tolerance, tx_noise=_noisy(tx))

    # the sequence, and one noiseless pass
    p = _noiseless_pass(conf, plan, win, n_levels, sequence_symbols, seed)
    # the receiver reads the polarity at its decision device's input from the patterns' means and corrects it
    plan, ss, p, said = _polarity(plan, ss, p, n_levels)
    warnings.extend(said)
    rj_ui, dd_ui = jitter_levels(path)
    loop = None
    if plan.cdr is not None:                                   # the loop's lock, and the jitter it leaves
        p, ss, loop, lock_margin, said = _the_loop(conf, plan, path, link, tx, p, ss, window_of, n_levels=n_levels, clock=clock, mpi=mpi,
                                                   sequence_symbols=sequence_symbols, seed=seed, jitter_step_ui=jitter_step_ui)
        warnings.extend(said)
        rj_ui, dd_ui = loop.jitter_ui
    win = p.win
    # a fit or a window that leaves out too much
    warnings.extend(_window_said(win, window_tolerance, _span_given(span_ui) is not None,
                                 head=_ends(ss, window_tolerance, seen=_seen(ss, window_tolerance))[0]))
    taps = _ffe_taps(link, plan)
    # the transmitter's random and dual-Dirac jitter move its symbols, each by its own offset: what is left at the
    # sampling instant, which moves every sample alike, is the sampler's and what a clock recovery leaves (its own noise, its hunting,
    # the clocks' tones and spectra)
    moved = _takes_tx_jitter(tx)
    tx_rj, tx_dd = (float(tx.jitter_rj_ui), float(tx.jitter_dd_ui)) if moved else (0.0, 0.0)
    rj_at, dd_at = float(np.sqrt(max(rj_ui ** 2 - tx_rj ** 2, 0.0))), max(dd_ui - tx_dd, 0.0)
    node = 1.0 / float(tx.timebase.samples_per_ui)
    # noise per decision; an ADC's quantization error is a bounded term of its own, not the Gaussian of its linear view
    adc = _adc_errors(link, plan)
    thermal = _thermal_variance(_without_adc_noise(path, link, plan), link, plan, m, f_b)
    # the transmitter's noise from its output after its DSP, where the time domain adds it and the walk takes it
    tx_noise = (float(tx.tx_noise_rms_v) / float(tx.amplitude_v)) ** 2 * float(np.sum(ss["h_tx"] ** 2)) if _noisy(tx) else 0.0
    pairs = _mpi_pairs(link, plan)

    def one_pass(p):
        """The decisions of one noiseless pass: their values at each jitter instant, their Gaussian noise by term, the transmitter's
        jitter terms, the reflections' interference."""
        quiet, symbols, got = p.quiet, p.symbols, p.got
        k0, z0 = _decide(quiet.link, plan, got["wave"], symbols, delay_ui=win.delay_ui)
        margin = int(np.ceil(max(rj_ui * 8 + dd_ui, jitter_step_ui))) + 2         # the UIs a moved instant may not have
        if loop is not None:                                   # and the lock moves every instant
            margin = max(margin + int(np.ceil(abs(loop.lock_ui))), lock_margin)
        ks = _decisions(p, k0, z0.size, margin)
        if loop is not None:
            k0, z0 = _decide(quiet.link, plan, got["wave"], symbols, tau_ui=loop.lock_ui, delay_ui=win.delay_ui)
        mains = ks - win.delay_ui
        level = symbols[mains]
        rj_var, dd_offsets = _jitter(quiet.link, plan, got["wave"], symbols, ks, taps, rj_at, dd_at, jitter_step_ui,
                                     lock_ui=None if loop is None else loop.lock_ui)
        values = z0[ks - k0][:, None] + dd_offsets
        tx_spread = np.zeros(ks.size)
        jitter = None                                           # the transmitter's jitter beyond the Gaussian
        term_var = {"rj": np.zeros(ks.size), "tx_dd": np.zeros(ks.size)}
        if moved:
            if p.moves is None:
                p = dataclasses.replace(p, moves=_tx_moves(conf, plan, p, tx, n_levels, jitter_step_ui,
                                                           at=(ks, 0.0 if loop is None else loop.lock_ui)))
            at = _tx_decisions(p.moves, p, plan, ks, 0.0 if loop is None else loop.lock_ui, tx_rj, tx_dd, node)
            values = (values[:, :, None] + at.points[:, None, :]).reshape(ks.size, -1)
            jitter, tx_random, tx_spread, term_var = _tx_terms(at, tx_rj, tx_dd, node)
            rj_var = rj_var + tx_random
        if win.method == "split":
            keep = np.zeros(win.size, dtype=bool)
            keep[win.pre - win.exact_pre: win.pre + win.exact_post + 1] = True
            if mains.size * win.size <= _TAIL_DIRECT:
                far = PT.window_symbols(symbols, mains, win.pre, win.post)
                values = values - (lev[far[:, ~keep]] @ win.cursors_v[~keep])[:, None]
            else:               # a long window: the same sum as a convolution, cursor k on the symbol k before
                values = values - np.convolve(lev[symbols], np.where(keep, 0.0, win.cursors_v))[mains + win.pre][:, None]
        var = {}
        var["thermal"] = np.full(ks.size, thermal)
        var["tx"] = np.full(ks.size, tx_noise)
        var["shot"] = np.zeros(ks.size)
        var["rin"] = np.zeros(ks.size)
        var["phase"] = np.zeros(ks.size)
        at_sample = float(quiet.link.blocks[plan.sampler].phase_samples)
        phase = int(round(at_sample if loop is None else at_sample + loop.lock_ui * m))
        if plan.pd is not None:
            var.update(_optical_variances(quiet.link, plan, path, link, got, ks * m + phase, taps, m, fs))
        var["rj"] = rj_var
        if moved:
            var["tx_dd"] = tx_spread
        before = np.array([np.mean(values[level == k]) for k in range(n_levels)])   # the levels before the interference
        # the reflections' interference, per decision
        var["mpi"] = np.zeros(ks.size)
        mpi_spread = np.zeros(ks.size)
        if pairs:
            offsets, var["mpi"] = _mpi(link, plan, path, got, pairs, ks, mains, level, phase, m, fs, n_levels, exact=mpi == "exact")
            if plan.negate:                                             # as the DSP reads them
                offsets = -offsets
            mpi_spread = np.var(offsets, axis=1)
            values = (values[:, :, None] + offsets[:, None, :]).reshape(values.shape[0], -1)
        return {"p": p, "values": values, "level": level, "var": var, "mpi_spread": mpi_spread, "jitter": jitter, "term_var": term_var,
                "symbols": PT.window_symbols(symbols, mains, win.exact_pre, win.exact_post), "before": before}

    parts = [one_pass(p)]
    p = parts[0]["p"]
    if p.moves is not None:                                             # read: its moved passes' waveforms are not kept
        p = dataclasses.replace(p, moves=p.moves._replace(code=None, slopes=None, curves=None), got=None)
    parts[0]["p"] = None

    # the independent term: the linear tail
    bin0 = max(float(np.min(np.abs(np.diff(parts[0]["before"])))) / 4000, 1e-15)
    if win.method != "split" or not win.tail_v.size:
        tail = (np.zeros(1), np.ones(1))
    elif win.grown:               # the cursors that joined the window are below its tolerance each: a grid that resolves them
        tail = _grown_tail_masses(win.tail_v, n_levels, bin0 / _GROWN_TAIL_BINS, None if tx.equal_levels else lev)
    else:
        tail = PT.linear_tail_masses(win.tail_v, n_levels, bin0, levels=None if tx.equal_levels else lev)
    additive = tail if win.method == "split" else None
    uniform = adc if adc.size else None
    given = None if plan.dfe is None else link.blocks[plan.dfe].thresholds_v

    def pooled(key):
        return np.concatenate([q[key] for q in parts]) if len(parts) > 1 else parts[0][key]

    def jitter_of():
        js = [q["jitter"] for q in parts]
        if js[0] is None:
            return None
        if len(js) == 1:
            return js[0]
        return js[0]._replace(slope=np.concatenate([j.slope for j in js]), curvature=np.concatenate([j.curvature for j in js]))

    def levels_and_thresholds():
        """The levels as the decision device sees them (the transmitter's jitter's mean in them) and the slicer's thresholds."""
        values, level, jitter = pooled("values"), pooled("level"), jitter_of()
        shift = np.zeros(level.size) if jitter is None else PT._jitter_moments(np.arange(level.size), jitter)[0]
        means = np.array([np.mean(values[level == k]) + np.mean(shift[level == k]) for k in range(n_levels)])
        # thresholds as the decision device sees them: the receiver corrected a link that inverts, so the means rise
        # with the symbol as the slicer's levels do, and every value is on its axis
        if given is not None:                                           # the slicer's own
            thresholds = np.sort(np.asarray(given, dtype=float))
        elif plan.dfe is not None:
            lv = np.sort(np.asarray(link.blocks[plan.dfe].levels_v, dtype=float))
            thresholds = (lv[:-1] + lv[1:]) / 2
        else:
            thresholds = (means[:-1] + means[1:]) / 2
        return means, thresholds

    def errors_of(q, thresholds):
        sigma = np.sqrt(sum(q["var"].values()))
        return PT.pattern_error_probability(q["values"], sigma, q["level"], thresholds, additive=additive, uniform=uniform, jitter=q["jitter"])

    means, thresholds = levels_and_thresholds()
    errs = [errors_of(parts[0], thresholds)]
    # the random pass to a set precision: more passes of independent symbols while the error ratio's standard error is
    # above SEQUENCE_PRECISION of it, at most SEQUENCE_MAX_PASSES passes
    if win.method == "sequence":
        while True:
            per = np.concatenate([e.up + e.down for e in errs])
            ser, ser_error = float(np.mean(per)), float(np.std(per) / np.sqrt(per.size))
            if ser < SEQUENCE_FLOOR or ser_error <= SEQUENCE_PRECISION * ser:
                break
            if len(parts) >= SEQUENCE_MAX_PASSES:
                warnings.append(f"the random pass reached its {SEQUENCE_MAX_PASSES} passes of {int(sequence_symbols)} symbols with the "
                                f"error ratio's standard error {ser_error / ser:.0%} of it, above {SEQUENCE_PRECISION:.0%}: "
                                "rare patterns set the figure, which holds that spread")
                break
            need = int(np.ceil(len(parts) * (ser_error / (SEQUENCE_PRECISION * ser)) ** 2))
            for b in range(len(parts), min(max(need, len(parts) + 1), SEQUENCE_MAX_PASSES)):
                q = one_pass(_noiseless_pass(conf, plan, win, n_levels, sequence_symbols, [int(seed), b]))
                q["p"] = None                                           # its pass and moved passes: read, not kept
                parts.append(q)
                errs.append(errors_of(q, thresholds))
        if len(parts) > 1:
            again, thresholds_all = levels_and_thresholds()
            means = again
            if not np.array_equal(thresholds_all, thresholds):          # the thresholds the pooled levels set
                thresholds = thresholds_all
                errs = [errors_of(q, thresholds) for q in parts]
    up, down = np.concatenate([e.up for e in errs]), np.concatenate([e.down for e in errs])
    values, level, jitter = pooled("values"), pooled("level"), jitter_of()
    var = {key: np.concatenate([q["var"][key] for q in parts]) for key in parts[0]["var"]}
    term_var = {key: np.concatenate([q["term_var"][key] for q in parts]) for key in parts[0]["term_var"]}
    mpi_spread = pooled("mpi_spread")
    sigma = np.sqrt(sum(var.values()))
    per = up + down
    if len(errs) == 1:
        ser, level_ser = errs[0].ser, errs[0].level_ser
    else:                                                               # as the error ratios of one pass are summed, over all
        w = np.full(per.size, 1.0 / per.size)
        tiny = np.finfo(float).tiny
        ser = float(np.sum(w * per))
        level_ser = np.array([np.sum(w[level == k] * per[level == k]) / max(np.sum(w[level == k]), tiny) for k in range(n_levels)])
    ser_error = float(np.std(per) / np.sqrt(per.size)) if win.method == "sequence" else 0.0
    half = np.r_[thresholds - means[:-1], means[1:] - thresholds]
    nearest, spread = float(np.min(np.abs(half))), float(np.max(values) - np.min(values)) / 2
    guard = CD.pdf_bin(nearest, spread, bin_v)                         # the pulse path's bin, with its floor
    if guard.floored:
        warnings.append(CD._pdf_bin_warning("the pattern path", guard, nearest, spread))
    delta_y = guard.bin_v
    pdfs = PT.pattern_level_pdfs(values, sigma, level, n_levels, delta_y, additive=additive, uniform=uniform, jitter=jitter)
    margins = PT.level_side_margins(pdfs, means, thresholds, der_target, bin_centre=bin_centre)
    closed = PT._closed_side_note("the pattern path", margins)          # a side closed counts as -inf dB, said
    if closed:
        warnings.append(closed)
    total = BinnedPdf(pdfs[0].min_bin, np.sum([q.y for q in pdfs], axis=0), delta_y)
    bits = max(int(n_levels).bit_length() - 1, 1)
    budget = {k: np.array([np.sqrt(np.mean(v[level == j] + (term_var[k][level == j] if k in term_var else 0.0)))
                           for j in range(n_levels)]) for k, v in var.items()}
    budget["mpi"] = np.array([np.sqrt(np.mean(var["mpi"][level == j] + mpi_spread[level == j])) for j in range(n_levels)])
    tv, tw = tail
    budget["tail"] = np.full(n_levels, float(np.sqrt(tw @ tv ** 2)))
    budget["adc"] = np.full(n_levels, float(np.sqrt(np.sum(adc ** 2) / 3)))        # its RMS, LSB sqrt(sum c^2 / 12)
    samples = {"values": values, "sigma": sigma, "level": level, "symbols": pooled("symbols"), "uniform": adc, "jitter": jitter}
    tx_jitter = None
    if moved:
        mv = p.moves
        shift = np.zeros(level.size) if jitter is None else PT._jitter_moments(np.arange(level.size), jitter)[0]
        tx_jitter = {"mode": mv.mode, "rj_ui": mv.rj_ui, "dd_ui": mv.dd_ui, "positions": (mv.lo, mv.lo + mv.period - 1),
                     "edge_positions": (mv.lo_edge, mv.lo_edge + mv.period - 1), "exact": mv.block, "edge_exact": (-mv.shift, 1 - mv.shift),
                     "step_ui": mv.step_ui, "passes": dict(mv.passes), "symbols": int(p.symbols.size - mv.first),
                     "at_the_sampling_instant_ui": (rj_at, dd_at), "model": dict(_TX_MODEL), "node_ui": node,
                     "mean_v": np.array([np.mean(shift[level == j]) for j in range(n_levels)])}
    return PatternResult(margins.worst_db, ser, ser / bits, ser_error, means, thresholds, level_ser, margins, pdfs, total,
                         dataclasses.replace(win, n_samples=int(level.size)), budget, samples, tuple(warnings), clock=loop,
                         tx_jitter=tx_jitter)


def _mpi(link, plan, path, got, pairs, ks, mains, level, phase, m, fs, n_levels, *, exact, ffe=True, own_phase=None):
    """The beat of the signal with each long reflection pair's copy, at each decision. With ``ffe`` False
    the beat at the sampler, before the Rx FFE, at sampler UIs ``ks`` and the sample ``phase``, each decision's own field read at
    ``own_phase``: a bang-bang detector's edge samples.

    The photocurrent holds 2 a R Re(exp(j Phi) E*(t) E_far(t)), E the field the photodiode receives, E_far the copy's field (symbols
    long before, independent of the window) and Phi the round trip's phase plus the laser's phase change over it, slow against the
    receiver's memory. Through the receiver r (the photodiode's pole on, through the Rx FFE), with E_far = mu + delta: the mean-field
    beat 2 a R Re(exp(j Phi) b_k), b_k = mu sum_u r[u] E*(t_k - u) from each pattern's own field, and the spread 2 a R Re(exp(j Phi)
    sum_j delta_j w_j(k)) over the far UIs j, w_j(k) the share of sum_u r[u] E*(t_k - u) under far UI j, a Gaussian of its second
    moment. One pair, ``exact``: the mean-field beat at the angle's equally likely phasors
    (:func:`~linkelf.core.noise.optical.mpi.mpi_beat_phasors`), what the arcs' own spread adds to its second moment a Gaussian;
    several pairs, or ``exact`` False: a Gaussian of the whole beat's variance about its mean.

    Returns the offsets (n, K), K equally likely, and the variance (n,).
    """
    src = link.blocks[plan.light]
    pd = link.blocks[plan.pd]
    resp = float(pd.responsivity_a_per_w)
    taps = _ffe_taps(link, plan) if ffe else None
    r = _with_ffe(_response_after(path, plan, from_pd_filter=True, fs=fs, n=1 << 15), taps, m)
    energy = np.cumsum(r ** 2)
    r = r[: int(np.searchsorted(energy, energy[-1] * (1 - 1e-9))) + 1]
    s0, e = got["field_rx"]
    e = np.asarray(e, dtype=complex)
    if e.ndim == 2:                                                   # two components: taken as one field of their total power
        e = np.sqrt(np.sum(np.abs(e) ** 2, axis=0)) * np.exp(1j * np.angle(e[0]))
    at = ks * m + phase - int(s0)
    u = np.arange(r.size)
    win = np.conj(e[at[:, None] - u[None, :]]) * r[None, :]          # (n, U): each sample's share of sum_u r[u] E*(t_k - u)
    lag = int(np.argmax(np.abs(_response_after(path, plan, from_pd_filter=True, fs=fs, n=1 << 15))))
    own = e[mains * m + (phase if own_phase is None else own_phase) - lag - int(s0)]      # each decision's own field at the photodiode
    lev = np.array([np.mean(own[level == k]) for k in range(n_levels)])
    mu = complex(np.mean(lev))
    spread2 = float(np.mean(np.abs(lev - mu) ** 2))                   # E|delta|^2 and E[delta^2] of the far symbols' field
    pseudo2 = complex(np.mean((lev - mu) ** 2))
    beat = mu * win.sum(axis=1)                                       # b_k
    lw = _linewidth(src)
    carrier = SPEED_OF_LIGHT_M_S / (src.wavelength_nm * 1e-9)
    offsets = np.zeros((ks.size, 1))
    var = np.zeros(ks.size)
    held = int(link.blocks[plan.tx].delay_samples)          # the UIs start the transmitter's hold delay after the pass's
    for a, tau, theta in pairs:
        th = None if theta is None else (float(np.mod(-2 * np.pi * carrier * tau, 2 * np.pi)) if theta == "carrier" else float(theta))
        d = int(round(tau * fs))
        block = (at[:, None] - u[None, :] - d - held) // m                # the far UI of each sample
        block = block[:, :1] - block                                      # 0, 1, ...: the far UIs back from the newest
        w_abs2, w_sq = np.zeros(ks.size), np.zeros(ks.size, dtype=complex)
        for j in range(int(block.max()) + 1):
            w_j = np.sum(np.where(block == j, win, 0.0), axis=1)
            w_abs2 += np.abs(w_j) ** 2
            w_sq += w_j ** 2
        c, second = mpi_beat_phasors(phase_rad=th, phase_variance_rad2=2 * np.pi * lw * tau, n_points=12)
        g = 2 * a * resp
        # E[Re(exp(j Phi) z)^2] = (|z|^2 + Re(E[exp(2 j Phi)] z^2)) / 2, for the spread over the far symbols and for the mean-field beat
        var = var + g ** 2 * 0.5 * (spread2 * w_abs2 + np.real(second * pseudo2 * w_sq))
        whole2 = g ** 2 * 0.5 * (np.abs(beat) ** 2 + np.real(second * beat ** 2))
        each = g * np.real(beat[:, None] * c[None, :])
        if exact and len(pairs) == 1:
            offsets = each
            var = var + np.maximum(whole2 - np.mean(each ** 2, axis=1), 0.0)
        else:
            mean = g * np.real(beat * np.mean(c))
            offsets = offsets + mean[:, None]
            var = var + np.maximum(whole2 - mean ** 2, 0.0)
    return offsets, var


# ------------------------------------------------------------------ the linearized screen

@dataclass
class _SmallSignal(ConvolutionFIR):
    """The small-signal response of a link's nonlinear part as a FIR, in the unit of the block it replaces."""

    unit: str = "V"

    @property
    def output_domain(self) -> str:
        return self.unit


def _ring_at_its_mean_drive(quiet_link, plan, got, carrier_hz):
    """A ring modulator's resonator as the linearized screen takes it: a fixed filter at its mean drive, the ring's own
    step held at the detuning of the junction's voltage averaged over the screen's noiseless pass (the recorded drive through the
    junction's own filter, as :func:`_ring_pass` reads it): a[s + 1] = e a[s] + kappa g x[s], read at the step's middle,
    y[s] = x[s] - kappa (eh a[s] + kappa gh x[s]), so H(f) = 1 - kappa^2 (eh g z / (1 - e z) + gh),
    z = exp(-j 2 pi f dt), e = exp(lambda dt), g = (e - 1) / lambda, eh = exp(lambda dt / 2), gh = (eh - 1) / lambda,
    lambda = j w0(v) - 1/tau.
    The ring is linear in the field for a given drive, so this is its first-order response at the mean field, the carrier's form the
    screen takes every filter in; the pattern path takes each pattern's own drive (:func:`_through_the_ring`). Returns ``(H, te_only)``,
    H a function of the frequency, or None when the modulator is not a ring or the pass did not record its drive."""
    ring = quiet_link.blocks.get(plan.modulator) if plan.modulator is not None else None
    if not isinstance(ring, MicroRing) or "drive" not in got:
        return None
    v, _ = _electrical_run(ring.junction, np.asarray(got["drive"][1], dtype=float), None)
    rates = ring.rates(carrier_hz)
    dt = ring.timebase.dt_s
    lam = 1j * 2.0 * np.pi * float(ring.detuning_at(float(np.mean(v)))) - rates.total_per_s
    e, g, k2 = np.exp(lam * dt), np.expm1(lam * dt) / lam, 2.0 * float(rates.coupling_per_s)
    eh, gh = np.exp(0.5 * lam * dt), np.expm1(0.5 * lam * dt) / lam

    def h(f):
        z = np.exp(-2j * np.pi * np.asarray(f, dtype=float) * dt)
        return 1.0 - k2 * (eh * g * z / (1.0 - e * z) + gh)

    return h, bool(ring.te_only)


def _jones_between(quiet_link, plan) -> bool:
    """Whether a block between the modulator and the photodiode acts on the two polarization components apart (a Jones matrix, a PM
    fiber, an echo whose copy a Jones matrix maps): the blocks :func:`_field_impulse` runs on one component cannot take."""
    through = list(quiet_link.through)
    names = through[through.index(plan.modulator) + 1: through.index(plan.pd)]
    return any(getattr(quiet_link.blocks[n], "polarization_dependent", False) for n in names)


def _screen_responses(quiet_link, plan, path, link, got, *, fs, n, echoes=None):
    """The linearized screen's intensity and phase responses with a ring or a Jones block, on the grid k fs / n,
    k = 0 .. n / 2: what the optical blocks do to a small intensity change (RIN's n / 2) and a small phase change (j phi) of the
    carrier at its mean field, relative to the mean received power, from where the laser's noise rides on the field to the photodiode.

    The carrier's form (:func:`_intensity_response`, :func:`_phase_response`) generalized: the laser's noise v rides on a carrier of
    coherency C = <E E^H> (its mean polarization, from the screen's pass: the curve's field, a ring's input carrier), M(f) the field's
    2x2 response from there to the photodiode, and the photodiode adds the components' powers, so the received power moves by
    2 Re(tr(M(0)^H (m * v) C)) to first order: with G(f) = tr(M(0)^H M(f) C), real at f = 0 (the mean received power, relative), the
    intensity response is [G(f) + G*(-f)] / (2 G(0)) and the phase response j [G(f) - G*(-f)] / G(0). Each component's noise response
    is summed before the beat, as the pattern path sums it. One component: G(f) = H*(0) H(f).

    - **A ring** (:func:`_ring_at_its_mean_drive`): its resonator at its mean drive heads M, the noise riding on its input carrier; a
      TE-only ring blocks the second component.
    - **A Jones block between the modulator and the photodiode** on a field of two components (:func:`_jones_between`): M is the blocks'
      own code run on an impulse per component (:func:`_field_impulse`, a modulator's own optical output filter first), its DFT on the
      grid; the polarization of the noise's carrier is C.

    None when the link has neither: the screen then takes :func:`_intensity_response` and :func:`_phase_response` as they are (a flat
    Jones matrix after them would leave both as they are). First order in the laser's noise, at the mean field."""
    src = quiet_link.blocks[plan.light]
    carrier_hz = SPEED_OF_LIGHT_M_S / (src.wavelength_nm * 1e-9)
    ring = _ring_at_its_mean_drive(quiet_link, plan, got, carrier_hz)
    two = (plan.modulator is not None and "field_rx" in got and np.ndim(got["field_rx"][1]) == 2 and _jones_between(quiet_link, plan))
    if ring is None and not two:
        return None
    f = np.arange(n // 2 + 1) * fs / n
    if not two:                                                       # one component, the ring at its mean drive
        r, _ = ring
        h, h0, hm = _field_response(path, link, plan, f, echoes)
        h, h0, hm = h * r(f), h0 * r(0.0), hm * r(-f)
        g, g0, gm = np.conj(h0) * h, abs(h0) ** 2, np.conj(h0) * hm
    else:
        imp = _field_impulse(quiet_link, plan, carrier_hz, min(1 << 13, n), components=2)     # [d, c, t]
        mf = np.fft.fft(imp, n, axis=-1)
        k = np.arange(f.size)
        m_pos, m_neg = mf[..., k], mf[..., (n - k) % n]
        field = got["carrier"][1] if ring is not None else got["field_tx"][1]
        e = np.asarray(field, dtype=complex)
        e = e[None, :] if e.ndim == 1 else e
        e = np.concatenate([e, np.zeros((2 - e.shape[0], e.shape[1]), dtype=complex)]) if e.shape[0] < 2 else e
        c = e @ np.conj(e).T / e.shape[1]                                # <E E^H>
        if ring is not None:
            r, te = ring
            keep = np.array([1.0, 0.0 if te else 1.0])
            m_pos = m_pos * (keep[None, :, None] * r(f)[None, None, :])
            m_neg = m_neg * (keep[None, :, None] * r(-f)[None, None, :])
        m0 = m_pos[..., 0]
        g = np.einsum("da,dbk,ba->k", np.conj(m0), m_pos, c)
        gm = np.einsum("da,dbk,ba->k", np.conj(m0), m_neg, c)
        g0 = float(np.real(g[0]))
    return (g + np.conj(gm)) / (2 * g0), 1j * (g - np.conj(gm)) / g0


def _screen_laser_noise(quiet_link, plan, path, link, got, taps, m, fs, *, rin, linewidth, n=1 << 15) -> dict:
    """The laser's noise the linearized screen adds at the decision, as one Gaussian at the mean power p of its noiseless pass, R the
    photodiode's responsivity and r the response from it to the decision (its pole and what follows, through the Rx FFE's ``taps``):

    - ``"rin"``: the RIN through the optical filters' and the echoes' intensity response, (R p)^2 (f_s / 2)
      sum r_n^2 of the RIN's response r_n (:func:`_rin_response`, its density read bin by bin);
    - ``"phase"``: the phase noise through their phase response: q the response to the decision per rad of the
      carrier's phase, its sum from each step of the Wiener phase on, Q(s) = sum_{t <= s} q(t), and (R p)^2 (2 pi linewidth / f_s)
      sum Q^2, the steps white of variance 2 pi linewidth / f_s per sample as the laser draws them: the field method's sum
      (:func:`_laser_noise_on_the_field`), exact on the sample grid, where a density read bin by bin would lose its bin at DC (the
      phase response's zero there is finite against the phase's 1 / f^2). The response is centred before the sum, so one that reads
      early (a fiber's delay taken out of the responses) is summed from its start.

    A ring's resonator at its mean drive and a Jones block on two components (:func:`_screen_responses`) are in both responses. The
    laser's RIN and phase noise are drawn independently (:func:`~linkelf.core.signal.optical.laser.cw_laser_new`), and each moves the
    decision linearly at first order, so the two terms are uncorrelated and add. A term the link does not have is left out."""
    out = {}
    if rin is None and not linewidth:
        return out
    pd = link.blocks[plan.pd]
    p_mean = float(np.mean(got["power"][1]))
    echoes = _echo_copies(quiet_link, plan)
    resp = _screen_responses(quiet_link, plan, path, link, got, fs=fs, n=n, echoes=echoes)
    if rin is not None:                                         # through the filters and the echoes at the mean power
        r = _with_ffe(_rin_response(path, link, plan, rin, fs=fs, n=n, echoes=echoes, intensity=None if resp is None else resp[0]), taps, m)
        out["rin"] = (pd.responsivity_a_per_w * p_mean) ** 2 * fs / 2 * float(np.sum(r ** 2))
    if linewidth:                                                # and the phase noise
        f = np.arange(n // 2 + 1) * fs / n
        pm = _phase_response(path, link, plan, f, echoes) if resp is None else resp[1]
        h = np.fft.rfft(_response_after(path, plan, from_pd_filter=True, fs=fs, n=n))
        q = np.roll(np.fft.irfft(h * pm, n), n // 2)              # per rad of phase, centred: a response that reads early summed whole
        r = _with_ffe(np.cumsum(q), taps, m)                      # per step of the Wiener phase
        out["phase"] = (pd.responsivity_a_per_w * p_mean) ** 2 * (2 * np.pi * float(linewidth) / fs) * float(np.sum(r ** 2))
    return out


def _impulse_of_pulse(pulse, m) -> np.ndarray:
    """The impulse response whose one-UI pulse is ``pulse``: ir[n] = p[n] - p[n - 1] + ir[n - M]."""
    p = np.asarray(pulse, dtype=float)
    d = np.diff(np.r_[0.0, p])
    ir = d.copy()
    for n in range(m, ir.size):
        ir[n] += ir[n - m]
    return ir


def linearized_walk(conf, *, der_target: float = 1e-4, bin_v: float = 1e-5, **options) -> LinearizedResult:
    """The labelled fast screen of a link whose curves are not all linear: its small-signal response through the pulse path.

    The nonlinear part, from the transmitter to the last block whose curve is not linear (the photodiode), is measured by its
    response to a small swing around the operating point (two noiseless time-domain passes, the symbols mirrored in the second,
    so the even orders cancel); that pulse, notches and all, replaces it in a link that the pulse path walks
    (:func:`~linkelf.engines.statistical.walk.walk`), with the blocks after it and their noise as they are. The optical noise is
    the patterns' at the mean power, as one Gaussian at the decision: the shot noise of the mean current, and the laser's RIN and phase
    noise to first order on a carrier at its mean field (its power the mean received power of the screen's noiseless pass), through what
    the optical blocks do to a small intensity and phase change of it:

    - **The RIN** through the optical filters' and the echoes' intensity response, a modulator's own optical output
      filter among those filters as the time domain applies it. Every RIN takes that one form, a number, a table or a
      function alike, its density read on the response's grid, so a flat table or function gives the number's sigma to the bit.
    - **The phase noise** through their phase response, j [H(f) H*(0) - H*(-f) H(0)] / |H(0)|^2: a fiber's dispersion,
      an echo, a filter whose response is not conjugate-symmetric (a ring's resonator off its centre) turn it into intensity noise; a
      filter of real impulse response does not. The Wiener phase's steps, white of variance 2 pi linewidth / f_s per sample as the laser
      draws them, are summed through that response to the decision, as the field method sums them (:func:`pattern_walk`), so the term is
      exact on the sample grid for a carrier. The laser draws its RIN and its phase noise apart, and each moves the decision linearly at
      first order, so the two terms are uncorrelated and add.
    - **A ring modulator's resonator** at its mean drive: the ring's own step held at the detuning of the junction's voltage averaged
      over the pass, a fixed filter there, which the noise riding on the ring's input carrier crosses. The pattern path
      takes each pattern's own drive; at a drive held still the two are one.
    - **A Jones matrix, a PM fiber or an echo's Jones-mapped copy** between the modulator and the photodiode on a field of two
      components: each component's response from the noise's carrier (of its mean polarization over the pass) to the photodiode, the
      blocks' own code run on an impulse per component, summed before the beat, as the photodiode adds the components' powers
      (as the pattern path does). With no such block the one-component responses stand, and an echo's
      copy rotated into the other component by its ``polarization_factor`` is taken as on one component, scaled by it.

    The laser's noise is thus every pattern's at one field, the mean: a pattern whose power or field differs from it gets the mean's
    noise (so the screen gives every level one width), and a modulator's chirp, which only a pattern's own field carries, is not in the
    phase response; the pattern path takes each pattern's. It keeps the first-order term: the signal-signal beating and the curves'
    compression are left out, so the result is approximate (``label``); the pattern path measures by how much.

    The transmitter's noise (SNR_TX, ``noise_rms_v``) joins its per-UI output after its DSP, where the time domain adds it, so it
    reaches the decision through the link without the DSP, as the walk takes it on any link. The stand-in's
    transmitter, of swing 1, carries it over the swing (sigma / A). Where the DSP shapes the small-signal response (a Tx FFE other
    than one tap of 1, a 2D LUT, a memoryless DPD, a level table not equally spaced) and the transmitter has noise, the stand-in's
    transmitter carries the DSP's small-signal taps as its Tx FFE (the Tx FFE's taps, a 2D LUT's linear part, times a memoryless
    DPD's slope there, read from the DSP's own code at the small swing) and the stand-in's pulse is measured with the DSP taken out,
    so the walk takes the noise through the pulse with no Tx FFE and the signal through both, the same pulse to first order;
    otherwise the stand-in's transmitter is one tap of 1 and its pulse is the link's (:attr:`LinearizedResult.pulse_v` is the link's
    in either case).

    The clocks: the stand-in's transmitter holds no jitter, and the transmitter's jitter moves to the stand-in's sampler, where the
    walk takes it as the pulse path takes it on the transmitter (so the screen takes it at the sampling instant, every symbol moved
    alike, where :func:`pattern_walk` moves each symbol by its own offset): its RJ and dual-Dirac jitter added to the
    sampler's, and its
    :class:`~linkelf.core.noise.jitter.PeriodicJitter` tones and its ``jitter_sources`` spectra ahead of the sampler's own.
    A walk reads a path's clocks in path order, the transmitter's first, and takes both alike: each spectrum through a clock
    recovery's |1 - H|^2 into the random jitter and each tone through |1 - H| into the dual-Dirac bound
    (:func:`~linkelf.engines.statistical.walk.clock_jitter`), so the stand-in's jitter is the pulse walk's, term for term and in the
    same order. The transmitter's other ``jitter_extra`` levels (duty cycle, bounded jitter) are not on the screen, and its warnings
    name them. The sampler keeps its own jitter, which the walk takes as on any link: tones and spectra, a warning for its duty-cycle
    and bounded levels, and one for a frequency offset or spread spectrum when no clock recovery follows it.

    A clock recovery wired to the sampler (as :func:`pattern_walk` takes it) goes to the stand-in with its timing route, and the walk
    takes it there as on any link: its lock and gain from the stand-in's pulse, the small-signal response, so the
    first-order lock (the pattern path reads the lock on the patterns themselves), and its jitter through the loop's |1 - H|. A
    bang-bang detector's edges get the noise the stand-in's path carries (the noise after the cut), not the optical noise the screen
    adds at the decision; a warning says so where there is any. With no clock recovery, |1 - H| is 1.

    An inverting link: the stand-in's small-signal pulse carries the link's polarity, and the walk's receiver reads it
    at the decision device's input and corrects it as on any link (:mod:`~linkelf.engines.statistical.walk`, "An inverting link"), so
    the screen's figure and a loop's lock are the link's not inverted and its warnings carry the walk's.

    Parameters
    ----------
    conf : ConfiguredLink
    der_target, bin_v
        As :func:`~linkelf.engines.statistical.walk.walk`.
    **options
        Other keywords of :func:`~linkelf.engines.statistical.walk.walk`.

    Returns
    -------
    LinearizedResult

    Raises
    ------
    TypeError
        A link that is not configured.
    ValueError
        A link with no sampler, or one whose curves are all linear (the pulse path walks it); a clock recovery wired otherwise than
        :func:`pattern_walk` takes it; and what :func:`~linkelf.engines.statistical.walk.walk` refuses of a clock recovery on the
        stand-in link (a given ``clock`` with none, a Mueller-Muller lock it does not find).
    NotImplementedError
        What the pattern path refuses (:func:`pattern_walk`): crosstalk, a clock recovery with no timing route to the sampler or a
        second one, a sequence detector, any other loop during the run, a curve after the sampler, a first block that is not a
        :class:`~linkelf.blocks.transmitter.PamTransmitter`, or voltage noise before a curve; and what
        :func:`~linkelf.engines.statistical.walk.walk` refuses on the stand-in link (a second block of a kind it reads one of, an Rx
        FFE among them).

    Warns
    -----
    BlockNoiseNotTakenWarning
        As :func:`pattern_walk`, of the whole link (the walk of the stand-in raises none of its own): once per block, the same
        text in the result's ``warnings``.
    """
    from linkelf.engines.statistical.walk import walk

    if not hasattr(conf, "link"):
        raise TypeError("a link is walked configured: configure(link) first")
    precoded = precoding_stages(conf.link)                     # taken as off, the stand-in too
    link = precoding_off(conf.link).with_sections(rules=conf.engine.section_rules)
    plan = _plan(link)
    conf = dataclasses.replace(conf, link=link)
    path = path_stages(link, curves="any")[0]
    _refuse_noise_before_curves(path, plan)
    tx = link.blocks[plan.tx]
    n_levels = int(tx.n_levels)
    smp = link.blocks[plan.sampler]
    tb = smp.timebase
    m, fs = tb.samples_per_ui, 1 / tb.dt_s
    quiet, shift = _quiet(conf, plan)
    ss = _small_signal(quiet, plan, n_levels, cut=True, tx_noise=_noisy(tx))
    pulse = ss["pulse"]
    cut = link.blocks[plan.cut]
    through = list(link.through)
    rest = [link.blocks[n] for n in through[through.index(plan.cut) + 1:]]
    rj, dd = jitter_levels(path)
    with _warnings.catch_warnings():    # the stand-in's sampler carries the transmitter's jitter beside its own, each counted once: not
        _warnings.simplefilter("ignore", JitterDoubleCountWarning)      # one block's two levels; the link's own blocks warned when built
        rest = [b.with_settings(phase_samples=float(b.phase_samples) - shift, jitter_rj_ui=rj, jitter_dd_ui=dd)
                if b.name == plan.sampler else b for b in rest]
        rest = [_carried(b, tx) if b.name == plan.sampler else b for b in rest]       # its tones and spectra too
    # the transmitter's noise joins its per-UI output after its DSP: where the DSP shapes the response, the stand-in
    # carries the DSP's small-signal taps and the pulse is measured from there, so the walk takes the noise through the pulse without them
    own = _noisy(tx) and _dsp_shapes(tx)
    new_tx = PamTransmitter(tx.name, tb, n_levels=n_levels, amplitude_v=1.0, levels=tx.levels,
                            ffe_taps=tuple(_dsp_taps(quiet.link.blocks[plan.tx], n_levels)) if own else (1.0,),
                            noise_rms_v=(float(tx.tx_noise_rms_v) / float(tx.amplitude_v)) if tx.has_tx_noise else None)
    # the measured pulse holds the quiet transmitter's hold delay (the delay the same with jitter or without), which a
    # walk's pulse leaves out: the stand-in's filter takes the pulse from the symbol's start, and its own hold delays it by its own,
    # which the walk takes off its sampling instant, so the sampler moves by the difference and the walk reads the pulse where the
    # link's sampler reads the link, at the link's walk's cursor
    held = int(quiet.link.blocks[plan.tx].delay_samples)
    with _warnings.catch_warnings():                         # the stand-in's sampler, built above with its two levels quietly
        _warnings.simplefilter("ignore", JitterDoubleCountWarning)
        rest = [b.with_settings(phase_samples=float(b.phase_samples) + int(new_tx.delay_samples) - held) if b.name == plan.sampler
                else b for b in rest]
    fir = _SmallSignal(f"{plan.cut}.small_signal", _impulse_of_pulse((ss["pulse_tx"] if own else pulse)[held:], m), tb,
                       unit=cut.output_domain)
    from linkelf.blocks.link import Link

    surrogate = Link.chain(new_tx, fir, *rest)
    if plan.cdr is not None:                                     # the loop on the stand-in, as the pulse path takes it
        route = next(r for r in link.routes if r.source == plan.cdr)
        surrogate.blocks[plan.cdr] = link.blocks[plan.cdr]
        surrogate.add_route(route.source, route.target, route.setting, route.latency_ui)
    sigma2 = 0.0
    if plan.pd is not None:
        pd = link.blocks[plan.pd]
        got = _pattern_pass(quiet, plan, PT.de_bruijn(n_levels, 6), held, m)
        # the junction's own current where the shot noise arises there, as the photodiode draws it: the mean of the
        # square law's current with the dark current, not of the diode's output, which starts the pass from its pole at rest
        i_mean = float(np.mean((_junction_current(pd, got) if _SHOT_AT_JUNCTION else got["current"])[1]))
        taps = _ffe_taps(link, plan)
        n_fft = 1 << 15
        if pd.shot_noise:                    # the mean current's, from the junction through the diode's pole
            r = _with_ffe(_response_after(path, plan, from_pd_filter=_SHOT_AT_JUNCTION, fs=fs, n=n_fft), taps, m)
            sigma2 += 2 * ELEMENTARY_CHARGE_C * max(i_mean, 0.0) * fs / 2 * float(np.sum(r ** 2))
        linewidth = _linewidth(link.blocks[plan.light]) if plan.light else 0.0
        laser = _screen_laser_noise(quiet.link, plan, path, link, got, taps, m, fs, rin=_rin_source(link, plan), linewidth=linewidth,
                                    n=n_fft)
        for term in ("rin", "phase"):                                # the RIN, then the phase noise
            if term in laser:
                sigma2 += laser[term]
    with _noise_said_by_the_caller():                # the stand-in's blocks are the link's: said below of the whole link
        w = walk(dataclasses.replace(conf, link=surrogate, placed=None), der_target=der_target, bin_v=bin_v,
                 calibration_sigma_v=float(np.sqrt(sigma2)), **options)
    x = w.pdf.x_v
    j = int(np.searchsorted(x, -w.A_s))
    ser = float(2 * (n_levels - 1) / n_levels * w.cdf[min(j, w.cdf.size - 1)]) if j > 0 else 0.0
    bits = max(int(n_levels).bit_length() - 1, 1)
    warnings = ("approximate: the linearized response keeps the first-order term of the nonlinear part; the signal-signal beating "
                "and the curves' compression are left out",) + ((precoding_warning(precoded),) if precoded else ()) + tuple(w.warnings)
    warnings += tuple(x for x in _unplaced_block_noise(link) if x not in warnings)    # a declared noise nothing placed
    unweighed = _unweighed_block_noise(link)                        # a block's noise declared on no stage: said and raised
    warnings += tuple(x for x in unweighed if x not in warnings)
    _warn_noise_not_taken(unweighed)
    warnings += _off_the_screen(tx)
    cdr = None if plan.cdr is None else link.blocks[plan.cdr]
    if cdr is not None and cdr.phase_detector.edge_samples and sigma2 > 0:
        warnings += (f"{cdr.name}: the optical noise the screen adds at the decision (shot noise, and the laser's RIN and phase noise, at the "
                     "mean power) is not at the bang-bang detector's edge samples, so its gain may read high; the pattern path takes each "
                     "pattern's at its edge",)
    return LinearizedResult(w, ser, ser / bits, pulse, plan.cut, warnings)


def _carried(sampler, tx):
    """The stand-in's sampler with the transmitter's tones and timing spectra on it: its
    :class:`~linkelf.core.noise.jitter.PeriodicJitter` levels ahead of the sampler's own ``jitter_extra``, and its ``jitter_sources``
    ahead of the sampler's. A walk reads a path's clocks in path order, the transmitter's before the sampler's
    (:func:`~linkelf.blocks.paths.clock_tones`, :func:`~linkelf.blocks.paths.clock_spectra`), and takes both clocks' alike, so the
    stand-in's sums are the pulse walk's, term for term and in the same order. The sampler itself is returned when the transmitter
    holds neither."""
    tones = tuple(lv for lv in tx.jitter_extra if isinstance(lv, PeriodicJitter))
    sources = tuple(getattr(tx, "jitter_sources", ()))
    if not (tones or sources):
        return sampler
    return dataclasses.replace(sampler, jitter_extra=tones + tuple(sampler.jitter_extra),
                               jitter_sources=sources + tuple(sampler.jitter_sources))


def _off_the_screen(tx) -> tuple:
    """The transmitter's jitter the linearized screen leaves out: its stand-in transmitter holds none, and the RJ, the dual-Dirac
    jitter, the tones and the timing spectra move to the sampler, so its other extra levels (duty cycle, bounded
    jitter) are said (as a walk says what is not on a pulse)."""
    left = [type(lv).__name__ for lv in tx.jitter_extra if not isinstance(lv, PeriodicJitter)]
    if not left:
        return ()
    return (f"{tx.name}: its extra jitter levels ({', '.join(left)}) are not on the linearized screen, which moves its RJ, dual-Dirac "
            "jitter, tones and timing spectra to the sampler",)


# ------------------------------------------------------------------ the internal engine

class PatternEngine(StatisticalEngine):
    """The statistical engine on a configured link with curves too: a link whose curves are not all linear by its
    patterns (:func:`pattern_walk`), or with ``nonlinear="linearized"`` by the labelled screen (:func:`linearized_walk`); any other
    link, and a sheet's setup, as :class:`~linkelf.engines.statistical.engine.StatisticalEngine` runs it. Internal and exploratory
    (module notes): the public engine refuses a curved link."""

    def evaluator(self, conf, **options):
        from linkelf.engines.base import RunEvaluator
        from linkelf.engines.statistical.engine import _PrecodedRunEvaluator

        if not by_patterns(conf.link):
            return super().evaluator(conf, **options)
        precoded = precoding_stages(conf.link)
        engine = copy.copy(self)
        engine.observables = self.observables | ({"detector_ser", "detector_ber"} if precoded else {"ser", "ber"})
        return _PrecodedRunEvaluator(engine, conf, precoded, **options) if precoded else RunEvaluator(engine, conf, **options)

    def _walk(self, conf, **options):
        nonlinear = options.pop("nonlinear", "patterns")
        if nonlinear not in ("patterns", "linearized"):
            raise ValueError(f"nonlinear is 'patterns' or 'linearized', not {nonlinear!r}")
        if not by_patterns(conf.link):
            return super()._walk(conf, **options)
        W.refuse_time_domain_stages(conf.link)
        return _by_patterns(conf, nonlinear, **options)


def _by_patterns(conf, nonlinear, **options):
    """A link whose curves are not all linear: by its patterns, or by the labelled linearized screen."""
    from linkelf.engines.base import Provenance, Result
    from linkelf.engines.statistical.engine import _at_the_detector, _linkelf_version

    precoded = precoding_stages(conf.link)                       # its error ratios are the detector's
    if nonlinear == "linearized":
        r = linearized_walk(conf, **options)
        w = r.walk
        values = {"margin_db": [w.margin_db], "A_s": w.A_s, "A_ni": w.A_ni, "cursor": w.cursor, "pulses": w.pulses, "pdf": w.pdf, "cdf": w.cdf,
                  "xt_phases": w.xt_phases, "spans": w.spans, "ser": r.ser, "ber": r.ber, "method": "linearized", "label": r.label}
        values = _at_the_detector(values, precoded)
        budget = {k: float(np.real(w.budget[k])) for k in ("sigma_N", "sigma_TX", "sigma_rjit", "sigma_G") if k in w.budget}
        return Result(values=values, budget=budget, provenance=Provenance(
            engine="statistical", warnings=r.warnings, linkelf_version=_linkelf_version(), config=conf.record,
            methods=(("nonlinear", "linearized"),)))
    r = pattern_walk(conf, **options)
    values = {"margin_db": [r.margin_db], "ser": r.ser, "ber": r.ber, "ser_error": r.ser_error, "pdf": r.pdf, "cdf": np.cumsum(r.pdf.y),
              "level_pdfs": r.pdfs, "levels_v": r.levels_v, "thresholds_v": r.thresholds_v, "level_ser": r.level_ser,
              "margins_db": r.margins.margin_db, "window": r.window, "method": "patterns", "label": r.label}
    if r.clock is not None:                                       # a clock recovery's lock, gain and jitter
        values["clock"] = r.clock
    values = _at_the_detector(values, precoded)
    budget = {f"sigma_{k}": float(np.sqrt(np.mean(np.square(v)))) for k, v in r.budget.items()}
    return Result(values=values, budget=budget, provenance=Provenance(
        engine="statistical", warnings=r.warnings, linkelf_version=_linkelf_version(), config=conf.record,
        methods=(("nonlinear", "patterns"), ("window", r.window.method))))
