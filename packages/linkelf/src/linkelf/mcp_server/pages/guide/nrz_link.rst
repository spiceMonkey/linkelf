Run the NRZ reference link
==========================

The NRZ reference link is a design run end to end in both engines: 25.78125 Gb/s NRZ over a backplane, a transmitter with a three-tap
FFE, the device packages of IEEE 802.3 Annex 93A, a CTLE, a 14-tap DFE and a bang-bang clock recovery on the DFE's decisions. It is
judged against a bit error ratio target and no clause's compliance. The example
(:ref:`sphx_glr_auto_examples_guide_plot_guide_nrz_link.py`) runs it on its synthetic backplane. Its optical twin, the same receiver
after an EML, 10 km of fiber, a photodiode and a TIA at 64 GBd, is :doc:`nrz_optical_link`.

Its profile
-----------

:func:`~linkelf.profiles.nrz_reference.nrz_reference_profile` is a design profile. Its values are the COM parameters IEEE Std
802.3-2022 Table 93-8 gives 100GBASE-KR4, under the COM sheet's names: the signaling rate, the device package of Annex 93A (its two
lengths, Tests 1 and 2), the receiver's bandwidth, the Tx FFE's ranges and cursor floor, the CTLE of Equation (93A-22) and its 13 DC
gains, the amplitudes, SNR_TX, the 14 DFE taps and their limits, the jitter and the receiver's noise density. Over the 802.3ck KR
COM sheet they give the sheet of Clause 93 field by field, so the statistical engine reads the profile as it reads that clause's own
sheet. The target is ``DER_0``, 1e-12 by default: an NRZ symbol carries one bit, and 1e-12 is the ratio of a link without forward
error correction; ``der_0=1e-5``, the table's own value, is the ratio at the FEC's input.

The noise is declared where it physically is (:mod:`linkelf.profiles.noise`): the transmitter's noise per symbol at its output, the
receiver's noise density at the CTLE's input through the receiver's filter, the table's random and dual-Dirac jitter at the
transmitter's clock, and the receiver clock's own random jitter and frequency offset at the sampler. What the table does not name is
a design value with its reason: the loop's bandwidth (10 MHz, which follows Table 93-7's jitter tolerance cases), its damping, update
interval, latency and phase interpolator, and the receiver clock's jitter and offset (100 ppm). The profile's module page gives each
reason.

The design states its transmitter's jitter model, ``jitter_mode="edge"``: the table's jitter moves the driver's
edges, as the package's default does (:doc:`jitter`). At the design point the search finds the Tx FFE (-0.18, 0.82,
0) on the synthetic link, where the link keeps a bit error ratio of 1.7e-13 and a slicer margin of 0.32 dB, and (-0.12, 0.88, 0) on
the Touchstone link, 2.5e-41 and 4.77 dB. Both pass the target; the jitter tolerance in edge mode is below.

Those are kept as history, and so are the comparisons of the two engines further down this page,
which were measured in pulse mode and say so.

.. code-block:: python

   profile = nrz_reference_profile()
   narrow = profile.apply(design_profile("narrow search", limits={"g_DC": (-12.0, -10.0)}))
   conf = configure(build_link(narrow), narrow)

Build it
--------

:func:`~linkelf.system.build.build_link` builds the link the profile describes, by the builder the profile names; its blocks carry a
sheet's reference link's names, so the profile's noise lands where it is declared when :func:`~linkelf.system.config.configure`
places it. Its channel is a :class:`~linkelf.blocks.channel.PackagedChannel` of the packages, the dies and the receiver's filter
around either

- the synthetic backplane (no files): a line of the COM sheets' board model 830 mm long, which loses 26.5 dB at f_b / 2 with the
  Test 2 packages, with an illustrative capacitive far-end and near-end crosstalk path, so the link runs anywhere; or
- a through file and its crosstalk files, ``build_link(profile, channels=ChannelFiles(thru, fext, next))``, read as a COM sheet
  reads them.

The channel's files here are the sheet's way: one through file between the sheet's own packages, with its crosstalk files, read as a
standard's sheet reads them. A design whose electrical chain is pieces, a package, a board, a connector, takes each piece's files in
the piece itself (``sparams=``), cascaded with the parametric pieces around it: :doc:`sparameter_sections`.
The two ways read a file alike, and on a sheet's case they give the same channel: a chip-to-module case's through file between its packages,
built as pieces, equals the sheet path's channel response to the bit.

:func:`~linkelf.system.build.build_options` lists what ``build_link`` takes for the profile: here the package case (``package_case``,
2 by default), the synthetic line's length (``length_mm``) and its crosstalk (``crosstalk``), the channel files (``channels``) and
the loop's phase interpolator (``interpolator``, below); any other keyword is refused with that list.

A configure that finds the blocks of one lane disagreeing on the number of levels refuses the link: a transmitter of
two levels with a clock recovery, a driver or a precoding decoder left at the default of four would send one modulation and decide
another. A crosstalk path may send another modulation than the victim's; its own blocks agree with its transmitter.

Run it in each engine
---------------------

:func:`~linkelf.system.run.run_system` runs the configured link in an engine and reports against the target. With no optimizer it
first searches as the profile says, as Annex 93A's search does (93A.1.6): every Tx FFE of the profile's ranges whose cursor is at least the
floor, at every CTLE setting, the link walked at each with the DFE's taps from the pulse and each far-end aggressor's Tx FFE at the
victim's, the setting with the highest margin at the target kept. Then the clock recovery: the walk with the loop gives its lock and
its detector's gain, and the loop is set to run at its designed bandwidth from its lock. Each crosstalk path's delay is set so that a
time-domain run samples it at its worst phase, the reference link's worst-case crosstalk phase, as Annex 93A reads crosstalk: the
search and the loop read each path with its delay left out,
at its worst, and the delay puts that phase at the victim's instant, both transmitters' jittered holds counted. The walk reads a path
that holds a delay where the delay puts it, as the time domain samples it, so it reads the run's crosstalk at the same phase. The
result's ``settings`` are what it found; another engine runs at them, given as :class:`~linkelf.engines.base.NoSearch`:

.. code-block:: python

   stat = run_system(conf, StatisticalEngine())                                         # the profile's search, then its report
   td = run_system(conf, TimeDomainEngine(), optimizer=NoSearch(stat.settings), n_symbols=300_000)

Read the report
---------------

The statistical engine's :class:`~linkelf.system.run.SystemResult` holds the bit error ratio at the sampling instant
(:func:`~linkelf.system.link_analysis.walk_ber`), the eye's height and width at the target from its BER contour, the bathtub across
the UI, the margin at the target (the figure of Equation (93A-1)), and the loop's lock and jitter as the walk takes them, with the
loop's orbit under the clock's offset, and the search's own record (``search``). Its ``verdict`` is ``"pass"`` when the bit error
ratio is at most the ``target``.

The bit error ratio reads the transmitter's jitter as the time domain moves it. In edge mode, the design's own, the jitter goes
through the transmitter's kernel, the step's slope at each edge with the offsets' correlation, the bounded jitter and the edges
nearest the decision by their exact law, and the error ratio read given the symbols (:doc:`jitter`). The rest of this
section is of pulse mode, the design's: each symbol's pulse is read where its
own offset puts it (:func:`~linkelf.core.analysis.jitter_to_voltage.moved_pulse_pdf`), where Annex 93A takes the jitter to first
order through the pulse's slope. The margin at the target keeps the annex's term. On this link's own dual-Dirac of 0.05 UI the moved pulses
read 24 % more variance from it than the slope does, as the time domain does, and the top level 0.15 mV lower. Where the
transmitter's jitter dominates, at a dual-Dirac of a quarter of a UI, the slope's term is orders of magnitude low and the moved pulses stay inside the
time domain's 99 % interval at 1e-3, 1e-4 and 1e-5. The bang-bang loop's curve moves the symbols' pulses at its edges the same way,
so its lock is within 0.0003 UI of closed-loop runs. A duty-cycle distortion or a bounded jitter on either clock is
taken by the moved pulses too: a duty-cycle distortion's two UIs are two eyes, and the figure is their mean error ratio, what a count
over all the bits gives. On the synthetic link, each at two amplitudes and both together on either clock, the walk reads 1.01 of the
time domain's ratio on average at the static instant (each of 20 rows inside the 99 % interval, or inside again on four times the
bits), and with the loop closed 1.01 on average, 19 of the 20 rows inside (it read 0.944 until the walk sampled the bang-bang
loop's lock itself; below). A periodic
tone on a clock is read the same way: what the loop leaves of it moves the sampling instant by the sinusoid, its arcsine law, against
every symbol's pulse, where the annex's slope would take a dual-Dirac at its peak. The run reads each
crosstalk path where its delay puts it (``crosstalk_phase="stated"``); the builder puts each path's worst phase there,
so this is also the walk's default reading, Annex 93A's worst phase.

The time domain's counts the bit errors of a closed-loop run of PRBS31 after the loop has settled, and gives the ratio with its
two-sided 99 % interval, the eye at the sampling instant (the slicer's input of each decided level) and the sampling instant's lock and
wander. Its verdict says what the count proves: at 1e-12 a run proves a fail, never a pass, since a pass needs some 4.6e12 bits with no
error; ``"not proven"`` is the verdict of a clean run of any length one can simulate. A link pushed to a ratio a run can count (more
noise) is where the two engines are compared, in the package's own validation. With the loop closed and the DFE fed the symbols sent, as the walk takes them, the walk lies inside the
time domain's two-sided 99 % interval at 1e-3, 3e-4, 1e-4 and 1e-5 on both links, on PRBS31 and on independent symbols.
PRBS31's register (x^31 + x^28 + 1) ties each symbol to two earlier ones, which makes the interference's tails
heavier than independent symbols' at low noise; the walk takes the symbols as independent. At these points the receiver's noise
dominates, so Annex 93A's slope term lies inside too (at one of the eight); where the transmitter's jitter dominates it
misses by orders of magnitude, as above.

With the DFE fed its own decisions, as a receiver runs, a wrong decision can make the next one wrong: the DFE's error propagation,
which the walk, like the method of Annex 93A, leaves out. The time domain's run measures it (``run_system(conf, TimeDomainEngine(), optimizer=NoSearch(settings),
error_propagation=True)``: the errors with the
DFE fed its decisions over those with it fed the symbols sent, and the decisions' bursts). On the synthetic link the ratio holds at
1.45 to 1.51 from 1e-3 to 1e-5, about 60 % of the errors in bursts, most of them of two: its first DFE tap, not the noise, sets how
often an error is followed by another, which suggests the same factor of about 1.5 at 1e-12. On the Touchstone link it is 1.00 to
1.01, its bursts gone by 1e-5, which suggests none. These are measurements on two links, not a model.

The clock recovery on the link
------------------------------

The loop is characterized in both engines (the example :ref:`sphx_glr_auto_examples_guide_plot_guide_nrz_cdr.py`). The figures
of this section until "In edge mode" were measured with the design in pulse mode.

**Where the walk samples.** The walk reads the bang-bang loop's lock itself, between the pulse's grid samples, as the time domain
samples it (and as it reads a Mueller-Muller loop's). It used to read the grid sample nearest the lock, up to half a sample (1/64 UI)
away, where the error ratio across the UI still slopes: that read the ratio with the loop closed about 5 % low. The walk with the loop
now gives the ratio of a static instant at the lock with the loop's jitter, and the time domain's closed loop the ratio of its open
loop at the same instant and jitter (at 1e-4, 0.98 and 1.02 of it on the two links, inside its interval). The loop's random jitter at the sampling instants lies within 2.1 % of closed-loop
runs on all 16 of the rows (both links, 0 and 100 ppm, a latency of 16 and 1 UI, with and without the transmitter's
dual-Dirac), averaged with no drift over four places of the lock between two codes, as the walk's rounding is: a loop that rounds its
phase holds it at its lock with no pull back within a code, and its rounding follows the rounded loop's own law
(:func:`~linkelf.core.analysis.clock_path.held_rounding_ui2`), between the step squared over 6 and over 12. On the Touchstone link the
walk reads its loop's own noise 12 % high in RMS (the time domain's detector output over an update varies 0.83 times what
independent UIs give, 1.09 times on the synthetic link): its detector's output is correlated from UI to UI, which the walk does not
model; the random jitter there stays within 2.3 %.

**The jitter transfer** (:func:`~linkelf.system.link_analysis.link_jitter_transfer`, on any link with a clock recovery). The walk's is the sampled loop's at its
detector's gain at the operating point, its update interval and its route latency: -3 dB at 10.57 to 10.58 MHz and 1.28 dB of peaking on
both links. The time domain's is measured: a sinusoid on the transmitter, its amplitude and phase in the sampling instants over the
input's, at 11 frequencies from 1 to 100 MHz, six seeds each, at peaks of 0.005, 0.01 and 0.02 UI (small against the jitter at the
detector's edges, the transmitter's dual-Dirac of 0.05 UI and some 0.008 UI RMS, and large enough to read).
At 0.02 UI the time domain's lies within 0.33 dB of the walk's below the bandwidth on both links at 0 and 100 ppm, its -3 dB
frequency within 4.4 % (10.1 to 10.6 MHz) and its peaking within 0.12 dB; with the clock's 100 ppm, and on the synthetic link, at
every amplitude measured. A bang-bang loop's gain falls as the sinusoid grows, but little here: the transmitter's dual-Dirac of
0.05 UI sets the jitter at the detector's edges, and the walk's describing gain at 0.02 UI is within 0.6 % of its linearized one.
With no drift, though, a sinusoid smaller than the interpolator's step (1/64 UI) is followed by the loop's dither between two codes,
which on the Touchstone link, whose loop noise is 0.30 of a step, lowers the bandwidth to 8.6 MHz at 0.005 UI and 9.3 MHz at
0.01 UI (with no step it is the walk's again, within 0.19 dB; part A_steps). So on these two links the walk's linearized gain holds
for a sinusoid of 0.02 UI peak, above the interpolator's step, and for every amplitude measured under the clock's drift, which turns
the codes; below a step with no drift the step's dither, which the walk does not model, lowers the loop's bandwidth where the loop's
own noise is small against the step.

**The jitter tolerance** (:func:`~linkelf.system.link_analysis.link_jitter_tolerance`) is judged against the mask the profile holds,
here an illustrative one, :func:`~linkelf.profiles.nrz_reference.nrz_jtol_mask`: 0.1 UI peak to peak above a corner at f_b / 1667 (15.47 MHz), rising 20 dB a
decade to 1 UI at a tenth of it. It is not a standard's: IEEE Std 802.3-2022 sets no sinusoidal jitter tolerance for this link, and a
margin below 0 dB against the mask would be a result, not a failure. The time domain sweeps seven frequencies from an eighth of the
corner to eight times it, at 1e-4, on independent symbols with the DFE fed the symbols sent (as the walk takes them; fed its own
decisions beside it), the loop started at its lock as the sinusoid leaves the signal. The walk finds the amplitude at which its bit
error ratio reaches the target, the loop's error transfer applied as it takes a tone (each tone at its own describing gain), and the
residue read as the sampling instant moved by the sinusoid: the slope's first order, which misses the main cursor's fall over an
offset of a few tenths of a UI, read the Touchstone link's tolerance 33 % high at the corner (the synthetic link's 8 %).
At every one of the seven frequencies on both links the walk's tolerance at 1e-4 lies inside the time domain's bracket widened by
10 % (the largest amplitude that passed, the smallest that failed above it). Against the mask, at 1e-4, the time domain's margin is
+3.4 to +15.4 dB and the walk's +3.2 to +15.4 dB; the walk at the design's own 1e-12 leaves +0.3, -1.9, +0.1 and then +4.3 to
+4.8 dB on the synthetic link from an eighth of the corner up, and +2.1 to +11.7 dB on the Touchstone link: the synthetic link
tolerates at 1e-12 less than the mask at a quarter of the corner, a result of the link and the illustrative mask. Below the
bandwidth the bang-bang loop slews: its gain falls as the sinusoid's residue grows, and the walk takes each tone at its own
describing gain, from the branch on which the loop tracks it (a locked loop's), so at an eighth of the corner the walk's residue is
the runs' within a few per cent until that branch folds, a little below where the runs begin to err; the linear estimate,
margin over :math:`|1 - H|` at the loop's linearized gain (:func:`~linkelf.core.analysis.jtol.jtol_linear`), reads two to three times the
tolerance there and meets it from the corner up.

**In edge mode**, the design's, the same sweep at the edge-mode search's settings puts the walk's tolerance at 1e-4 inside the
time domain's bracket widened by 10 % at all eight frequencies on both links (the mask's seven and the loop's 10 MHz), 0.95 to 1.07
times the largest amplitude that passed. The error ratio reads each tone the loop leaves by its arcsine law, as the moved pulses
read it. At the design's own 1e-12 the Touchstone link meets the illustrative mask with +2.4 to +11.5 dB
(+2.1 to +11.7 dB in pulse mode); the synthetic link, which keeps 0.32 dB of slicer margin at its design point in edge mode,
tolerates about 0.08 UI peak to peak from the corner up and misses the mask by 1.5 to 7.4 dB at every frequency, a result of the
link in edge mode and the illustrative mask.

**The phase interpolator's table** (:func:`~linkelf.profiles.nrz_reference.nrz_reference_interpolator`, the link built with it by
``build_link(profile, interpolator="illustrative")``) is illustrative, not measured: over one turn of a
half-rate clock (128 codes of 1/64 UI), its integral nonlinearity is the turn's 4th harmonic of 0.35 LSB and its 8th of 0.13 LSB,
within 0.5 LSB, and a smaller differential term alternates 0.05 LSB from code to code. Under the clock's 100 ppm the code turns at
1.29 MHz and the table's harmonics are tones at 5.16, 10.3 and 82.5 MHz through the loop's error transfer. On both links at 0 and
100 ppm, the loop closed, the walk's random jitter at the sampling instants lies within 5 % of closed-loop runs (with no drift
averaged over sixteen places of the lock across the table's turn, as the walk's rounding is its mean over the codes) and its
bit error ratio inside their 99 % interval at 1e-3 and 1e-4; with an ideal interpolator of the profile's step the walk is unchanged
to the bit. With no drift the table shows as an offset of the code the loop holds, which the sampling instant does not follow.
Under the drift the tone's peak at the harmonics the loop tracks (the 4th, 8th and 12th of the turn) lies within 1.1 % of the
runs'. At the code rate (the alternating term and its sidebands) the walk's orbit is a mean field: it holds those terms as the loop
applies them on average, where a run's own noise dithers the loop across neighbouring codes and averages them (on the synthetic link
to about half, on the Touchstone link to 0.8), so the walk reads them high, on the safe side, and the peak over all the orbit's
harmonics up to 9 % high.

Swap the channel, change a design value
---------------------------------------

The channel is a variant of the link, so another backplane is ``build_link(profile, channels=ChannelFiles(...))``. A design value is a keyword of the profile: ``nrz_reference_profile(rx_clock_offset_ppm=0.0)`` or
``nrz_reference_profile(der_0=1e-5)``. The search honours the profile's limits, so a design profile applied on top narrows it, as the
example does with the CTLE's range:

.. code-block:: python

   narrow = profile.apply(design_profile("narrow search", limits={"g_DC": (-12.0, -10.0)}))

Further
-------

- Function pages: :doc:`/api/profiles.nrz_reference`, :doc:`/api/system.build`, :doc:`/api/system.link_analysis`,
  :doc:`/api/system.config`,
  :doc:`/api/engines.statistical.walk`, :doc:`/api/engines.timedomain.engine`.
- Blocks: :doc:`/blocks/clock_recovery` (the bang-bang loop, its S-curve on its own decisions and its orbit under a drift),
  :doc:`/blocks/index`.
- Examples: :ref:`sphx_glr_auto_examples_guide_plot_guide_nrz_cdr.py` (the loop's jitter transfer and jitter tolerance),
  :ref:`sphx_glr_auto_examples_guide_plot_guide_block_link.py` (a block link in both engines),
  :ref:`sphx_glr_auto_examples_td_plot_cdr_loop.py` (a clock recovery loop in the time domain).
