ClockRecovery
=============

:class:`~linkelf.blocks.receiver.ClockRecovery` is in ``linkelf.blocks.receiver``. It drives a :doc:`Sampler <sampler>`.

What it models
--------------

Clock and data recovery: a loop block of its own, off the through path. It observes the decision block, its output and
its ``"symbols"``, plus the sampler's edge samples for a bang-bang detector. Every ``update_ui`` UI it updates the loop and
sends the sampler its phase, applied ``latency_ui`` UI after the update. Feedback is chunk-delayed, not sample by sample.

Model and equations
-------------------

**Phase detectors** (:mod:`linkelf.core.signal.dsp.cdr`). Mueller-Mueller, baud rate, with :math:`y_k` the slicer input and
:math:`a_k` the decided level normalized to [-1, 1]:

.. math::

   z_k = y_k a_{k-1} - y_{k-1} a_k.

Its mean is zero where IEEE 802.3 Eq. (93A-25) puts :math:`t_s` when the slicer input is after a DFE: the pre-cursor equals
the post-cursor left after the first tap. Eq. (93A-25) was read against the standard's text.

Bang-bang (Alexander): on a used transition

.. math::

   z_k = \mathrm{sign}(e_k) \, \mathrm{sign}(a_{k-1} - a_k),

with :math:`e_k` the edge sample half a UI before data UI k, and 0 elsewhere. ``transitions`` says which transitions count:
``"symmetric"``, :math:`a_{k-1} = -a_k`; or ``"zero-crossing"``, every transition through 0.

**The loop.** Every U UI, at absolute symbol indices :math:`nU`, the mean detector output of the interval just ended, divided by
``pd_gain``, is a phase error e in UI, positive when the data is later than the sampling instant:

.. math::

   \psi_n = \psi_{n-1} + k_i e_n, \qquad \phi_n = \phi_{n-1} + k_p e_n + \psi_n.

The interpolator applies :math:`\phi_n`, rounded to its step if it has one, from UI :math:`nU + L`, L = ``latency_ui``.
With an ``interpolator`` (:class:`~linkelf.core.signal.ams.phase_interpolator.PhaseInterpolator`) the
applied phase is that of the code :math:`c = \mathrm{round}(\phi_n / \Delta)` from its code-to-phase table,

.. math::

   \phi_\mathrm{applied} = c \Delta + e(c \bmod N),

one lookup per update, :math:`\Delta` its step in UI and N its codes per turn; the table wraps, as the loop's phase is unbounded under
a frequency offset. An ideal interpolator rounds exactly as ``pi_steps_per_ui`` does.
``ki=0`` is first order; ``ki > 0`` is second order and tracks a frequency offset with no steady phase error. From
``freeze_ui`` on, :math:`\phi` and :math:`\psi` hold.

**Linear model.** :func:`~linkelf.core.signal.dsp.cdr.jitter_transfer` is the exact steady-state response of this sampled loop to
sinusoidal jitter, with interval averaging, hold, latency and decision delay.
:func:`~linkelf.core.signal.dsp.cdr.loop_gains` designs ``kp`` and ``ki`` for a bandwidth from the continuous-time second-order loop.

``pd_gain`` is a design value for scaling the gains, not a detector setting: a wrong value changes the bandwidth, not where the
detector locks. The loop runs at ``kp`` and ``ki`` times the detector's own gain (the slope of its S-curve at the lock) over
``pd_gain``, in every engine: the statistical engine takes that gain from the pulse or the patterns and the loop at it.
:func:`~linkelf.engines.timedomain.s_curve.measure_s_curve` supplies it with the lock point, from the link with
the loop open, and a gain can still be given directly. The Gaussian formula
:func:`~linkelf.core.signal.dsp.cdr.bb_pd_gain` with an assumed crossing jitter is about 3 times too high on a real channel.

Knobs
-----

.. block-knobs: ClockRecovery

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
   * - ``kp``
     - per update
     - required
     - not checked
     - Proportional gain, on the normalized error.
   * - ``ki``
     - per update
     - ``0.0``
     - not checked
     - Integral gain. 0: first order.
   * - ``detector``
     - —
     - ``'mm'``
     - ``"mm"``, ``"bb"``
     - Mueller-Mueller, or bang-bang on edge samples.
   * - ``update_ui``
     - UI
     - ``16``
     - at least 1
     - Update interval U.
   * - ``latency_ui``
     - UI
     - ``1``
     - positive; equal to the route's
     - Declared latency L.
   * - ``pd_gain``
     - V/UI or 1/UI
     - ``1.0``
     - positive
     - The detector's gain the gains were designed for: V per UI for ``"mm"``, per UI for ``"bb"``. The loop runs at ``kp`` and
       ``ki`` times the detector's own gain over this, in every engine.
   * - ``n_levels``
     - —
     - ``4``
     - tests use 2 and 4
     - Levels of the decisions: the transmitter's. :func:`~linkelf.system.config.configure` refuses a lane whose blocks disagree on it.
   * - ``phase0_ui``
     - UI
     - ``0.0``
     - not checked
     - Phase before the first update takes effect.
   * - ``pi_steps_per_ui``
     - —
     - ``None``
     - positive; not an integer allowed
     - Phase-interpolator resolution, the applied phase rounded to 1 / ``pi_steps_per_ui`` UI. The accumulator keeps full
       precision. None: continuous. Not with ``interpolator``.
   * - ``transitions``
     - —
     - ``'symmetric'``
     - ``"symmetric"``, ``"zero-crossing"``
     - Bang-bang only.
   * - ``decision_delay_ui``
     - UI
     - ``None``
     - not negative; the wiring's
     - The delay of the decisions it observes. None: every engine takes it from the wiring, the cursors of the Rx
       FFEs (:class:`~linkelf.blocks.receiver.SymbolFFE`) between the sampler and the observed block, plus an
       :class:`~linkelf.blocks.receiver.MlseDetector`'s ``depth``. A value given must be that one: every engine refuses another,
       naming it, for either detector. A bang-bang detector pairs its edges by it; the linear model and the statistical engine
       take it.
   * - ``observe``
     - —
     - ``None``
     - after the sampler
     - The decision block, a DFE or a sequence detector. None: the last block of the through path.
   * - ``start_ui``
     - UI
     - ``0``
     - symbol index
     - A mode schedule: before this index the loop sees no detector output, so it holds ``phase0_ui``.
   * - ``freeze_ui``
     - UI
     - ``None``
     - symbol index
     - A mode schedule: Live until this index, then Fixed at the phase reached. None: no freeze.
   * - ``noise``
     - —
     - ``()``
     - —
     - Declares nothing.
   * - ``interpolator``
     - —
     - ``None``
     - a :class:`~linkelf.core.signal.ams.phase_interpolator.PhaseInterpolator`
     - The phase interpolator with its code-to-phase table, in place of ``pi_steps_per_ui``: its own resolution in UI and, with a
       table, its turn in UI and each code's error. None: the rounding of ``pi_steps_per_ui``.
   * - ``train_ui``
     - UI
     - ``None``
     - symbol index, 0 or more
     - A training schedule: before this index the detector reads the transmitted symbols in place of the decisions,
       from it the decisions. None: no training.
   * - ``known_delay_ui``
     - UI
     - ``None``
     - any integer, below 0 too
     - With ``train_ui``: the transmitted symbol of observed UI k is symbol k - this. None: the engine sets it to the cursors of the
       Rx FFEs between the sampler and the observed block that are not bypassed, plus a sequence detector's ``depth``.

Noise
-----

It declares none. The loop itself shapes jitter: tracked low-frequency jitter is removed, and a bang-bang loop adds its own
dither. Jitter sources belong to the clocks, the :doc:`Sampler <sampler>` and the :doc:`PamTransmitter <pam_transmitter>`.

Engine views
------------

**Time-domain engine (process view).** Input: a ``"samples"`` chunk, the observed slicer input, with
``SettingUpdate("symbols", decisions, apply_at_symbol=start)`` and, for ``"bb"``, ``SettingUpdate("edges", values,
apply_at_symbol=first_ui)``. Output: a ``"timing"`` chunk, the phases in UI of the UIs the loop has now decided, from the first not
handed out before. Observable ``"updates"``: rows ``(ui, error_ui, phase_ui, integral_ui)``, kept in ``values["loops"]``. The engine
also reports ``"clipped_ui"``, the UIs whose offset hit the sampler's ``max_offset_ui``, and warns. A decision of -1 is a UI with no
decision yet, which gives no detector output. With ``train_ui`` the block also takes the transmitted symbols,
``SettingUpdate("known", symbols, apply_at_symbol=first_symbol)``, each continuing the last, which the engine gives it every chunk
(see Training below).

**On a sequence detector** (an :doc:`MlseDetector <mlse_detector>`), whose decisions come ``depth`` UI after their
inputs, the engine hands the loop each decision with its own input at the UI the decision is made, and as the slicer input the
target's error (:func:`~linkelf.core.signal.dsp.cdr.mlse_observer_chunk`):

.. math::

   y'_k = z_k - \sum_j b_j\, \mathrm{levels}[\hat a_{k-j}],

the slicer input of a DFE whose taps are the target's. The detector of Eq. (93A-25)'s form then reads
:math:`E[z] = \sigma_a^2 (h_1 - b_1 h_0 - h_{-1})`, so at high SNR the loop locks where the DFE receiver's loop does; a plain
Mueller-Mueller detector on the detector's input would see the target's post-cursor and pull the phase away. A bang-bang detector
pairs each decision with its own edge sample (the sampler's, which a DFE does not touch either). The first ``depth`` UIs carry no
decision. The depth is a decision delay in the loop, not a latency of its route: any route latency runs, and the loop's jitter
transfer is :func:`~linkelf.core.signal.dsp.cdr.jitter_transfer` with ``decision_delay_ui`` the depth plus the Rx FFE's cursor, which
every engine takes from the wiring. At 106.25 GBd and a 4 MHz loop, 64 to 96 UI raise the peaking by 0.01 to 0.02 dB; at 40 MHz, 96 UI take it from
1.26 to 1.48 dB.

**Statistical engine, on a sheet.** A sheet's link reaches the engine as the sheet's setup, which :func:`~linkelf.system.lower.lower`
makes from the link, and a clock recovery is not the sheet's: it is on no path (its route goes to the sampler), so lower refuses it,
naming it, with the sampler's ``timing_input``, and says that a walk takes the link. Annex 93A has no CDR loop. The sheet's search
fixes :math:`t_s` by Eq. (93A-25) or a search, the point the Mueller-Mueller loop settles on.

**Statistical engine, on a link.** Where the block is on a link, the sampling instant is its lock point: the zero of the detector's S-curve on the pulse (:func:`~linkelf.engines.statistical.walk.clock_lock`). Random jitter is what the error transfer 1 - H leaves (:func:`~linkelf.engines.statistical.walk.tracked_rj_ui`), with the decisions' delay the wiring gives. For the Mueller-Mueller detector this is a linear model, so a limit cycle or a slip exists only in a time-domain run.

The walk takes a Mueller-Muller loop as the time domain runs it. The detector reads the slicer's input, after the Rx FFE, so the lock is the falling zero, nearest the sampler's phase, of its S-curve on the pulse through the Rx FFE's taps with the DFE's first tap; the pulse is read between its samples as the sampler reads a waveform (a 4-point Lagrange cubic), and every decision is read at the lock itself, not at the nearest grid sample. The loop runs at ``kp`` and ``ki`` times the detector's own gain there, the S-curve's slope, over ``pd_gain``, as the time-domain loop does; the walk's warnings give that gain, the lock and the loop's bandwidth, and say when ``pd_gain`` is more than 10 % off the gain. On the jitter tolerance builder's Clause 179 test link the walk now locks at -0.00666 UI, within 1e-5 UI of the S-curve's zero the time domain measures with the loop open over 20 seeds and a quiet transmitter, and COM reads +5.14 dB with no noise; before, reading the sampler's input ahead of the Rx FFE, it locked at -0.434 UI and read -13.47 dB. The transmitter's jitter of a test case smears the time domain's S-curve and moves its zero by about 2e-4 UI, which the walk takes in the budget, not in the lock.

A bang-bang detector's S-curve depends on the spread of the crossings at its edges: the pulse's interference there, the noise and the jitter, which includes what the loop leaves. The walk computes the curve from the walked pulse (:func:`~linkelf.core.analysis.bb_detector.bb_edge_curve`) and solves the detector's gain, the residual jitter and the loop's hunting together (:func:`~linkelf.core.analysis.clock_path.bb_operating_point`): the loop runs at ``kp`` and ``ki`` times that gain over ``pd_gain``, as the time-domain loop does; the detector's own noise joins the random jitter, the hunting the dual-Dirac bound at half its peak to peak, and each tone goes through the loop at the gain of its own residual. The walk samples at the lock itself, between grid samples, as it does a Mueller-Muller loop's: until then it took the grid sample nearest the lock, up to half a sample from it, which read the NRZ reference link's error ratio with the loop closed about 5 % low against closed-loop runs, where the error ratio across the UI still slopes. The curve is the one the loop runs on, its own decisions: each edge's two decisions take the error ratio they have at that offset, from the slicer's input there (the pulse through the Rx FFE at the data sample, less the DFE's feedback), the noise at the slicer and the crosstalk, over the window of four symbols the decisions and the edge share, and a DFE fed its own decisions carries a wrong one into the next (:class:`~linkelf.core.analysis.bb_detector.BbSlicer`). On a link noisy enough to err the slope near the lock is lower than on the symbols sent and the loop tracks a tone less: against the time domain's curve measured with the loop open on the loop's own decisions the walk's slope is within 4 %, where on the symbols sent it was 5 to 11 % high, and a plain clock tone's residual reads 3 to 7 % low against closed-loop runs (6 to 9 % before). The curve takes a window's decisions as independent of the edge's interference from beyond the window, which holds while they err rarely (checked up to about 2e-2): where the eye is closed (a link erring near 0.4) it puts the lock at -0.10 UI against closed-loop runs' +0.04, and on the loop's own decisions the curve turns back past the lock (a rising zero, 0.36 to 0.43 UI late), beyond which a loop whose wander reaches it runs away, which the walk's values do not show; its warnings name both: an error ratio at the lock above 2e-2, read from the walk's PDF there (the links where the curve holds err up to 7.8e-3 by it, the closed-eye link at 0.44), and a rising zero within six RMS of the jitter at the sampling instants plus the dual-Dirac term from the lock (10.7 to 95 RMS away on the links where the loop holds, 3.97 and 4.29 on the two links, whose loops run off, or reach past it). On the noisy validation link most of the fall is the DFE's error propagation: with the DFE fed the symbols sent the decisions' own errors barely move the curve. A sequence detector's decisions, a transmitter with a level table, a link with no slicer and a given clock keep the curve on the symbols sent. A transmitter's own jitter, where its hold moves each symbol's pulse, is on the curve as the time domain moves it: each symbol's pulse read at the edge sample where its offset puts it, so an edge between two symbols moves by about the mean of their offsets, and the curve is not smoothed by it again; the sampler's jitter smooths it as before. With a transmitter's dual-Dirac of 0.05 UI on the NRZ reference link the lock is within 0.0003 UI of closed-loop runs this way, where taking it as a sampling jitter put it 0.001 to 0.004 UI off. Where jitter of a UI or more averages the curve on the loop's own decisions to no lock (it repeats every UI: the loop slips), the walk reads the curve on the symbols sent and says so. A gain and lock point measured with :func:`~linkelf.engines.timedomain.s_curve.measure_s_curve` can be given to the run instead (``clock=``). The block's fields keep their meaning: ``pd_gain`` is the loop's normalization, ``phase0_ui`` the start. A slip is still time-domain only, and the walk warns of a tone or a frequency offset the loop cannot slew to (:func:`~linkelf.core.analysis.clock_path.bb_slew_notes`).

With an ``interpolator`` the walk counts what it leaves at the sampling instants (:func:`~linkelf.core.analysis.clock_path.interpolator_jitter`). Under the drift of the sampler's frequency offset (:func:`~linkelf.engines.statistical.walk.clock_rotation`) the code turns at :math:`f_\mathrm{rot} = |\mathrm{ppm}|\,10^{-6} f_b / (\text{UI per turn})`, and harmonic k of the table, of amplitude :math:`a_k`, is a tone at :math:`k f_\mathrm{rot}` left as :math:`a_k |1 - H(k f_\mathrm{rot})|` (for a bang-bang loop at each tone's describing gain); the peak of their sum over a turn joins the dual-Dirac bound. For a Mueller-Muller loop the rounding joins the random jitter: :math:`\Delta^2/12` when the drift carries the code through the codes; otherwise the dither between the two codes about the lock, whose static error the loop takes up, at its mean over where the lock falls, the mean of :math:`\Delta_c^2/6`. A Mueller-Muller loop takes the tones at the mean drift of a spread spectrum and the walk says over what band they sweep. A bang-bang loop's rounding with no drift is in its hunting, and where its own noise drives it and it does not hunt, its held rounding joins the random jitter (``pi_steps_per_ui``'s row below; a table's step is its steps' RMS). Under a drift a bang-bang loop is taken by its orbit (:func:`~linkelf.core.analysis.clock_path.bb_orbit`), run once per walk: the loop's own update recursion on the detector's mean output, the data's phase ramp in its argument (a spread spectrum's profile too) and the interpolator looked up inside, read over whole turns of the code. Its spread, the hunting and the rounding the drift carries, joins the random jitter in place of the hunting with no drift; its mean, a first-order loop's lag behind the drift, joins the dual-Dirac bound; and its part locked to the turn, read on a second run with the table looked up band-limited, is the bounded term in place of the harmonic balance's, which takes the loop at its lock and is still reported (the result's ``interpolator``). On the noisy validation link (second order, no lag) the orbit's bounded term is the balance's within 0.4 % and 0.4 to 2.6 % below closed-loop runs' intervals (inside at a table of 0.005 UI), and its spread the step over sqrt(12) the balance left out (the random jitter within 0.3 % of the runs, 7 to 9 % low before); on a clean NRZ link with little noise its random term is within 2.1 % of closed-loop runs at 100, 10 and 1 ppm, where the hunting with no drift was 26 to 41 % low, and its bounded term inside the runs' intervals at every RJ from 0.002 to 0.03 UI, where the balance falls below them at every RJ but 0.005 UI, a first-order loop lagging the drift (the probes had read the bounded term 3.4 times low there over 8 turns, mostly the runs' own floor). The orbit costs 0.02 to 0.08 s at 100 ppm, 0.16 s at 10 ppm and 0.1 s at 1 ppm; a drift so slow that a turn is longer than 200,000 updates is read over those with no synchronous part, its tones then deep inside the loop's band. A noiseless link with a turning table under a drift walks (the curve, a step dithered only by the table's tone, takes that tone's describing gain). An orbit that leaves the curve (a slip) is not taken, and the walk says so; a slip and acquisition are time-domain only. A bang-bang loop whose table turns, whose largest harmonic is at or above :data:`~linkelf.engines.statistical.walk.BB_DRIFT_HARMONIC_UI` (0.02 UI) and whose curve takes the decisions as right gets a run warning that the bounded term may be low.

**An inverting link**. On a link whose cursor is negative the curve on the pulse as it is is turned over,
with no falling zero. The receiver corrects the polarity in every engine before the loop reads anything, as a receiver with link
training does, and the detector reads the corrected signal (a bang-bang detector its edge samples too): the walk reads the polarity at
the pulse's largest sample, before the loop locks, the pattern path from the patterns' means, the time domain from a noiseless pass of
its own, and the loop locks where the link's locks, with the same jitter (it was refused in the walk and the pattern path, and in the
time domain ran on decisions every one mirrored). The walk's detector reads a slicer's falling levels on the axis where they rise, so
they give the link's lock too. :doc:`DecisionFeedback <decision_feedback>` says how each engine reads the polarity.

**Statistical engine, a link that is not linear.** The pattern path takes the block wired as the time-domain engine runs it: its
timing route to the through path's sampler, the sampler's ``timing_input``, the slicer it observes, for ``"bb"`` the sampler's
``edge_samples``, and a given ``decision_delay_ui`` only if it is the Rx FFE's cursor, the wiring's (either detector);
otherwise it refuses it, naming what is missing. The loop is read from the noiseless pass of every pattern, not run in it (:class:`~linkelf.engines.statistical.patterns.PatternClock`,
in the run's ``values["clock"]``). For the Mueller-Muller detector, its mean output over the pass at each sampling offset, on the
slicer's input after the Rx FFE and the DFE and on the decisions, is its S-curve, exact for the patterns since zero-mean noise does
not move a mean: the falling zero is the lock, minus the slope there the gain. For the bang-bang detector, each window's edge sample
with that window's own noise at its edge instant (the receiver's noise, the transmitter's, and each pattern's shot noise, RIN and
phase noise before the Rx FFE) gives its early and late probabilities, and its two decisions, of its own slicer input at the offset with its noise there, the detector's decided sign (the walk's shared code; a DFE fed its own decisions carries each into the next), whose mean is the detector's curve with no jitter; its gain,
residual and hunting are then solved as on a pulse, and a measured gain and lock point can be given (``clock=``). The decisions are
read at the lock (the small-signal window read again there), and the jitter is the loop's, as on a pulse: the random jitter through
1 - H, a bang-bang loop's own noise and hunting, a clock's spectra and tones through the loop, the drifts it follows, an
``interpolator``'s terms. A Mueller-Muller loop runs at its gains times the patterns' gain over ``pd_gain``, as the time domain runs
it and the walk takes it on a pulse, and the warnings say when ``pd_gain`` is more than 10 % off that gain. Against the time domain on a receiver that compresses and an
IM-DD optical link the lock is within 8.2e-4 UI (Mueller-Muller) and
2.2e-3 UI (bang-bang) of the closed loop's mean phase, the S-curve's zero within 4.2e-4 UI and its gain within 2.5 % of the
measurement with the loop open, the error ratio within 3 % (Mueller-Muller) and 7 % (bang-bang) of the errors counted, and the jitter
transfer within 5 % for Mueller-Muller and 6 % for bang-bang up to the loop's bandwidth (a bang-bang loop's 7 to 14 % low at three
times it). A bang-bang detector compares its edge sample with 0, so an IM-DD receiver whose
levels sit on the mean power needs AC coupling before it (a :class:`~linkelf.blocks.linear.SlowCorner`), in either engine. The
linearized screen hands the block to the pulse path with the sampler, which takes it there on the small-signal pulse.

``pi_steps_per_ui`` alone is an ideal interpolator of that step: the time-domain loop rounds to it exactly as ``PhaseInterpolator(steps_per_ui=pi_steps_per_ui)`` does, and the walk counts its rounding the same way for a Mueller-Muller loop, at the same drift and lock: :math:`\Delta^2/12` when the drift carries the code, :math:`\Delta^2/6` otherwise, in the random jitter, with no tones (an ideal interpolator has no table). A step that is not a whole fraction of the UI is taken as it is. A bang-bang loop's rounding is in its hunting with no drift and in its orbit under one, and where its own noise drives it, with neither, its held rounding joins the random jitter; on a sheet's noise nothing is added, as for a table.

**Linear view.** None: it raises ``NotImplementedError``. Its linearized model is
:func:`~linkelf.core.signal.dsp.cdr.jitter_transfer`, a transfer on timing, not on the signal.

**Two-port view.** None.

.. list-table::
   :header-rows: 1
   :widths: 30 40 30

   * - Setting
     - ``process``
     - Statistical engine
   * - ``kp``, ``ki``, ``pd_gain``
     - The loop.
     - On a link, the loop's error transfer 1 - H at the detector's own gain over ``pd_gain`` (a bang-bang loop's solved gain, a
       Mueller-Muller loop's S-curve slope at the lock). On a sheet, refused with the block.
   * - ``detector``, ``transitions``
     - The detector.
     - On a link, the S-curve the lock is read from. On a sheet, refused with the block: the sampling-point rule is ``CDR`` and
       ``ts_anchor``.
   * - ``update_ui``, ``latency_ui``
     - The schedule.
     - On a link, in the jitter transfer. On a sheet, refused with the block.
   * - ``pi_steps_per_ui``
     - The phase step.
     - On a sheet, refused with the block. On a link, a Mueller-Muller loop's rounding joins the random jitter, as an ideal
       interpolator's of that step; a bang-bang loop's is in its hunting or its orbit under a drift, and where its own noise drives
       it (no drift, no hunting) the rounding of its phase held at its lock joins the random jitter: the
       rounded loop's own law, its phase drifting within a code with no pull back to the lock, from the step squared over 6 far below
       a step to over 12 for a spread of many steps, at its mean over the lock's place
       (:func:`~linkelf.core.analysis.clock_path.held_rounding_ui2`): 0.92 to 0.99 of what closed-loop runs add
       at four places of the lock (a rounded Gaussian phase, the form before, read 0.75 to 0.98), and the NRZ reference link's random
       jitter within 2.1 % of the runs averaged over four places on all 16 rows.
   * - ``interpolator``
     - The table's lookup in place of the rounding.
     - On a sheet, refused with the block. On a link, its tones and its rounding at the sampling instants.
   * - ``phase0_ui``, ``start_ui``, ``freeze_ui``
     - The mode schedule.
     - On a link, no effect: the walk reads the loop locked, from the sampler's phase. On a sheet, refused with the block.
   * - ``train_ui``, ``known_delay_ui``
     - The training schedule: what the detector reads before the index.
     - On a link, no effect: the walk, the pattern path and the linearized screen read the loop locked, and a schedule changes only
       how a time-domain run reaches the lock. On a sheet, refused with the block.

Loop and modes
--------------

The route says which sampler: ``link.add_route("cdr", "sampler", "timing", latency_ui)``, to a ``Sampler(timing_input=True)``,
with the block added to ``link.blocks``. Closed-loop mode only. At most one timing route. With none, the time domain does not run
the block, in either mode, and says so in its warnings: the sampler takes its own phase. A walk takes the block as
wired, and the pattern path refuses it.

The block has no ``mode`` field, because a CDR's mode is whether the link has one. In the terms:

- **Off**: no CDR on the link. The sampler has an ideal clock at its nominal phase, plus any jitter.
- **Fixed**: no CDR, and ``phase_samples`` given.
- **Live**: this block. ``start_ui`` and ``freeze_ui`` are its mode schedule, and ``train_ui`` what its detector reads at the start.

As for :doc:`GainControl <gain_control>` and :doc:`EqualizerAdaptation <equalizer_adaptation>`, a frozen loop holds the value it
reached, not the ideal one. The updates keep their schedule and change nothing. The integral holds too, so with a frequency
offset the phase error grows from the freeze on.

**Training**. Decision-directed, the loop reads the slicer's decisions, and far from the lock point they are wrong. On
the CDR validation's PAM4 link the eye is closed 0.385 UI from the lock: a Mueller-Muller loop started late locks in 3.2 to 3.8 times
the time of the loop driven by its detector's mean with correct decisions (the model; the CDR record's seed: 1,521 against 657 UI),
and one started early runs off, its offset held at the sampler's reach, as does a bang-bang loop started late. With ``train_ui`` the
detector reads the transmitted symbols in place of the decisions until that symbol index, as a receiver reads a link's training
pattern, then the decisions. The updates keep their schedule, and the decisions the run counts are the slicer's throughout.

The symbol of observed UI k is symbol k - ``known_delay_ui``. The engine sets it by the rule a data-aided DFE's feedback follows: the
cursors of the Rx FFEs between the sampler and the observed block, a bypassed one delaying nothing, plus a sequence
detector's ``depth``. Where the sampler's
``phase_samples`` is past the link's own delay its UIs decide later symbols (a run's ``delay_ui`` is below 0); give the loop that
delay, below 0 (the loop reads a UI's symbol only once the sampler has taken that UI, so it has been sent; a symbol not given is
refused). A run whose count pairs the decisions with other symbols than the schedule read warns, naming the value; where the loop
did not lock the count's pairing is not to be trusted, and the warning gives the SER it came with.

A Mueller-Muller detector also reads the slicer input, which a decision-directed DFE changes while its decisions are wrong. Give the
DFE the same schedule (:doc:`DecisionFeedback <decision_feedback>`'s ``train_ui``): it feeds back the transmitted symbols over the
same stretch, and the loop then reads, while it trains, the mean the model takes (the S-curve of
:func:`~linkelf.engines.timedomain.s_curve.measure_s_curve` with ``"known"``). A bang-bang detector reads the edge samples and the
levels alone, so the DFE's schedule changes nothing for it. On a sequence detector the engine makes the target's error with the
transmitted symbols while the loop trains.

Measured over 20 seeds from 0.385 UI either side of the lock, a schedule of 4,000 UI:

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * - Loop
     - Mean lock time over the model's
     - Decision-directed
   * - Mueller-Muller, the loop and its DFE trained, first and second order
     - 0.994 to 1.013 (held to 0.10)
     - late: 3.2 to 3.8; early: no seed locks
   * - Mueller-Muller, the loop trained, its DFE decision-directed
     - 0.860 to 1.057 (reported)
     - as above
   * - Bang-bang, the loop trained, first and second order
     - 1.011 to 1.062 (held to 0.15)
     - early: 1.11 and 1.14; late: no seed locks

The tolerance: one seed's lock time spreads by 5 to 11 % of the model's for Mueller-Muller and 8 to 34 % for bang-bang, which is why
the CDR record compares one seed within 0.25; the mean of 20 seeds has a standard error of 1.1 to 2.5 % for Mueller-Muller, and of
1.8 to 7.7 % for bang-bang, whose decision-directed lock from inside the open eye, the CDR record's own compared row, is itself 1.142
of the model on the mean. From inside the open eye (0.15 UI) a trained loop locks in the model's time as the decision-directed one
does (0.98 to 1.14 over the six starts), except a bang-bang loop started 0.15 UI late, which decision-directed takes 2.6 times the
model's time and trained 1.05.

After the switch the loop holds: at 0.07 V of noise its phase stays within 0.034 UI of its final one, its phase joins that of a loop
started at the lock with the same seed, and its errors counted from the switch are inside that loop's 95 % interval in 10 of 10 runs
(178 against 178 errors, 210 against 209, and so on). At 100 ppm on the noisy bang-bang link, second order from phase 0, the
seeds that slip decision-directed (1, 4 and 6 with the quadrature table, 6 with an ideal interpolator) pull in and hold when trained
over 10,000 UI. On a sequence detector started 0.25 UI late (the link), decision-directed the loop holds a false lock near
0.298 UI with 16,311 symbol errors; trained it locks at -0.0844 UI (the S-curve's -0.0837) with none.

The statistical engine reads the loop at its lock: the walk, the pattern path and the linearized screen take its lock point and its
jitter transfer, steady state, and none reads its start (``phase0_ui``, ``start_ui``, ``train_ui``). A training schedule changes only
how a time-domain run reaches the lock and what its first UIs count; ``skip_ui`` leaves them out of the count.

Refused: a route source or target of the wrong type, a sampler without ``timing_input``, a route latency that differs from
``latency_ui``, an observed block that does not follow the sampler, an aggressor that joins after the sampler, for ``"bb"`` a
sampler without ``edge_samples``, a given ``decision_delay_ui`` other than the wiring's (the Rx FFEs' cursors before the observed
block, on an :doc:`MlseDetector <mlse_detector>` its ``depth`` more; either detector; the message names the value), and
a ``train_ui`` on a lane whose transmitter precodes (the slicer then decides precoded symbols, not those sent).

With the FFE's tap before the cursor floating, a Mueller-Mueller CDR has no lock point and walks earlier. So with this detector
and a Live FFE the engine anchors that tap by default, and it warns only where the tap still floats: a Live
:doc:`EqualizerAdaptation <equalizer_adaptation>`, not frozen, given other ``anchor_taps``. A bang-bang detector needs none.

Relation to the standard
------------------------

The standard defines no CDR. Its nearest parts are the sampling time of Eq. (93A-25) and the sheet options ``CDR`` and
``ts_anchor``. The block's detector uses the actual first DFE tap.

Verification switches (``eq-mm-post-cursor-floor``, ``eq-mm-bmax``). Both are on how the statistical engine finds
:math:`t_s`, not on this block.

Validation
----------

Unit tests:

- 14 tests: detectors, the loop, the linear model.
- 9 tests: in a run, wiring refusals.
- 26 tests: the S-curve tool.
- Tests: a loop on a sequence detector's decisions.
- 14 tests: jitter tolerance.
- Tests: the loop on the pattern path, against the walk and the time domain.
- Tests: the training schedule, the block's switch and alignment, the runs from a
  closed eye, after the switch, at 100 ppm, on a sequence detector, and with no schedule.

Saved results:

- 28 of 28 cases, on PAM4 at 26.5625 GBd, design bandwidth 17.7 MHz, update 16 UI,
  latency 1 UI. Loop with an ideal detector against ``jitter_transfer``, 4.9e-15. Mueller-Mueller, measured :math:`|H|` against the
  model, largest error 0.019 first order and 0.021 second order; bandwidth 3.1 % and 2.8 % off the model. Bang-bang in its linear
  range, with the measured gain: bandwidth 16 % off. Final phase against the Mueller-Mueller lock point, 1.1e-3 UI. At plus and minus
  200 ppm, second order, tracking error 1.1e-3 UI. Chunk sizes 4096, 1000, 333 and 37: 2.0e-13 UI, decisions identical.
- 12 of 12 cases. Jitter tolerance against the linear loop's prediction, largest
  relative difference 14 % at uncapped points.

Not modelled
------------

From the docstring: the bang-bang loop's amplitude-dependent bandwidth on an open eye.
A loop on a sequence detector's tentative decisions (a low-latency slicer beside it) is not built: the loop reads the detector's final
decisions, ``depth`` UI late. A training schedule gives the loop the run's own symbols over a stretch; the training protocol of a PMD
(its frames, its requests, the pattern it sends) is not modelled, and an adaptation takes no schedule (its ``error`` holds for the
whole run).

Also: the digital loop's word lengths, and any clock block that owns the jitter it tracks: phase noise comes from the sampler's and the
transmitter's own fields. A phase interpolator's table is in both engines; the statistical engine's view of it is linear (a Mueller-Muller
detector's curvature makes harmonics of a large tone in a time-domain run, which the walk does not count, and a bang-bang loop's
tones read on its S-curve on the loop's own decisions, within a few per cent of the time domain's), and a Mueller-Muller loop's tones are taken at a spread spectrum's mean drift; a bang-bang loop under a drift is taken by its mean-field orbit. On a
link that is not linear the pattern path takes the loop as a linear model, as on a pulse; it leaves out a Mueller-Muller
detector's own noise (the wander its noisy output gives the loop, 5 to 12 % of the random jitter at the sampling instants on the
record's links), as a pulse does.

Example
-------

A second-order Mueller-Mueller loop locks on a smooth NRZ channel.

>>> import numpy as np
>>> from linkelf.core.operators.distributions import pam_levels
>>> from linkelf.core.signal.dsp.cdr import loop_gains, mm_lock_point, mm_pd_gain
>>> from linkelf.core.types import Stimulus, TimeBase
>>> from linkelf.blocks import ClockRecovery, ConvolutionFIR, DecisionFeedback, Link, PamTransmitter, Sampler
>>> from linkelf.engines.timedomain import TimeDomainEngine
>>> from linkelf.profiles.base import Parameter, Profile
>>> from linkelf.system import configure
>>> f_b, m = 26.5625e9, 16
>>> tb = TimeBase(ui_s=1 / f_b, samples_per_ui=m)
>>> n = np.arange(420)
>>> h = (n / 6.0) ** 2 * np.exp(-n / 6.0)
>>> tx, ch = PamTransmitter("tx", tb, n_levels=2), ConvolutionFIR("ch", h / h.sum(), tb, 256)
>>> pulse = np.convolve(tx.symbol_response(), ch.taps)
>>> peak = int(np.argmax(pulse))
>>> b1 = pulse[peak + m] / pulse[peak]
>>> lock = mm_lock_point(pulse, m, peak, b1 * pulse[peak])
>>> kp, ki = loop_gains(f_b / 1500, f_b, 16, damping=1.0)
>>> link = Link.chain(tx, ch, Sampler("smp", tb, phase_samples=peak, timing_input=True),
...                   DecisionFeedback("dfe", pulse[peak] * pam_levels(2), tb, taps=(b1,)))
>>> link.blocks["cdr"] = ClockRecovery("cdr", tb, kp=kp, ki=ki, pd_gain=mm_pd_gain(pulse, int(round(lock)), m, 2), n_levels=2)
>>> _ = link.add_route("cdr", "smp", "timing", 1)
>>> profile = Profile("nrz", "design", {"n_levels": Parameter("n_levels", 2)})
>>> r = TimeDomainEngine().run(configure(link, profile), Stimulus("random"), 20000, mode="closed_loop")
>>> phase = r.values["loops"]["cdr"]["updates"][-1, 2]
>>> bool(abs(phase - (lock - peak) / m) < 0.01), r.values["errors"].symbol_errors
(True, 0)

Gallery: :ref:`sphx_glr_auto_examples_td_plot_cdr_loop.py`, :ref:`sphx_glr_auto_examples_td_plot_cdr_training.py`,
:ref:`sphx_glr_auto_examples_td_plot_jtol.py`, :ref:`sphx_glr_auto_examples_noise_plot_phase_interpolator.py`,
:ref:`sphx_glr_auto_examples_optics_plot_optical_cdr.py`.
