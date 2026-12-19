DecisionFeedback
================

:class:`~linkelf.blocks.receiver.DecisionFeedback` is in ``linkelf.blocks.receiver``. Its adapter is
:doc:`EqualizerAdaptation <equalizer_adaptation>`.

What it models
--------------

The slicer with a DFE, at the end of the through path. With no taps it is a plain slicer, and bypassed it is that plain slicer: a
slicer has no through, so ``bypass`` takes its taps away and it stays the decision device. It speaks
the equalizer contract (:class:`~linkelf.blocks.equalizer.TapEqualizer`, role ``"dfe"``) as the ideal feedback: it applies its taps
as given and its basis is the ideal one. It decides on the realized signal, so it
is noise dependent, and its decisions are reported as the observable ``"symbols"``. The DFE is decision-directed by default, and
data-aided with ``feedback="known"``, the genie-aided baseline.

Model and equations
-------------------

With :math:`x_k` the input, :math:`b_j` the taps and :math:`\hat{a}_k` the decided level in V:

.. math::

   y_k = x_k - \sum_j b_j \, \hat{a}_{k-1-j}, \qquad \hat{a}_k = \text{the slicer level nearest to } y_k.

The taps are relative to the cursor, as in IEEE 802.3 Eq. (93A-26): :math:`b_j = h_{j+1} / h_0`, without the limit
:math:`b_{max}`, which is not this block's. Eq. (93A-26) was read against the standard's text. The slicer levels are
:math:`h_0` times ``pam_levels(n)``, so the fed-back value is exactly the post-cursor ISI of that symbol when the decision is
right. Errors propagate.

With ``feedback="known"`` the transmitted level :math:`a_k` takes the place of :math:`\hat{a}_k` in the sum, and only there:

.. math::

   y_k = x_k - \sum_j b_j \, a_{k-1-j}.

Errors do not propagate, and the residual ISI of Eq. (93A-27) has no term for a wrong decision either. This is the cross-engine
baseline, with error propagation and bursts studied separately, by comparing a run against the default. Both forms feed back :math:`b_j` times a slicer level, and the
slicer decides on :math:`y_k` in both. A UI with no transmitted symbol yet feeds back nothing.

**Floating banks**: ``taps`` is one flat line, and ``floating_banks`` and ``n_fixed`` say which of its taps may be
non-zero, as on :doc:`SymbolFFE <symbol_ffe>`, by the same :func:`~linkelf.core.signal.dsp.taps.tap_mask`. ``start`` is an index into ``taps``,
so a bank at ``start`` covers post-cursors ``start + 1`` on, and ``n_fixed`` is :math:`N_b`. 802.3ck 93A.1.6.1 a) puts the first tap of a
bank from the first post-cursor after the fixed taps to the one that lets the bank end at :math:`N_f`, and b) leaves out a location that
overlaps a bank; both were read against the standard's text. That clause also says how to choose the locations. This block does not: given,
the banks are used as they are, and not given, there are none. A gap is exactly zero, and only the taps of the mask read a decision, so
a far bank costs its own length.

**The comparators**. A slicer is a bank of comparators, one per threshold in each interleaved group of a slicer
that runs below the rate; each has its own input-referred offset :math:`\Delta_{g,i}` and a minimum overdrive :math:`V_{min}`. The
comparator of threshold :math:`t_i` in group :math:`g = k \bmod G` (UI :math:`k` counted from the run's start) reads high when

.. math::

   y_k - (t_i + \Delta_{g,i}) \ge 0, \qquad \text{at random, as a fair coin, when } |y_k - (t_i + \Delta_{g,i})| < V_{min},

and the decision is the number of comparators that read high (a thermometer code, so one out of order costs one level). The
offsets are given (``slicer_offsets_v``, a row per group) or drawn once per run from its seed with ``slicer_offset_rms_v`` RMS and,
with ``slicer_trim_lsb_v``, trimmed to the nearest step of an offset DAC of that LSB, the calibration residual left
(:func:`~linkelf.core.noise.streams.slicer_offset_draw`). With noise of RMS :math:`\sigma` on levels :math:`\pm A`, a group's error
ratio is :math:`\tfrac12 Q((A - \Delta)/\sigma) + \tfrac12 Q((A + \Delta)/\sigma)`, and an offset costs the power penalty
:math:`10 \log_{10}(1 + |\Delta| / (Q \sigma))` (:func:`~linkelf.core.signal.ams.sampler.offset_power_penalty_db`: 0.577 dB for
1 mV with 1 mV of noise at 1e-12); an integrating receiver's budget is :math:`Q\sigma + |\Delta| + V_{min}`
(:func:`~linkelf.core.signal.ams.sampler.slicer_budget_v`). With none of them given the block is the plain slicer, to the bit.

Knobs
-----

.. block-knobs: DecisionFeedback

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
   * - ``levels_v``
     - V
     - required
     - increasing
     - Slicer levels, :math:`h_0` ``pam_levels(n)``.
   * - ``timebase``
     - —
     - required
     - :class:`~linkelf.core.types.TimeBase`
     - The engine grid.
   * - ``taps``
     - —
     - ``()``
     - any real taps; empty is a plain slicer
     - Feedback relative to the cursor, first post-cursor first.
   * - ``taps_input``
     - —
     - ``False``
     - needs a Live adaptation
     - The taps come per UI from :doc:`EqualizerAdaptation <equalizer_adaptation>`.
   * - ``feedback``
     - —
     - ``'decisions'``
     - ``"decisions"``, ``"known"``
     - What is fed back: the decisions, or the transmitted symbols.
   * - ``known_delay_ui``
     - UI
     - ``None``
     - not negative
     - ``"known"`` and ``train_ui`` only: the transmitted symbol of slicer UI k is symbol k - this. None: the delay of its decisions
       from the wiring, the cursors of the Rx FFEs before this block that are not bypassed.
   * - ``floating_banks``
     - UI
     - ``()``
     - sorted on input, no overlap, inside ``taps``
     - Banks of taps, each ``(start, length)``, ``start`` an index into ``taps``. None: no banks, and nothing selects them.
   * - ``n_fixed``
     - UI
     - ``None``
     - 0 to the first bank's start
     - Length of the fixed part of ``taps``. None: everything before the first bank, or every tap with no banks.
   * - ``noise``
     - —
     - ``()``
     - voltage sources
     - Passed to the linear view. No engine takes it: a time-domain run does not draw it and a statistical run does not weigh
       it, and each raises a :class:`~linkelf.blocks.noise.BlockNoiseNotTakenWarning` and says so in its result's warnings.
   * - ``thresholds_v``
     - V
     - ``None``
     - one fewer than the levels, each between its two
     - The slicer's thresholds, a setting of the receive DSP. None: midway between ``levels_v``, today's. The
       statistical engine reads them: the pulse path's figure side by side. A side whose threshold lies at or past the link's level
       there counts as closed, -inf dB, and the run says so.
   * - ``train_ui``
     - UI
     - ``None``
     - symbol index, 0 or more
     - A training schedule: the transmitted symbols fed back before this index, at ``known_delay_ui``, the decisions
       from it. None: none. No effect with ``feedback="known"``. The pair of :doc:`ClockRecovery <clock_recovery>`'s ``train_ui``.
   * - ``slicer_offsets_v``
     - V
     - ``None``
     - a row per group, a column per threshold; keyword only
     - The comparators' offsets, given. Not with ``slicer_offset_rms_v``.
   * - ``slicer_interleave``
     - —
     - ``None``
     - 1 or more; keyword only
     - The interleaved groups the offsets are drawn for. None: the rows of ``slicer_offsets_v``, or 1.
   * - ``slicer_offset_rms_v``
     - V
     - ``0.0``
     - 0 or more; keyword only
     - The offsets drawn once per run from its seed, each Gaussian of this RMS.
   * - ``slicer_trim_lsb_v``
     - V
     - ``None``
     - above 0, with ``slicer_offset_rms_v``; keyword only
     - The offset DAC's step: each drawn offset trimmed to its nearest multiple, the residual within half of it. None: untrimmed.
   * - ``min_overdrive_v``
     - V
     - ``0.0``
     - 0 or more; keyword only
     - Within this of its threshold a comparator decides at random, a fair coin drawn from the run's streams.
   * - ``levels_step_ui``
     - UI
     - ``None``
     - a whole number, 0 or more, with ``levels_after_v``; not with ``taps_input``; keyword only
     - The slicer UI from which its levels are ``levels_after_v``, as a receiver's level tracking follows a received power a test's
       attenuator steps there. A block with a step runs in the time domain only: the statistical engine and
       ``lower()`` refuse it. None: no step, the block as before.
   * - ``levels_after_v``
     - V
     - ``None``
     - rising, as many as ``levels_v``, ``thresholds_v`` between them; with ``levels_step_ui``; keyword only
     - Its levels from ``levels_step_ui`` on; the feedback already given keeps the levels it was given at.
   * - ``tap_mask``
     - —
     - derived
     - —
     - Which taps may be non-zero, None with no banks (:func:`~linkelf.core.signal.dsp.taps.tap_mask`).

Noise
-----

It declares none and adds none. A slicer-referred declaration (``Node.slicer()``) is realized by a ``"samples"`` adder just before
this block, after any ADC and Rx FFE: see :doc:`NoiseAdder <noise_adder>`.

Engine views
------------

**Time-domain engine (process view).** A ``"samples"`` chunk in. Output: the slicer input, a ``"samples"`` chunk. Observable
``"symbols"``: the decisions for UIs ``out.start`` on, which the engine aligns with the transmitted symbols and counts.
With ``taps_input=True`` it holds input it has no taps for, and ``observables["input"]`` is the input of the UIs emitted.

With ``feedback="known"`` the engine gives the block each chunk's transmitted symbols, as ``SettingUpdate("known", symbols,
apply_at_symbol=first_symbol)``, in either engine mode, and ``observables["fed"]`` is what it fed back, symbols, with -1 for nothing.
They reach the feedback only. The decisions stay the slicer's, so ``errors``, ``ser`` and ``ber`` are counted as ever and a CDR reads
the same observable, and a run's error count then has no error propagation in it. :func:`~linkelf.engines.timedomain.s_curve.measure_s_curve`
does the same for a block set this way. With ``known_delay_ui`` left to the engine the symbols are aligned to the delay of the
block's decisions as the wiring gives it: the cursors of the Rx FFEs before it that are not bypassed, a bypassed one passing its input
and delaying nothing, the rule a clock recovery's ``decision_delay_ui`` follows. A run warns where
those symbols are not the ones the slicer decides: on a lane whose transmitter precodes (the slicer decides the
precoded symbols), and, the block last on the through path, where the count pairs its decisions with other symbols than it fed back
(a sampler's phase past the link's own delay, as for a schedule below).

With ``train_ui`` the engine gives the block the symbols in the same way, and the block feeds them back for the slicer
UIs before that index and its decisions from it, the feedback's history carried across the switch: at the switch the first UI subtracts
the last symbol fed back. ``observables["fed"]`` is the symbols, then the decisions. It is the pair of a
:doc:`ClockRecovery <clock_recovery>`'s ``train_ui``: a Mueller-Muller loop reads the slicer input, and with the DFE's decisions
wrong while the eye is closed it reads a curve other than the one its model takes. Given the same index, the loop reads, while it
trains, the slicer input of correct decisions; see the clock recovery's page for the measurement. A run whose count pairs the
decisions with other symbols than the schedule fed back warns: on a link whose sampler's phase is past the link's own delay the
decisions lead their symbols, ``known_delay_ui`` cannot be below 0, and the warning says to take ``phase_samples`` that many UI
earlier, which samples the same instants. :func:`~linkelf.engines.timedomain.s_curve.measure_s_curve` takes no schedule: each offset
is held over the whole run.

**Statistical engine, on a sheet.** A sheet's link reaches the engine as the sheet's setup, which :func:`~linkelf.system.lower.lower`
makes from the link, and a DFE after the sampler and the Rx FFE is the sheet's; a sheet's link without one is refused where the
sheet's run has a signal path. Its ``taps`` and ``levels_v`` are the search's own, set again at every candidate: the setup cancels the post-cursors the DFE covers
in the peak-distortion PDF, with correct decisions assumed, its taps solved within ``b_max(1)`` and ``b_min(1)`` (Eq. (93A-26)) and
its positions from ``N_b`` and the floating-tap parameters, and :func:`~linkelf.system.run.run_system` gives the taps and levels it
chose as the block's (``result.settings``), with a warning naming the block when it held other taps. Every other setting is compared
with the DFE the sheet's reference link holds (decision-directed, no banks, its thresholds midway) and one that differs is refused,
naming the block, the setting and both values: ``taps_input``, ``feedback="known"``, ``train_ui``, ``floating_banks`` and ``n_fixed``,
``thresholds_v`` and a declared ``noise``. ``known_delay_ui`` does nothing while the block feeds back its decisions, so it is not
compared then. Error propagation appears only as the burst-probability figures of the report.

**Statistical engine, on a link.** Its taps come off the post-cursors they cover in the peak-distortion PDF, with correct decisions assumed. The block's ``levels_v`` set the scale.
A ``train_ui`` changes nothing there: the statistical engine reads the steady state, with correct decisions throughout.

**An inverting link**. The levels say which way the decision device expects the signal to point: they are
:math:`h_0` times ``pam_levels(n)``. On a link whose cursor is negative (a :doc:`PamTransmitter <pam_transmitter>` of negative
``amplitude_v``, a :doc:`TxDriver <tx_driver>` or :doc:`Tia <tia>` of negative gain, a pair swapped in a channel, a modulator on its
falling slope) the signal falls as the symbol rises. The receiver corrects the polarity in every engine, as a receiver with link
training does (IEEE P802.3dj D3.3 178B.7.7, a draft, detects a lane's polarity in training and corrects it): it reads the polarity at
this block's input, after every stage of the receiver before it, against the direction of its levels, and where they disagree its
DSP reads the signal negated from its first digital stage on (the first block after the sampler that is not an ADC), so the slicer,
the DFE's feedback, a :doc:`MlseDetector <mlse_detector>` and a :doc:`ClockRecovery <clock_recovery>`'s detector all see the
corrected signal. The run's warnings say how the polarity was read and that the figure is the link's not inverted. There is no
setting for it; on a link that does not invert nothing changes. How each engine reads it
(the links before and after):

- The time-domain engine reads it before the run: the through path up to this block's input runs once, noiseless and on its own
  sequence, and the response fitted where the count will pair the decisions gives the cursor. It draws nothing from the run's
  streams. On a noiseless inverse the decisions are the link's to the bit (they were mirrored, SER 0.49 NRZ and 0.75 PAM4, with no
  word); on a noisy one the error ratio is within the link's interval, the noise entering before the negation. It takes only levels
  that rise, and refuses others with a message that says so; and whatever it read, a run whose decisions are mirrored against the
  symbols sent (the count with symbol s read as L - 1 - s errs at less than half the direct one's ratio) warns.
- A walk reads the pulse at this block's input at the cursor it takes, where the cursor is the largest of the UI-spaced samples at its
  phase (elsewhere, an instant away from the main lobe or an eye shut by a larger post-cursor, it corrects nothing, as
  before), or at its largest sample before a clock recovery locks, and negates every walked pulse where it is against the levels: a
  DFE of rising levels on an inverse gives the link's figure (it added
  the post-cursors: PAM4 16.48 dB to -8.13 dB), in the physical placement and with a sheet's limits too. It takes falling levels (the
  receiver told the polarity) and corrects against them in the same way, on a link that does not invert too, its clock recovery's
  detector reading the decisions on the axis where they rise.
- A sheet's run reads the largest sample of the through channel's unequalized pulse, the one its cursor search reads: on a channel
  whose receive pair is swapped it finds the link's setting and margin (it found none before).

**The comparators.** A block with them (``comparators`` true: offsets given or drawn, or a minimum overdrive) has no linear view,
so the statistical engine refuses it, a walk naming the block and the time domain (a walk judges one threshold per level), and a
sheet's run refuses the settings as it refuses any that differ from its reference link's. The time domain reads them exactly, the
same in every chunking; with none of them the block is the plain slicer to the bit.

**Linear view.** A through (h = 1). Its note says decision feedback is not a frequency response: the statistical engine cancels
post-cursors instead. No engine calls it today; tests do.

**Two-port view.** None.

.. list-table::
   :header-rows: 1
   :widths: 22 30 24 24

   * - Setting
     - ``process``
     - ``linear()``
     - Statistical engine
   * - ``levels_v``
     - The slicer's levels, and the feedback.
     - No effect.
     - On a sheet, the search's own: the levels from the pulse, given back as the block's. On a link, the scale of the feedback.
   * - ``taps``
     - Feedback.
     - No effect.
     - On a sheet, the search's own (Eq. (93A-26)), given back as the block's; held taps that differ are named in a warning. On a
       link, the post-cursors they cancel.
   * - ``taps_input``
     - Taps per UI.
     - No effect.
     - On a sheet, refused (only a time-domain run takes it). On a link, the walk takes ``taps`` as the block holds them, the first
       taps: a Live loop's taps come in a time-domain run.
   * - ``feedback``, ``known_delay_ui``
     - What is fed back.
     - No effect.
     - Both engines assume correct decisions, the data-aided form. On a sheet, ``feedback="known"`` is refused (a time-domain run
       reads it); ``known_delay_ui`` does nothing with decisions fed back.
   * - ``train_ui``
     - What is fed back before the index, and the decisions after.
     - No effect.
     - On a link, no effect: the statistical engine reads the steady state. On a sheet, refused (a time-domain run reads it).
   * - ``floating_banks``, ``n_fixed``
     - Which taps read a decision; refused taps in a gap.
     - No effect.
     - On a sheet, refused when given: the run finds its own positions, from ``N_bg``, ``N_bf``, ``N_f`` (93A.1.6.1). On a link, each
       tap cancels its post-cursor, and a gap's taps, zero, cancel nothing.
   * - ``slicer_offsets_v``, ``slicer_interleave``, ``slicer_offset_rms_v``, ``slicer_trim_lsb_v``, ``min_overdrive_v``
     - Each group's thresholds, and a coin within the overdrive.
     - No linear view.
     - Refused, on a link and on a sheet: run the link in the time domain.

Loop and modes
--------------

Driven by :doc:`EqualizerAdaptation <equalizer_adaptation>`, through ``link.add_route("adapt", "dfe", "taps", latency_ui)``:

- **Off**: the block keeps the taps it was built with.
- **Fixed**: the engine sets ``taps`` before the run, given or solved once, in either engine mode.
- **Live**: needs ``taps_input=True`` and closed-loop mode. The loop's ``error="known"`` is its target only. What the block feeds
  back is its own ``feedback``, so the baseline, with nothing decided, takes both. The loop's LMS regressor is what the
  block fed back.

In every mode the loop reads ``tap_mask`` and keeps the banks where they are.

Every other loop that reads decisions observes this block: :doc:`ClockRecovery <clock_recovery>`,
:doc:`CtleAdaptation <ctle_adaptation>` and a Live :doc:`EqualizerAdaptation <equalizer_adaptation>`.

Relation to the standard
------------------------

The decision feedback equalizer of 93A.1.6: equations (93A-26), (93A-27) and 93A.1.6.1 for the floating taps. The residual goes to
the interference distribution of 93A.1.7.1. Sheet parameters: ``N_b``, ``b_max(1)``, ``b_min(1)``, ``b_max(2..N_b)``,
``b_min(2..N_b)``, ``N_b_step``, ``N_bg``, ``N_bf``, ``N_f``, ``bmaxg``, ``N_tail_start``, ``B_float_RSS_MAX``.

93A.1.6.1 finds the banks per channel, and applies the magnitude limit and the tail constraint of Eqs. (93A-37b, c). Here
``floating_banks`` is a setting, and neither of those is this block's. ``N_bg``, ``N_bf`` and ``N_f`` bound it through a profile
(:func:`~linkelf.profiles.design.check_bank_limits`): how many, how long, and the largest post-cursor.

Verification switches (``noise-der-dfe-bin-edge``, ``eq-mm-bmax``). Both are in the statistical engine, not on this
block.

Validation
----------

Unit tests:

- 13 tests: the slicer, the DFE removes known post-cursor ISI exactly, chunks equal one call
  with errors, decision-directed propagates errors and data-aided does not (on the function).
- 60 tests: chunk-size independence, taps per UI.
- 58 tests: with its loop.
- Tests: the data-aided form in a run. It is the function's result under
  any cut, it counts the AWGN slicer's SER where the decision-directed DFE on the same noise counts more, it finds an FFE's cursor,
  and a Live loop takes a tap from 0 to the post-cursor.

Saved results: 9 of 9 cases. The DFE removes known post-cursor ISI to 2.2e-16,
with 0 decision errors, in both forms. With noise and 653 errors, 51 chunks equal one call with 0 differing decisions.
21 of 21 cases; counted SER of NRZ and PAM4 slicers against the erfc formula.
19 of 19 cases. A bank on a reflection of 0.25 at 40 UI leaves 2.8e-18 inside the bank and
the pulse's own tail, 4.0e-5, just outside it; a bank elsewhere leaves 0.25. Live LMS reaches the tap within 3.7e-4 of the Wiener taps.

The comparators: the block alone: each group's decisions against its shifted threshold and a
thermometer's, a DFE with them against an independent loop, each group's counted error ratio against its closed form with an
offset and with a minimum overdrive, the course's known answers, no comparators the plain slicer to the bit, the drawn offsets
the run's seed's draw trimmed, the time domain on a minimal link and the walk's refusal, the refusals.

Not modelled
------------

The docstring has no list. From the code:

- tap limits and tap quantization: the taps are ideal numbers, and limits live in the loop;
- the tail constraint on floating taps of 93A.1.6.1: a limit of a solve, not of this block;
- a bank that moves in a run: positions are settings;
- an adaptive slicer reference: the levels are given;
- a feedback path with latency: a decision reaches the next UI at once;
- a comparator's metastability beyond its minimum overdrive (a decision late into the next UI), and offsets that drift in a run.

Example
-------

>>> import numpy as np
>>> from linkelf.core.operators.distributions import pam_levels
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import DecisionFeedback
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
>>> dfe = DecisionFeedback("dfe", np.array([-1.0, 1.0]), tb, taps=(0.5,))
>>> r = dfe.process(Chunk(np.array([1.0, 0.3, -0.9]), 0, tb, "samples", "V"), dfe.init_state(tb, None))
>>> r.out.values.round(12).tolist(), r.observables["symbols"].tolist()
([1.0, -0.2, -0.4], [1, 0, 0])

Data-aided, the second UI's wrong decision does not reach the third:

>>> from linkelf.core.types import SettingUpdate
>>> genie = DecisionFeedback("dfe", np.array([-1.0, 1.0]), tb, taps=(0.5,), feedback="known")
>>> r = genie.process(Chunk(np.array([1.0, 0.3, 0.9]), 0, tb, "samples", "V"), genie.init_state(tb, None),
...                   (SettingUpdate("known", np.array([1, 1, 1]), 0),))
>>> r.out.values.round(12).tolist(), r.observables["symbols"].tolist()
([1.0, -0.2, 0.4], [1, 0, 1])

One fixed tap and a bank on a reflection of 0.25 at post-cursor 4:

>>> a = np.array([1.0, -1.0, -1.0, 1.0, 1.0, 1.0])
>>> x = a + 0.25 * np.r_[np.zeros(4), a[:2]]
>>> dfe = DecisionFeedback("dfe", np.array([-1.0, 1.0]), tb, taps=(0.0, 0.0, 0.0, 0.25), floating_banks=((3, 1),), n_fixed=1)
>>> dfe.process(Chunk(x, 0, tb, "samples", "V"), dfe.init_state(tb, None)).out.values.round(12).tolist()
[1.0, -1.0, -1.0, 1.0, 1.0, 1.0]

Gallery: :ref:`sphx_glr_auto_examples_td_plot_sampler_dfe.py` shows the functions underneath.
