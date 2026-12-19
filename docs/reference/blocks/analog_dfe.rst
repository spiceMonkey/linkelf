AnalogDfe
=========

:class:`~linkelf.blocks.analog_dfe.AnalogDfe` is in ``linkelf.blocks.analog_dfe``. Its adapter is
:doc:`EqualizerAdaptation <equalizer_adaptation>`, in its fixed mode.

What it models
--------------

A decision feedback equalizer whose feedback is an analog summer's, at its system level. Each tap's feedback is a
current that a tap DAC sets and a latched decision switches. It reaches the summing node a delay after the clock edge that latched
the decision, and the node follows it with its own step response. So part of each tap is left on later post-cursors. The summer adds
its own noise and has a linear range. Its first tap may be loop-unrolled: a comparator set for each level the previous decision may
take, which makes tap 1 exact.

Each analog limit is a behavioural parameter, and no circuit is built (of the analog circuits only the TIA's and the
CTLE's are modelled). It is a :doc:`DecisionFeedback <decision_feedback>`, so it keeps that block's levels, slicer, comparators,
data-aided feedback and training schedule. Every engine and adapter that reads a DFE reads this one. What differs is
what its hardware does with the taps, which it states through the equalizer contract
(:class:`~linkelf.blocks.equalizer.TapEqualizer`, role ``"dfe"``). At its defaults it is the DSP DFE to the bit, at the ``"ideal"``
level. Setting any of its own parameters puts it at the ``"system"`` level.

Model and equations
-------------------

**The feedback's pulse response** (:func:`~linkelf.core.signal.ams.analog_dfe.feedback_shares`). One decision drives a tap for one UI.
The share of tap :math:`j` that lands at post-cursor :math:`m` is

.. math::

   p_j[m] = G(m + a - L_j) - G(m - 1 + a - L_j), \qquad m = 1, 2, \ldots

In this equation:

- :math:`G` is the summer's step response.
- :math:`L_j` is the tap's launch after its decision's clock edge, in UI.
- :math:`a` is the instant read: 0 at the data sample, :math:`-1/2` at the edge sample.

The summer's step response takes one of three forms:

- one pole: :math:`1 - e^{-t/\tau}`;
- two coincident poles: :math:`1 - (1 + t/\tau) e^{-t/\tau}`;
- a window that integrates over :math:`W`, ending at the sampling instant: :math:`\min(t/W, 1)`.

The columns :math:`p_j` are :attr:`shares`, and those at the edge samples are :attr:`edge_shares`. With :math:`b_j` the tap DAC's
taps (:meth:`realized_taps`), the summer's output is

.. math::

   y_k = x_k + n_k - \sum_{m \ge 1} \Big(\sum_j p_j[m]\, b_j\Big)\, \hat a_{k-m}, \qquad \text{clipped to } \pm V_{range},

where :math:`n_k` is the summer's noise. :meth:`cancels` returns the sum in brackets. The ideal feedback (no delay and no pole) is
the identity, so the equation reduces to :doc:`DecisionFeedback <decision_feedback>`'s.

**The launch.** In the direct form, tap :math:`j` (counted from 1) of the decision at edge :math:`k` launches at edge
:math:`k + j - 1`, ``feedback_delay_ui`` after it. The loop of tap 1 closes only below 1 UI (UCB/EECS-2016-178,
Eq. 3.1, p. 52), and 1 UI or more is refused.

With an unrolled first tap, tap 1 is exact. Tap 2 is driven from the multiplexer, so it launches ``feedback_delay_ui + mux_delay_ui``
after its decision's edge and must land within 2 UI (Eq. 3.3, p. 54). With ``mux_delay_ui`` None, tap 2 is retimed by the next edge,
as in the direct form.

**Known answers.**

- One pole settling for :math:`n_\tau = (1 - L)/\tau` time constants leaves :math:`e^{-n_\tau}`: 4.98 % at three (Thakkar,
  UCB/EECS-2014-189, Eq. 2.7, p. 32). A solve makes up the tap by :math:`1/(1 - e^{-n_\tau})`, 1.05 at three (UCB/EECS-2016-178,
  footnote 29, p. 109).
- Two coincident poles leave :math:`(1 + n_\tau) e^{-n_\tau}`, 19.9 % at three.
- A half-UI integrating window whose feedback arrives :math:`T_d` into it weighs the tap :math:`1 - T_d/(T/2)` (Thakkar, p. 93).

**The tap DAC** (:func:`~linkelf.core.signal.ams.tap_dac.tap_dac`). Each tap is rounded to the nearest code and
clipped at its range. A run says so where a tap asks past the range.

**The clock's jitter** (counted once). The feedback launches at one jittered edge and is read at another, so its
shares move with the offsets of the edges they span. Under one pole that is about :math:`(1 - s)\,\sigma/\tau` for tap 1's settled
share :math:`s`. The time domain runs the feedback from the offsets the sampler took
(:func:`~linkelf.core.signal.ams.analog_dfe.feedback_taps_per_ui`). The walk takes the first-order variance for the sampler's random
jitter, white from UI to UI (:func:`~linkelf.core.signal.ams.analog_dfe.feedback_jitter_var`). A settled feedback and an unrolled
tap 1 have none.

**The comparators** are :doc:`DecisionFeedback <decision_feedback>`'s. With ``unrolled``, each comparator set has its
own offsets: ``slicer_offsets_v`` holds a row per set in each group, group-major, and the set the previous decision chooses decides.

Knobs
-----

.. block-knobs: AnalogDfe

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
     - Slicer levels, :math:`h_0` ``pam_levels(n)``, and the levels fed back.
   * - ``timebase``
     - —
     - required
     - :class:`~linkelf.core.types.TimeBase`
     - The engine grid.
   * - ``taps``
     - —
     - ``()``
     - any real taps
     - The taps asked of the tap DAC, relative to the cursor, first post-cursor first.
   * - ``taps_input``
     - —
     - ``False``
     - not at the system level
     - As :doc:`DecisionFeedback <decision_feedback>`'s. At the system level, refused: the taps come from a fixed solve or are given.
   * - ``feedback``
     - —
     - ``'decisions'``
     - ``"decisions"``, ``"known"``
     - What is fed back.
   * - ``known_delay_ui``
     - UI
     - ``None``
     - not negative
     - As :doc:`DecisionFeedback <decision_feedback>`'s.
   * - ``floating_banks``
     - UI
     - ``()``
     - none at the system level
     - As :doc:`DecisionFeedback <decision_feedback>`'s. At the system level, refused.
   * - ``n_fixed``
     - UI
     - ``None``
     - 0 to the first bank's start
     - As :doc:`DecisionFeedback <decision_feedback>`'s.
   * - ``noise``
     - —
     - ``()``
     - voltage sources
     - As :doc:`DecisionFeedback <decision_feedback>`'s: no engine takes it. The summer's own noise is ``summer_noise_rms_v``.
   * - ``thresholds_v``
     - V
     - ``None``
     - one fewer than the levels, each between its two
     - The slicer's thresholds. None: midway between ``levels_v``.
   * - ``train_ui``
     - UI
     - ``None``
     - symbol index, 0 or more
     - A training schedule, as :doc:`DecisionFeedback <decision_feedback>`'s.
   * - ``slicer_offsets_v``
     - V
     - ``None``
     - a row per group (and, unrolled, per set), a column per threshold; keyword only
     - The comparators' offsets, given.
   * - ``slicer_interleave``
     - —
     - ``None``
     - 1 or more; keyword only
     - The interleaved groups.
   * - ``slicer_offset_rms_v``
     - V
     - ``0.0``
     - 0 or more; keyword only
     - The offsets drawn once per run, each Gaussian of this RMS; unrolled, one set per level in each group.
   * - ``slicer_trim_lsb_v``
     - V
     - ``None``
     - above 0, with ``slicer_offset_rms_v``; keyword only
     - The offset DAC's step.
   * - ``min_overdrive_v``
     - V
     - ``0.0``
     - 0 or more; keyword only
     - Within this of its threshold a comparator decides at random.
   * - ``levels_step_ui``
     - UI
     - ``None``
     - a whole number, 0 or more, with ``levels_after_v``; keyword only
     - The slicer UI from which its levels are ``levels_after_v``: the summer's slicer and its feedback's levels switch
       there. Time domain only. None: no step.
   * - ``levels_after_v``
     - V
     - ``None``
     - rising, as many as ``levels_v``; with ``levels_step_ui``; keyword only
     - Its levels from ``levels_step_ui`` on.
   * - ``feedback_delay_ui``
     - UI
     - ``0.0``
     - 0 to below 1 (direct); keyword only
     - From the clock edge that latches a decision to its feedback's arrival at the summer: the latch's clock-to-Q and the tap
       DAC's delay.
   * - ``summer_tau_ui``
     - UI
     - ``0.0``
     - 0 or more, not with a window; keyword only
     - The summing node's time constant. 0: it follows at once.
   * - ``summer_poles``
     - —
     - ``1``
     - 1 or 2; keyword only
     - One pole, or two coincident poles of ``summer_tau_ui`` each.
   * - ``summer_window_ui``
     - UI
     - ``0.0``
     - 0 to 1; keyword only
     - An integrating summer's window, ending at the sampling instant. 0: not integrating.
   * - ``unrolled``
     - —
     - ``False``
     - keyword only
     - A loop-unrolled first tap: a comparator set per level, tap 1 exact.
   * - ``mux_delay_ui``
     - UI
     - ``None``
     - with ``unrolled``; tap 2 inside 2 UI; keyword only
     - The multiplexer's delay before tap 2. None: tap 2 retimed by the next edge.
   * - ``unrolled_edges``
     - —
     - ``'physical'``
     - ``"physical"`` or ``"speculative"`` (with ``unrolled``); keyword only
     - What an unrolled tap 1 leaves at the edge samplers: ``"physical"``, its ISI (no comparator of the unrolled
       set samples the edges, so tap 1 is not fed back there); ``"speculative"``, edge comparators of their own, one per level, tap 1
       taken out as at the data sample.
   * - ``tap_bits``
     - —
     - ``None``
     - with ``tap_full_scale``; one, or one per tap; keyword only
     - The tap DAC's bits. None: the taps as asked.
   * - ``tap_full_scale``
     - —
     - ``None``
     - above 0, with ``tap_bits``; one, or one per tap; keyword only
     - The tap DAC's full scale, in the taps' unit.
   * - ``tap_coding``
     - —
     - ``'sign-magnitude'``
     - ``"sign-magnitude"``, ``"twos-complement"``, ``"unsigned"``; keyword only
     - The tap DAC's coding.
   * - ``summer_noise_rms_v``
     - V
     - ``0.0``
     - 0 or more; keyword only
     - The summer's own noise at the slicer, one draw per UI at the data sample and another at the edge sample.
   * - ``summer_range_v``
     - V
     - ``None``
     - above 0; keyword only
     - The summer's linear range: data and edges clipped to plus or minus this. The time domain alone reads it.
   * - ``tap_mask``
     - —
     - derived
     - —
     - As :doc:`DecisionFeedback <decision_feedback>`'s.
   * - ``timing``
     - —
     - derived
     - —
     - The feedback's timing, a :class:`~linkelf.core.signal.ams.analog_dfe.FeedbackTiming`.
   * - ``shares``
     - —
     - derived
     - —
     - Each tap's share at the post-cursors, at the data sample (rows the post-cursors, columns the taps).
   * - ``edge_shares``
     - —
     - derived
     - —
     - The same at the edge sample, half a UI before.
   * - ``dac``
     - —
     - derived
     - —
     - The tap DAC (:class:`~linkelf.core.signal.ams.tap_dac.TapDac`), None with none.

Noise
-----

The summer's noise, ``summer_noise_rms_v``, is declared on a stage of its own ahead of the decision
(:meth:`summer_noise_source`: white to :math:`f_b/2`, of variance ``summer_noise_rms_v ** 2``). The block's own code draws it: one
draw per UI at the data sample and an independent one at the edge sample. The walk weighs it at the slicer.

Engine views
------------

**Time-domain engine (process view).** As :doc:`DecisionFeedback <decision_feedback>`'s at the ``"ideal"`` level, to the bit. At
the ``"system"`` level the block runs the summer's own decision
(:func:`~linkelf.core.signal.ams.analog_dfe.summer_decide`). The engine gives it the sampler's step:

- ``SettingUpdate("timing", offsets, first_ui)``, the clock's offsets, where the sampler moves;
- ``SettingUpdate("edges", values, first_ui)``, the edge samples, negated where the receiver corrects the polarity.

From the offsets the feedback runs per UI from the jittered edges. From the edge samples the block gives
``observables["edges"]``: the sampler's edges less the feedback read at the edge instant, with the summer's noise and range. Each
edge comes once the decision before it is made. A :doc:`ClockRecovery <clock_recovery>` on this sampler reads its edges from this
block, as the edge samplers sit on the summer. With nothing fed back (no taps) they are the sampler's to the bit. With an unrolled
tap 1, the edge samplers see tap 1's ISI by default (``unrolled_edges="physical"``, tap 1's column of
``edge_shares`` is 0, the data path unchanged); ``"speculative"`` gives them comparators of their own, tap 1 taken out as at the
data sample. At the system level
the block reads its sampler, so it sits right after it on the through path, and anything else is refused.

**Statistical engine, on a link (the walk).** It cancels ``cancels()`` times the outer level at the post-cursors: the shares times
the tap DAC's taps (the DSP DFE's taps at the ideal level, to the bit). It adds :meth:`jitter_var_v2` at the slicer for the sampler's
random jitter, and says that it leaves out the sampler's other jitter. It refuses the summer's range (not linear), a
bang-bang clock recovery that reads the summer's edges, and any placement other than right after the sampler. A tap past the DAC's
range is said in both engines.

**Statistical engine, on a sheet.** At its defaults the block is read as the DFE it is. At the system level the sheet's run refuses
its own settings by name, since the time domain alone reads them.

**Linear view.** A through, as :doc:`DecisionFeedback <decision_feedback>`'s. There is none with a range or comparators.

**Two-port view.** None.

.. list-table::
   :header-rows: 1
   :widths: 22 30 24 24

   * - Setting
     - ``process``
     - ``linear()``
     - Statistical engine
   * - ``feedback_delay_ui``, ``summer_tau_ui``, ``summer_poles``, ``summer_window_ui``
     - The shares, and the feedback per UI under jitter.
     - No effect.
     - On a link, the post-cursors cancelled, and the jitter's variance. On a sheet, refused.
   * - ``unrolled``, ``mux_delay_ui``, ``unrolled_edges``
     - Tap 1 exact, a comparator set per level; tap 2's launch; tap 1 at the edge samples.
     - No effect.
     - On a link, as the shares say. On a sheet, refused.
   * - ``tap_bits``, ``tap_full_scale``, ``tap_coding``
     - The taps applied.
     - No effect.
     - On a link, the taps applied. On a sheet, refused.
   * - ``summer_noise_rms_v``
     - Drawn per UI, data and edge.
     - No effect.
     - On a link, at the slicer. On a sheet, refused.
   * - ``summer_range_v``
     - Data and edges clipped.
     - No linear view.
     - Refused: run the link in the time domain.

Loop and modes
--------------

Driven by :doc:`EqualizerAdaptation <equalizer_adaptation>`, in its fixed mode, through ``link.add_route("adapt", "dfe", "taps",
latency_ui)``. The solve is on the hardware's basis by default: :meth:`tap_basis` is the shares, so the taps it finds
make up the settling. ``solve_on="ideal"`` solves as for the DSP DFE. On a feedback that is not the identity, a held or constrained tap
is refused. A Live loop (``taps_input``) is not built at the system level. A
:doc:`ClockRecovery <clock_recovery>` reads its decisions and, with an edge sampler, its edges. Bypassed, it is the plain slicer.

Relation to the standard
------------------------

The DFE of 93A.1.6 at its ideal level, as :doc:`DecisionFeedback <decision_feedback>`. The standard states no summer, latch or tap
DAC: the system level is this block's, from the literature cited in its equations.

Validation
----------

The block alone, newer than the saved run:

  - 4.98 %, 19.9 %, the integrator's weight and the make-up of 1.05;
  - the ideal feedback as the identity to the bit;
  - the launch rules and their refusals;
  - the per-UI taps with no jitter as the shares, a constant phase cancelling;
  - the jitter's variance against a Monte Carlo of the per-UI taps (within 4 %);
  - the summer's decision equal to the DSP DFE's and to the comparators' to the bit;
  - its error propagation against the Markov chain of UCB/EECS-2016-178 (App. C, Fig. C.3, p. 114: 7.03, 7.07 and 7.13 at 1e-12).

  - the slicer's input and the edges against the closed form to 1e-15;
  - the summer's noise in both engines;
  - its defaults as the DSP DFE to the bit in both engines, open and closed loop;
  - each setting recomputed;
  - the cancellation the same in both engines;
  - the feedback's move under 0.005 UI of jitter within 5 % between them;
  - the refusals and warnings;
  - the fixed solve on its basis, and a clock recovery on its edges locking.

Not modelled
------------

- No circuit: no summer, latch, tap DAC or multiplexer circuit; the contract's ``"circuit"`` level is a slot.
- No soft feedback: the latch's output below the feedback pair's clipping is not modelled (UCB/EECS-2016-178, pp. 56 to 64).
- No Live loop at the system level.
- In the walk, the feedback's move under jitter other than the sampler's random jitter, and the edges a bang-bang clock recovery reads
  on the summer.
- A per-UI analog FFE between the sampler and this block (Part 3's analog Rx FFE) is not yet placed: the block reads the sampler's
  edges directly.

Example
-------

A tap whose feedback settles in three time constants, its settled share and residue, and the tap a solve makes up:

>>> import numpy as np
>>> from linkelf.blocks import AnalogDfe
>>> from linkelf.core.types import TimeBase
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
>>> d = AnalogDfe("dfe", np.array([-0.2, 0.2]), tb, taps=(0.4,), feedback_delay_ui=0.25, summer_tau_ui=0.25)
>>> round(float(d.shares[0, 0]), 4), round(float(d.shares[1:, 0].sum()), 4), round(1 / float(d.shares[0, 0]), 3)
(0.9502, 0.0498, 1.052)
>>> d.equalizer_level, AnalogDfe("dfe", np.array([-0.2, 0.2]), tb, taps=(0.4,)).equalizer_level
('system', 'ideal')

A loop-unrolled first tap is exact, and a 4-bit tap DAC rounds the taps:

>>> u = AnalogDfe("dfe", np.array([-0.2, 0.2]), tb, taps=(0.43, 0.07), feedback_delay_ui=0.3, summer_tau_ui=0.25, unrolled=True,
...               tap_bits=4, tap_full_scale=0.7)
>>> float(u.shares[0, 0]), [round(float(t), 3) for t in u.realized_taps()]
(1.0, [0.4, 0.1])
