MlseDetector
============

:class:`~linkelf.blocks.receiver.MlseDetector` is in ``linkelf.blocks.receiver``.

What it models
--------------

A maximum-likelihood sequence detector (Viterbi) on the Rx FFE output, in place of the DFE, at the end of the through path. It
is the detector that the MLSD reference receiver of the draft Annex 178A models.

Model and equations
-------------------

The target is :math:`1 + b_1 D + \dots` (``taps``). The reference receiver's is :math:`1 + b_1 D`. The input is taken as

.. math::

   z_k = h_0 (a_k + b_1 a_{k-1}) + n_k,

and the detector chooses the symbol sequence with the smallest Euclidean distance to z, with no noise whitening
(:func:`~linkelf.core.signal.dsp.viterbi.viterbi_new`, :func:`~linkelf.core.signal.dsp.viterbi.viterbi_chunk`). K taps give :math:`L^K` states.
The symbol of UI k is decided once UI k + ``depth`` has been seen, by tracing back from the best state then.

This is the detector of the MLSD reference receiver of IEEE P802.3dj D3.3 178A.1.10 (a draft), Figure 178A-11: the feed-forward
filter's output into a maximum likelihood sequence detector in place of the DFE, the receiver's coefficients solved with one feedback
tap, :math:`b_{lim}(1)`, the target's :math:`b_1`. Equations (178A-49) to (178A-56) give its figure (read against the draft's text).

Knobs
-----

.. block-knobs: MlseDetector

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
     - The levels at its input, :math:`h_0` ``pam_levels(n)``.
   * - ``timebase``
     - —
     - required
     - :class:`~linkelf.core.types.TimeBase`
     - The engine grid.
   * - ``taps``
     - —
     - ``(0.5,)``
     - at least one tap; at most 4096 states
     - Post-cursor taps relative to the cursor.
   * - ``depth``
     - UI
     - ``64``
     - at least 1
     - Decision delay.
   * - ``noise``
     - —
     - ``()``
     - voltage sources
     - Passed to the linear view. No engine takes it: a time-domain run does not draw it and a statistical run does not weigh
       it, and each raises a :class:`~linkelf.blocks.noise.BlockNoiseNotTakenWarning` and says so in its result's warnings.

Noise
-----

It declares none and adds none. It takes the noise as it comes: there is no whitening, so coloured noise at its input costs what
the distance metric makes of it.

Engine views
------------

**Time-domain engine (process view).** A ``"samples"`` chunk in. Output: its input, unchanged. Observable ``"symbols"``: the
decisions, which lag the input by ``depth`` UI and start at ``out.start``. The engine aligns them with the transmitted symbols. The
last ``depth`` UIs of a run stay undecided, because the block does not call
:func:`~linkelf.core.signal.dsp.viterbi.viterbi_flush`.

**Statistical engine, on a sheet.** The sheet's search does not read this block: with ``OP.MLSE`` it models the detector by its
error events (:func:`~linkelf.engines.statistical.report.mlse_gain`): a gain in margin over the DFE from the dominant alternating events
(:func:`~linkelf.core.analysis.mlse.mlse_detector_error_ratio`), with :math:`b_1` from the solved taps. A walk of the sheet's
reference link at the search's choice with this block in the DFE's place, its target the DFE's tap at the DFE's levels, equals the
sheet's run to the bit; a walk given a sheet's parameters that
set no MLSE refuses it. :func:`~linkelf.system.lower.lower` still refuses a link that holds it (the sheet's reference link holds a DFE).

**Statistical engine, on a link**. A walk reads it as the MLSD reference receiver of 178A.1.10
(:func:`~linkelf.engines.statistical.walk.walk`): COM_DFE is that of a one-tap DFE in its place, cancelling ``taps[0]`` times
``levels_v[-1]`` of the first post-cursor, and the figure adds the modification of Equation (178A-49), floored at COM_DFE, from the
sequence's error events; the result's ``mlse`` holds both and the detector error ratios. The events read the noise and residual ISI
spectra at the Rx FFE's output (178A.1.10.3), so the walk takes ``placement="physical"`` and refuses the slicer's definitions. A walk of
the link alone takes Delta COM_an as the text does when none is given, the minimum COM limit (its ``pass_threshold_db``), and the
added noise and the gain the text's way (Annex 178A's switches ``mlse_added_gaussian_noise`` and ``mlse_whatever_der``). Refused: a
target of other than one tap, a level table, and a tap at the walked instant outside 0 to 1. On a link that is not linear the
statistical engine refuses the link, and the time domain runs the detector.

**An inverting link**. The target's tap is ``taps[0]`` times ``levels_v[-1]`` over the walked cursor. On a
link whose cursor is negative the receiver corrects the polarity in every engine, reading it at this block's input against its levels
(:doc:`DecisionFeedback <decision_feedback>` says how each engine reads it): the walk's figure is the link's (it refused the target's
tap, negative while the levels rose), and the time domain's decisions are the link's (they were every symbol mirrored). Given falling
levels, which the walk takes and the time domain refuses, the walk's figure is the link's too.

**Linear view.** A through (h = 1). Its note says sequence detection is not a frequency response. No engine calls it today; tests
do.

**Two-port view.** None.

.. list-table::
   :header-rows: 1
   :widths: 22 30 24 24

   * - Setting
     - ``process``
     - ``linear()``
     - Statistical engine
   * - ``levels_v``
     - The trellis's levels.
     - No effect.
     - A walk: ``levels_v[-1]`` times the tap is what the one-tap DFE cancels; A_s from the pulse. A sheet's search: ignored.
   * - ``taps``
     - The target.
     - No effect.
     - A walk: :math:`b_1`, one tap. A sheet's search: ignored, it uses ``blim(1)``.
   * - ``depth``
     - Decision delay.
     - No effect.
     - Not in the figure. A clock recovery on the block takes it, with the Rx FFE's cursor, as its decisions' delay from the wiring
       (``decision_delay_ui``), which the walk's loop model reads.

Loop and modes
--------------

No loop drives it. Its taps are given. Loops that read it:

- :doc:`ClockRecovery <clock_recovery>`: the engine hands the loop each decision with its own input at the UI the
  decision is made, ``depth`` UI later, and the input less the target's post-cursors times the decisions before it
  (:func:`~linkelf.core.signal.dsp.cdr.mlse_observer_chunk`), so the Mueller-Muller detector reads the target's error as it reads a
  DFE's slicer input and locks where the DFE receiver's loop does. The loop's decisions' delay, ``depth`` plus the Rx FFE's cursor,
  is taken from the wiring (``decision_delay_ui`` None, the default; every engine refuses another value given, naming it). Far from lock the detector's decisions fail sooner than a DFE's (its
  target is fixed for the lock point): on the validation's 106.25 GBd link the loop's decision-directed S-curve pulls in from up to
  about 0.22 UI late against the DFE's 0.45 UI, and a loop started 0.25 UI late holds a false lock with errors.
  Start it near its lock, from
  :func:`~linkelf.engines.timedomain.s_curve.measure_s_curve`, or give it a training schedule (``train_ui``): while it
  trains the engine hands it the transmitted symbols in place of the decisions, in the target's error too, and from 0.25 UI late it
  then locks with no error. The jitter tolerance builder's reference
  receiver takes this detector by default where the COM table sets MLSE, Clauses 178 and 179 (Annex 178A.1.10 lets a
  reference receiver use it in place of the DFE), and ``detector="dfe"`` there builds the DFE receiver
  (:func:`~linkelf.system.rx_jitter_tolerance.reference_receiver`). The builder starts the loop at its lock at every case, at the
  sinusoid's offset when a case's sinusoid starts off its zero (:func:`~linkelf.system.rx_jitter_tolerance.jitter_tolerance_link`).
- A Live :doc:`EqualizerAdaptation <equalizer_adaptation>` observes a :doc:`DecisionFeedback <decision_feedback>` only. Off and Fixed
  with given taps read nothing but the levels, so they accept this block.
- :doc:`CtleAdaptation <ctle_adaptation>` Live needs a :doc:`DecisionFeedback <decision_feedback>`.

Relation to the standard
------------------------

The MLSD reference receiver of the draft Annex 178A, sheet option ``MLSE``. Its error-event model
(:func:`~linkelf.core.analysis.mlse.mlse_detector_error_ratio`) sums the alternating error events only, each weighted by
:math:`((L-1)/L)^{j-1}`. The block sums nothing: it runs the detector, on every event.

Validation
----------

Unit tests:

- 13 tests: the Viterbi detector.
- 1 test: the error-event model.
- 8 tests: an ADC and an MLSE detector in a run.
- Tests: a clock recovery loop on its decisions; the walk of a link
  that holds it.
- 60 tests: chunk-size independence.

Saved results:

- 37 of 37 cases. PAM4 through :math:`1 + b_1 D`, :math:`b_1` 0.3, 0.6 and 0.85,
  white and coloured noise, 2^20 UI per point. Counted DER over the error-event model: 0.72 to 1.03, within 30 % at every point. Decisions in
  chunks of 777 UI equal one chunk.
- physical mode, on the 3 MLSE cases (``cr_25dB``, ``kr_28dB``, ``kr_28dB_pkgB``), counted
  ``der_mlse`` against the error-event model with the same inputs: 1.04e-3 against 1.37e-3, 9.98e-4 against 1.36e-3, 5.43e-4 against 6.26e-4.

Not modelled
------------

Noise whitening, a target that adapts, a slicer reference that adapts, and the end of a run (the last ``depth`` UIs). In the walk:
a target of more than one tap, a level table, a decision delay in the figure (178A.1.10's detector has none), and a link that is
not linear (the time domain's). A clock recovery on tentative decisions (a low-latency slicer beside the detector).

Example
-------

>>> import numpy as np
>>> from linkelf.core.operators.distributions import pam_levels
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import MlseDetector
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
>>> rng = np.random.default_rng(1)
>>> sent = rng.integers(0, 4, 400)
>>> a = pam_levels(4)[sent]
>>> z = a + 0.6 * np.r_[0.0, a[:-1]]
>>> mlse = MlseDetector("mlse", pam_levels(4), tb, taps=(0.6,), depth=12)
>>> r = mlse.process(Chunk(z, 0, tb, "samples", "V"), mlse.init_state(tb, None))
>>> got = r.observables["symbols"]
>>> got.size, bool(np.array_equal(got, sent[: got.size]))
(388, True)

Gallery: :ref:`sphx_glr_auto_examples_td_plot_mlse_viterbi.py` and, in closed loop,
:ref:`sphx_glr_auto_examples_td_plot_mlse_cdr.py`.
