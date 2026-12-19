EqualizerAdaptation
===================

:class:`~linkelf.engines.adapters.EqualizerAdaptation` is in ``linkelf.engines.adapters``. It is an adapter of the link, not a block
(:class:`~linkelf.engines.adapters.Adapter`), and it drives a :doc:`SymbolFFE <symbol_ffe>`, a
:doc:`DecisionFeedback <decision_feedback>`, or both.

What it models
--------------

FFE and DFE adaptation, off the through path. The FFE and DFE only hold their
taps and take updates. This observes the slicer and the input of the first block it drives, decides, and sends taps through
routes. One loop has one latency.

Model and equations
-------------------

Every ``update_ui`` = U UI, at absolute symbol indices :math:`nU`, ``rule`` decides new taps, which apply from UI :math:`nU + L`,
L = ``latency_ui``. So the taps at a symbol depend on its absolute index and not on how the run is cut into chunks. The three rules
(:func:`~linkelf.core.signal.dsp.adapt.tap_loop_new`):

- ``"fit"``, the behavioural default. A least-squares fit of the pulse from the last ``fit_ui`` UIs
  (:func:`~linkelf.core.signal.dsp.adapt.linear_fit_pulse`), then the solve below.
- ``"lms"``. The mean direction of the interval moves the taps, clipped to their limits
  (:func:`~linkelf.core.signal.dsp.adapt.lms_update`). With e the target minus the output and r a tap's regressor,

  .. math::

     c \leftarrow c + \mu \, \overline{e \, r} \ \ (\text{"plain"}), \qquad
     c \leftarrow c + \mu \, \overline{\mathrm{sign}(e) \, \mathrm{sign}(r)} \ \ (\text{"sign"}).

- ``"oracle"``. The exact pulse ``pulse_v`` at the sampling phase now, then the solve, an upper bound.

**The solve** (:func:`~linkelf.core.signal.dsp.adapt.solve_taps`). The DFE taps are the post-cursors left after the FFE, relative to the
slicer's level. The FFE is the MMSE solution for white noise at its input, with the cursor at the output exactly on the slicer's
outer level.

**The solve on the hardware**. It drives any block of the equalizer contract
(:class:`~linkelf.blocks.equalizer.TapEqualizer`) by its role, an Rx FFE and a DFE; a Tx FFE's taps come from its design's solve,
so a route to one is refused. Fixed by solve, with ``solve_on="hardware"`` (the default), solves the same MMSE on what each tap of
the blocks it drives does at the decision, their bases (:meth:`~linkelf.blocks.equalizer.TapEqualizer.tap_basis`,
:mod:`~linkelf.core.signal.dsp.basis`), as a hardware loop converges on what its hardware does; ``"ideal"`` solves on the ideal
FIR and feedback. The DSP blocks have the ideal basis, on which the solve is the solve as it was, to the bit; an
:doc:`AnalogFfe <analog_ffe>` in the continuous-time path before the sampler has its delay line's, and its
``"carried"`` noise is the noise at its input: the link's with it taken out, over as many UI lags as its basis's noise rows reach. The
blocks take the taps asked and apply those their hardware realizes (:meth:`~linkelf.blocks.equalizer.TapEqualizer.realized_taps`).
Live loops read no basis.

**Tap limits in the solve**. The solve is a plain MMSE, a receiver's own algorithm. The taps are then checked against
the limits, ``ffe_limits`` and ``dfe_limits`` and the profile's (:func:`~linkelf.profiles.design.tap_limits_from_profile`), any
violation is reported and the taps stay as solved, so the result is visible. ``solve_limits="constrained"`` puts the limits inside
the solve instead, the ``"constrained"`` method of :func:`~linkelf.core.signal.dsp.taps.mmse_ffe_dfe`, an option. A tap held at a value
(``lo == hi``, or an anchor) needs neither: it is a smaller linear solve, :func:`~linkelf.core.signal.dsp.taps.mmse_held_taps`. This is the
adaptation loop's solve only: Annex 178A's sequential procedure stays where it is. LMS keeps the block's
limits by itself, as a tap's range.

The check covers each tap's own limit, a floating tap's magnitude limit ``bmaxg`` among them. It does not cover the limit on the
root-sum-of-squares of the floating taps' tail (802.3ck 93A.1.6.1), which holds on a group of taps.

**Floating banks**. The blocks hold the positions, and this block reads them as ``ffe_mask`` and ``dfe_mask``. In every
mode and rule the taps outside the fixed part and the banks stay exactly zero, whatever a limit says, and no rule moves a bank: it solves
the taps at given positions (the solve on the taps of the mask alone) or steps them. What the loop sends is the flat line. A ``"fit"`` with
a bank has a longer window by default, so that it sees what an FFE bank is there for, and it is refused below
``fit_ui`` = 2 N_p - 1: a fit that could not run would hold the first taps for the whole run.

**Anchor.** ``anchor_taps`` hold FFE taps at the value they have at ``anchor_ui``, while the others float. The tap before the
cursor gives a Mueller-Mueller CDR a lock point: the solved taps leave a pre-cursor of one sign at every phase, so with every tap
floating the detector has no zero left. So the engine anchors that tap by default with a Mueller-Mueller CDR and a Live FFE,
and the other taps keep tracking. ``anchor_taps=None``, the default, asks for this; a tuple says which taps, and
``()`` declines. Which tap is a fixed index in the profile, ``ffe_anchor_tap``, counted from the cursor: -1 by default, None for
none (:func:`~linkelf.profiles.design.ffe_anchor_from_profile`). A criterion for it belongs to the optimization
engine later. A bang-bang CDR and frozen adaptation take no anchor. From cursor-only taps with ``anchor_ui=0`` the tap holds at
0, and the phase settles where timing alone nulls the pre-cursor, -0.31 UI on the validation channel, at 1.13 times the minimum error;
an anchor taken after the fits have settled, at UI 120,000, gives -0.05 UI and 0.70 times it. ``anchor_ui`` stays the caller's.

**Start-up from a closed eye**. ``"fit"`` stays the default rule, and it has a limit. It works from the decisions, so
wrong decisions hide the ISI it has to find. The test channel's impulse response is n\ :sup:`2` exp(-n / tau), at 16 samples per UI,
PAM4 at 26.5625 GBd, 5 FFE and 2 DFE taps, from cursor-only taps:

.. list-table::
   :header-rows: 1
   :widths: 30 25 25 20

   * - tau
     - Fits on decisions
     - Fits on known symbols
     - SER on decisions
   * - 6 samples (0.375 UI)
     - 4
     - 2
     - 0
   * - 9 samples (0.56 UI)
     - 10
     - 2
     - 3.7e-5
   * - 12 samples (0.75 UI)
     - fails
     - 1
     - 0.5

With the DFE alone from zero taps the fit stalls at 15 % of the solved tap, where LMS reaches 99.7 %. No schedule moves a run from one
rule to another. On such a link start from taps that open the eye, run ``"lms"``, or give ``error="known"``. Known symbols in a
receiver need Tx training, which is not modelled.

The 802.3 linear-fit procedure for transmitter measurement is not available to check against, so the fit is checked against known
answers and not against that text.

Knobs
-----

.. block-knobs: EqualizerAdaptation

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
     - Its name, unique among the link's blocks and adapters.
   * - ``timebase``
     - —
     - required
     - :class:`~linkelf.core.types.TimeBase`
     - The engine grid.
   * - ``mode``
     - —
     - ``'off'``
     - ``"off"``, ``"fixed"``, ``"live"``
     - How the taps are decided.
   * - ``rule``
     - —
     - ``'fit'``
     - ``"fit"``, ``"lms"``, ``"oracle"``
     - Live's update rule.
   * - ``lms_rule``
     - —
     - ``'plain'``
     - ``"plain"``, ``"sign"``
     - Plain by default; sign-sign is the hardware form.
   * - ``mu_ffe``
     - —
     - ``0.0``
     - not negative; a step is needed for Live LMS
     - ``"lms"``: FFE step size per update.
   * - ``mu_dfe``
     - —
     - ``None``
     - not negative
     - ``"lms"``: DFE step size. None: ``mu_ffe``.
   * - ``update_ui``
     - UI
     - ``64``
     - at least 1
     - Update interval U.
   * - ``latency_ui``
     - UI
     - ``1``
     - positive; equal to each route's
     - Declared latency L.
   * - ``ffe_limits``
     - —
     - ``None``
     - ``(lo, hi)``, scalars or per tap
     - Limits on the FFE taps. ``lo == hi`` pins a tap. LMS stays inside them; a solve is checked against them.
   * - ``dfe_limits``
     - —
     - ``None``
     - ``(lo, hi)``, scalars or per tap
     - Limits on the DFE taps, the same way.
   * - ``solve_limits``
     - —
     - ``'check'``
     - ``"check"``, ``"constrained"``
     - What the limits do in a solve: a plain MMSE and a check, or inside the solve.
   * - ``start_ui``
     - UI
     - ``0``
     - symbol index
     - A mode schedule: the taps hold until this index.
   * - ``freeze_ui``
     - UI
     - ``None``
     - symbol index
     - A mode schedule: from this index, Fixed at the taps reached.
   * - ``anchor_taps``
     - —
     - ``None``
     - FFE tap indices; ``()``: none
     - FFE taps held at their value at ``anchor_ui``. None: the tap before the cursor with a Mueller-Mueller CDR.
   * - ``anchor_ui``
     - UI
     - ``0``
     - symbol index
     - When the anchored value is read.
   * - ``error``
     - —
     - ``'decisions'``
     - ``"decisions"``, ``"known"``
     - Where the target comes from. What the DFE feeds back is its own ``feedback``.
   * - ``known_delay_ui``
     - UI
     - ``None``
     - not negative
     - The transmitted symbol of slicer UI k is symbol k - this. None: the cursors of the Rx FFEs before the slicer that are not
       bypassed.
   * - ``fit_ui``
     - UI
     - ``None``
     - positive
     - ``"fit"``: UIs per fit. None: ``update_ui``.
   * - ``fit_np``
     - UI
     - ``None``
     - above ``fit_dp``
     - ``"fit"``: N_p. None: D_p + 1 + the cursor + the DFE's taps + 4.
   * - ``fit_dp``
     - UI
     - ``None``
     - not negative
     - ``"fit"``: D_p. None: 2 + the FFE's taps after its cursor.
   * - ``pulse_v``
     - V
     - ``None``
     - waveform grid
     - The pulse at the sampler's input, for ``"oracle"`` and Fixed by solve. It does not follow a Live VGA or CTLE.
   * - ``noise_var_v2``
     - V²
     - ``None``
     - required for ``"oracle"`` and Fixed by solve
     - Noise at the FFE's input for the solve. None for a fit: its own error.
   * - ``noise_autocorr_v2``
     - V²
     - ``None``
     - UI lags 0, 1, ..., at least one per FFE tap, or ``"carried"``
     - Fixed by solve: the noise at the FFE's input, in place of ``noise_var_v2``. ``"carried"``: :func:`~linkelf.blocks.paths.noise_autocorrelation` of the link (for an FFE before the sampler, of the link with it taken out).
   * - ``solve_on``
     - —
     - ``'hardware'``
     - ``"hardware"``, ``"ideal"``
     - Fixed by solve: on the driven blocks' bases, or on the ideal FIR and feedback.
   * - ``ffe_basis``
     - —
     - ``None``
     - set by ``bind``
     - The driven FFE's basis for Fixed by solve on the hardware; None, the ideal basis.
   * - ``dfe_basis``
     - —
     - ``None``
     - set by ``bind``
     - The driven DFE's basis, the same way.
   * - ``ffe_taps``
     - —
     - ``None``
     - one per tap
     - Fixed: the taps given.
   * - ``dfe_taps``
     - —
     - ``None``
     - one per tap
     - Fixed: the taps given.
   * - ``observe``
     - —
     - ``None``
     - a :class:`~linkelf.blocks.receiver.DecisionFeedback` on the through path for Live and a solve
     - The slicer. None: the last block of the through path.
   * - ``ffe0``
     - —
     - ``()``
     - bound by the engine
     - First taps of the FFE it drives.
   * - ``dfe0``
     - —
     - ``()``
     - bound by the engine
     - First taps of the DFE it drives.
   * - ``levels_v``
     - V
     - ``None``
     - bound by the engine
     - The slicer's levels.
   * - ``cursor``
     - UI
     - ``0``
     - bound by the engine
     - The FFE's cursor.
   * - ``phase_samples``
     - samples
     - ``0.0``
     - bound by the engine
     - The sampler's phase.
   * - ``interp``
     - —
     - ``'cubic'``
     - bound by the engine
     - The sampler's interpolation.
   * - ``moving_phase``
     - —
     - ``False``
     - bound by the engine
     - The oracle follows the sampler's offsets.
   * - ``compliance``
     - —
     - ``None``
     - bound by the engine
     - The profile's tap limits, which every update is checked against.
   * - ``ffe_mask``
     - —
     - ``None``
     - bound by the engine
     - Which taps of the FFE may move: its ``tap_mask``.
   * - ``dfe_mask``
     - —
     - ``None``
     - bound by the engine
     - Which taps of the DFE may move: its ``tap_mask``.

Noise
-----

It declares none and adds none. It reads noise through the error. Fixed by solve and the oracle need ``noise_var_v2``, because without
noise the solve can put the cursor on any symbol. A fit takes its own error as the noise.

Engine views
------------

**Time-domain engine** (``step``). Input: a ``"samples"`` chunk, the slicer input, with the settings
``SettingUpdate("symbols", decisions, apply_at_symbol=start)`` and as needed ``"input"`` (the first driven block's input), ``"known"``
(transmitted symbols), ``"fed"`` (what a data-aided DFE fed back) and ``"timing"`` (the sampler's offsets; their mean over an update's
interval is the oracle's phase). Output: a
``"samples"`` chunk of shape (n_ffe + n_dfe, n), the taps of the UIs the loop has now decided, one column per UI. Observable
``"updates"``: rows ``(ui, mse, *ffe, *dfe)``, kept in ``values["loops"]``.

**Statistical engine, on a sheet.** A sheet's link reaches the engine as the sheet's setup, which :func:`~linkelf.system.lower.lower`
makes from the link's blocks, and an adapter is not one: it is left out, with no refusal, in any mode, and
:func:`~linkelf.system.run.run_system` says so in the run's warnings, naming what sets the taps instead. Nothing there
has feedback. The sheet's search solves the Rx FFE's and the DFE's taps once per candidate (``engines/statistical/search.py``,
``candidate.py``), and :func:`~linkelf.system.run.run_system` gives the taps it chose as the blocks' (``result.settings``), with a
warning naming a block that held other taps. The kernel of the solve is the same, :func:`~linkelf.core.signal.dsp.taps.mmse_ffe_dfe`,
with Annex 178A's sequential limits by default where this block uses ``"constrained"``. A Live loop's blocks take their taps as an
input (``taps_input=True``), which :func:`~linkelf.system.lower.lower` refuses, naming the block: only a time-domain run reads it.

**Statistical engine, on a link.** A walk reads no adapter. It takes the taps the blocks hold, and when the adapter is Fixed or Live says so
in its warnings. A Fixed solve here can take the noise of that run: ``noise_autocorr_v2="carried"``.

**Between runs.** :func:`~linkelf.system.adapt.between_runs` steps it once per run, on what the run kept of the same probes, and sets what
it decides on the blocks. The whole run is one update interval, and its state carries over.

**Linear view.** None, since it is not on the signal path.

.. list-table::
   :header-rows: 1
   :widths: 30 40 30

   * - Setting
     - ``step``
     - Statistical engine
   * - ``mode``, ``ffe_taps``, ``dfe_taps``
     - Settled before the run, unless Live.
     - Left out, on a sheet and on a link: a sheet's search solves its own, a walk takes the taps the blocks hold.
   * - ``rule``, ``lms_rule``, ``mu_ffe``, ``mu_dfe``, ``fit_ui``, ``fit_np``, ``fit_dp``
     - The update.
     - Left out, on a sheet and on a link: no counterpart.
   * - ``ffe_limits``, ``dfe_limits``, ``solve_limits``
     - Limits on the taps, and what they do in a solve.
     - Left out: a sheet's search reads the sheet's tap limits, and solves by the sequential clip.
   * - ``pulse_v``, ``noise_var_v2``, ``noise_autocorr_v2``, ``solve_on``, ``ffe_basis``, ``dfe_basis``
     - The solve.
     - Left out: a sheet's search computes the pulse and the noise.
   * - ``update_ui``, ``latency_ui``, ``start_ui``, ``freeze_ui``, ``anchor_taps``, ``anchor_ui``, ``error``, ``known_delay_ui``
     - Its schedule and its target.
     - Left out, on a sheet and on a link: no counterpart.

Loop and modes
--------------

Routes say what it drives: ``link.add_route("adapt", "ffe", "taps", latency_ui)`` and
``link.add_route("adapt", "dfe", "taps", latency_ui)``, with the adapter added by :meth:`~linkelf.blocks.link.Link.add_adapter`. Each target is one
:doc:`SymbolFFE <symbol_ffe>` or one :doc:`DecisionFeedback <decision_feedback>`.

- **Off**: the blocks keep the taps they were built with. The block does nothing.
- **Fixed**: decided once and held, with no feedback. Given for every block it drives, or all solved once from ``pulse_v`` at the
  sampler's fixed phase, with ``noise_var_v2``. FFE and DFE taps belong together, so a mix of the two is refused. It runs in either
  engine mode, and the result is in ``values["loops"]``.
- **Live**: closed-loop mode only. The blocks need ``taps_input=True`` and start from the taps they were built with. ``start_ui`` and
  ``freeze_ui`` are mode schedules.

An :doc:`MlseDetector <mlse_detector>` as the observed block is accepted only with Off, or Fixed with given taps: a Live loop and
a solve need a slicer. The FFE must come before the slicer, and a DFE it drives must be the one it observes.

With a live CDR: with the tap before the cursor floating a Mueller-Mueller CDR has no lock point and walks earlier, so the engine
anchors that tap by default. It warns only where the walk can still happen: a Live FFE, not frozen, whose tap before the cursor is
neither anchored nor pinned, as with ``anchor_taps=()``. An FFE with no tap before its cursor, or a gap there, has nothing to float. See
:doc:`ClockRecovery <clock_recovery>`.

Relation to the standard
------------------------

The standard defines no adaptation loop: the reference receiver's taps are solved once per candidate. Fixed by solve is the closest.
The parameters of that solve are on the :doc:`SymbolFFE <symbol_ffe>` and :doc:`DecisionFeedback <decision_feedback>` pages. The
reference receiver's two limit methods stay as they are. This block solves without limits and checks. The
profile's limits are the COM sheet's names: ``ffe_pre_tap1_max``, ``ffe_post_tap1_max``, ``ffe_tapn_max``, ``b_max(1)``, ``b_min(1)``,
``b_max(2..N_b)``, ``b_min(2..N_b)`` and ``bmaxg``.

Validation
----------

Unit tests:

- 79 tests: the pulse fit, LMS, the solve, the tap loop.
- 58 tests: Off and Fixed settled before the run and leaving the link as it was, Live from
  the same blocks, independence from the chunk size and the update interval, a live CDR and AGC.
- 60 tests: taps per UI under any cut of input and taps.

Saved results: 55 of 55 cases, on a small analytic channel at 26.5625 GBd.

- Plain LMS: settled error over the minimum 1.11, theory 1.066, limit 1.166. Sign-sign: 1.08 (limit 1.3). Pulse fit: error over the
  solve's, 1.0005. Oracle against the solve, 0 tap error.
- Decision-directed LMS from the solved taps: 0 symbol errors. A fit on decisions from a closed eye settles in 4 fits. A DFE alone from
  zero taps on decisions stalls, as expected, at 15 % of the solved tap.
- Chunk sizes 4096, 1000, 333 and 37, with a CDR and an AGC: largest difference of any loop's update 2.0e-12.
- Phase drift against a live Mueller-Mueller CDR, in UI per million UI: solved taps held 1.5e-4, with the default anchor LMS 5.5e-4,
  fit 3.9e-4, oracle 2.9e-4. Floating taps on a bang-bang CDR: 3.8e-3. Floating taps on a Mueller-Mueller CDR drift by the mechanism
  above, measured at 0.96 of its prediction. The engine warns in exactly the runs that can walk.
- Limits on the solve, at half the first DFE tap and half the tap before the cursor, on a fit: the check leaves the taps of the run
  with no limits to the last bit, at the minimum error, and names the two taps; the constrained option keeps its limits at 2.41 times
  the error. An anchored tap's smaller solve against the constrained solver at lo = hi: 3.1e-14 at most.
- AGC, CDR, equalizers, anchor, from -6 dB: 0 symbol errors after 200,000 UI, gain settled 0.12 dB from unity, settled error 0.81 of
  the best at that phase.

Not modelled
------------

From the docstring: everything a hardware loop adds beyond the update interval and the latency (tap quantization, accumulator width,
tap leakage). The loop's stability is the caller's: mu well below 2 / (the regressor's power times the number of taps). The interaction
with a live CDR is measured, not prevented.

From :mod:`linkelf.core.signal.dsp.adapt`: adapting the slicer's reference level (the levels are given), a Tx equalizer trained over the link, a
circular fit for a periodic pattern. From :func:`~linkelf.core.signal.dsp.adapt.solve_taps`: coloured noise at the FFE's input (taken as white)
and error propagation in the DFE.

Example
-------

Fixed with given taps runs in open-loop mode and leaves the result in ``values["loops"]``.

>>> import numpy as np
>>> from linkelf.core.operators.distributions import pam_levels
>>> from linkelf.core.types import Stimulus, TimeBase
>>> from linkelf.blocks import DecisionFeedback, Link, PamTransmitter, Sampler, SymbolFFE
>>> from linkelf.engines.adapters import EqualizerAdaptation
>>> from linkelf.engines.timedomain import TimeDomainEngine
>>> from linkelf.profiles.base import Parameter, Profile
>>> from linkelf.system import configure
>>> tb = TimeBase(ui_s=1 / 26.5625e9, samples_per_ui=8)
>>> link = Link.chain(PamTransmitter("tx", tb), Sampler("smp", tb, phase_samples=4.0),
...                   SymbolFFE("ffe", np.zeros(3), tb, cursor=1), DecisionFeedback("dfe", pam_levels(4), tb, taps=(0.0,)))
>>> link.adapters["adapt"] = EqualizerAdaptation("adapt", tb, mode="fixed", ffe_taps=(0.0, 1.0, 0.0), dfe_taps=(0.0,))
>>> _ = link.add_route("adapt", "ffe", "taps", 1).add_route("adapt", "dfe", "taps", 1)
>>> profile = Profile("pam4", "design", {"n_levels": Parameter("n_levels", 4)})
>>> r = TimeDomainEngine().run(configure(link, profile), Stimulus("random"), 3000, skip_ui=1000)
>>> r.values["loops"]["adapt"]["ffe_taps"].tolist(), r.values["errors"].symbol_errors
([0.0, 1.0, 0.0], 0)

Gallery: :ref:`sphx_glr_auto_examples_td_plot_adaptation.py`.
