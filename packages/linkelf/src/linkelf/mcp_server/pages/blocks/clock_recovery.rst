ClockRecovery
=============

:class:`~linkelf.blocks.clock.base.ClockRecovery` is in ``linkelf.blocks.clock``: the superclass of the clock recovery models
and the contract every engine reaches them through. Today's model is :doc:`DigitalCdr <digital_cdr>`. It is not
built directly: ``ClockRecovery(...)`` raises, naming ``DigitalCdr``.

What it models
--------------

Nothing of its own: it says what a clock recovery model gives the engines. A model drives a :doc:`Sampler <sampler>` through a
timing route and observes the decision block, as :doc:`DigitalCdr <digital_cdr>` says. No engine, analysis or system module reads a
model's own fields (its ``detector``, say) or imports a model, except the builders that make one,
so a new model, a mixed-signal loop or a PLL-based one, is added as a subclass with no
change to an engine.

Model and equations
-------------------

The contract, each a method or property of the model:

- ``phase_detector``: a :class:`~linkelf.blocks.clock.base.PhaseDetector`, the detector's kind (``"bb"`` or ``"mm"``), the
  transitions it uses and its edge comparator's offset, with ``edge_samples`` (whether the sampler must take edge samples),
  ``reads_slicer_input``, ``sign`` (a detector whose output is a sign, so its gain depends on the jitter at its edges) and
  ``output``, the detector itself on a chunk.
- ``loop_design(gain=None)``: the loop as a :class:`~linkelf.core.analysis.clock_path.LoopDesign`, its gains at a detector gain
  (``gain`` over ``design_gain()``), its update interval, latency, decisions' delay and interpolator; ``design_gain()`` is the
  detector gain the loop was designed for (a :doc:`DigitalCdr <digital_cdr>`'s ``pd_gain``).
- ``lock_model(f_baud_hz, gain=None)``: a :class:`~linkelf.blocks.clock.base.LockModel`, the loop's jitter transfer H and its error
  transfer 1 - H at that gain, with the model's own jitter terms (``clock_terms``, each a
  :class:`~linkelf.blocks.clock.base.JitterTerm` of one kind: random, per-phase, two-point, bounded, tone, static, spectrum).
- ``settling_ui(gain=None)``: how long the loop takes to lock from its model, five time constants of its slowest closed-loop pole
  (in UI) after its start; a time-domain run's default skip waits for it after the FIRs fill. It is the linear model's: a
  slew-limited pull-in from a large start can take longer, which the run's lock report finds and warns of.
- ``lock_report(updates, drift_ui=None, band_ui=None)``: a :class:`~linkelf.blocks.clock.base.LockReport` of a live run, whether it
  locked, when, and how many slips, read on the loop's tracking error: its phase less what the run's
  clocks make it follow, a frequency offset and a spread spectrum, and of a deliberate sinusoidal jitter the part the loop
  follows, each tone through the loop's jitter transfer at its lock read at its updates, the data's less the sampler's
  (``drift_ui``; the time domain's run gives it): a tone well inside the loop's bandwidth is taken out
  nearly whole, one well above it nearly not at all, so what the loop does not follow stays in the offset as it stays in the
  sampling instant. Every whole UI its lock point moves is a slip, however
  many in one event; its pull-in from the start to the first lock point the offset itself reaches is none (a start past the unstable point
  pulls in to the far one); the start's hold, the loop idle, is left out, and the smoothing window is the loop's own time
  constants, shrinking over the run's last half window so that a slip there shows whole; each slip is one UI past three
  quarters (1.6 UI is one); the lattice is where the run held, the circular mean of its offset; the lock is read after the last
  slip, at whatever point the run ends (a loop held half a UI from its start reads locked: the S-curve says whether that is the
  lock point). A band given is above 0 and below half a UI.
- ``edge_timing()``, ``slew_bound_ui_per_ui()``, ``frequency_range_ppm()``: whether the model hands the sampler a separate edge
  timing, an upper estimate of the largest frequency offset its loop takes from a step at its lock with no slip, its detector
  saturated meanwhile and the eye open to the unstable point (its lock-in range, which informs; the walk's notes take
  :data:`~linkelf.core.analysis.clock_path.SLEW_SAFE_SHARE` of it; the time domain slips from 0.85 of it: the proportional path's saturated step, a vote's :math:`1-(1-p_t)^U` of its outputs, and with an integral
  path what that path takes up before the phase lags half a UI, a register's range only as far as a step takes it; inf for a
  linear detector; with an integral path a tone's slope is no steady drift, and the bound says nothing of it), and the frequency
  range its integral register holds once there (inf with none).
- ``lock_model_omits()``: the settings its model at the lock leaves out, each named; the statistical walk warns of each
  (:class:`~linkelf.engines.statistical.walk.ClockModelWarning`).

A subclass must write ``init_state`` and ``forward``, ``phase_detector``, ``loop_design`` and ``design_gain``; the rest have
defaults it may override (``clock_terms`` none, ``slew_bound_ui_per_ui`` and ``frequency_range_ppm`` inf, ``lock_model_omits``
none, ``edge_timing`` False, and ``lock_model``, ``settling_ui`` and ``lock_report`` built from the three it writes).

Knobs
-----

None: the superclass has no fields. Each model's are on its page (:doc:`DigitalCdr <digital_cdr>`).

Noise
-----

None of its own. A model's own jitter terms are in ``clock_terms`` (a :doc:`DigitalCdr <digital_cdr>`'s clock path); the clocks'
are the sampler's and the transmitter's.

Engine views
------------

The views are the model's: a ``process`` view in the time domain, and in the statistical walk the lock point and the loop's
jitter transfer at the detector's own gain, read through the contract above (:doc:`DigitalCdr <digital_cdr>`'s Engine views). On a
sheet, :func:`~linkelf.system.lower.lower` refuses a clock recovery, naming it.

Loop and modes
--------------

A model is a loop block of its own, off the through path, wired by a route to a ``Sampler(timing_input=True)``; its modes are its
model's (:doc:`DigitalCdr <digital_cdr>`: Off, Fixed, Live, and its schedules).

Relation to the standard
------------------------

The standard defines no CDR (:doc:`DigitalCdr <digital_cdr>`'s section).

Validation
----------

- Tests: the scan for an engine, analysis, system or server module reading a model's
  ``detector`` or importing a model outside the builders; a model whose ``detector`` cannot be read runs the time domain, the
  S-curve and the walk equal to the bit.
- Tests: the lock report's known answers.
- the clock-recovery bench on the reorganized module against its run on the module before it, row by
  row: its 465 rows each there, 443 equal to the bit and
  22 moved, each by its cause: 20 by the walk's detector noise taken about its slope (9 of them now inside, 11
  outside by a smaller cause), one count by the time domain's default skip, and one finding closed (the lock report
  among the run's values); 31 rows new.
- Tests: the model and the sampler's two timing rows on
  their own.

Not modelled
------------

A receiver PLL as a clock recovery's input, and clock modes locked to a model or stated as a number.

Example
-------

The superclass is the contract; the model is a subclass.

>>> from linkelf.blocks import ClockRecovery, DigitalCdr
>>> from linkelf.core.types import TimeBase
>>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
>>> cdr = DigitalCdr("cdr", tb, kp=0.02, detector="bb", update_ui=8)
>>> isinstance(cdr, ClockRecovery), cdr.phase_detector.edge_samples, cdr.loop_design().update_ui
(True, True, 8)
>>> ClockRecovery("cdr", tb, kp=0.02)
Traceback (most recent call last):
    ...
TypeError: ClockRecovery is the superclass of the clock recovery models: build DigitalCdr(name, timebase, kp, detector='bb' or 'mm', ...), today's model, which took this name until 2026-12-13; linkelf.blocks exports both
