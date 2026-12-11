GainControl
===========

:class:`~linkelf.engines.adapters.GainControl` is in ``linkelf.engines.adapters``. It is an adapter of the link, not a block
(:class:`~linkelf.engines.adapters.Adapter`), and it drives a :doc:`Vga <vga>`.

What it models
--------------

The gain control of a VGA, off the through path. The mode says how the gain
is decided, and a route says which VGA. A Live control is an AGC: a detector at the ADC input, a loop, and a VGA that
applies the result after a declared latency.

Model and equations
-------------------

Every ``update_ui`` = U UI, at absolute symbol indices :math:`nU`, a detector measures the interval just ended and gives
an error e, which updates the loop in dB (:func:`~linkelf.core.signal.dsp.agc.agc_chunk`):

.. math::

   \psi_n = \psi_{n-1} + k_i e_n, \qquad G_n = G_{n-1} + k_p e_n + \psi_n.

The VGA applies the realized :math:`G_n` from UI :math:`nU + L`, L = ``latency_ui``. At a limit of the range the
integrator stops, so it does not wind up. This is the CDR's loop with the level in dB in place of the phase.

The detector (:func:`~linkelf.core.signal.dsp.agc.agc_detector`):

- ``"rms"`` and ``"peak"``: the interval's RMS, or its largest magnitude, and
  :math:`e = 20 \log_{10}(\text{target} / \text{level})` in dB, so ``kp = 1`` reaches the target in one update.
- ``"clip"``: the fraction of samples beyond ``threshold_v``, and :math:`e = 1 - \text{level} / \text{target}`. The
  counter's slope depends on the signal's tail, so this loop has no known bandwidth, but one that integrates this
  error settles where the mean count equals the target.

Near its target the loop is linear in dB: :func:`~linkelf.core.signal.dsp.agc.agc_settling` gives the response to a level step,
:func:`~linkelf.core.signal.dsp.agc.agc_transfer` the response to a slow level modulation, and
:func:`~linkelf.core.signal.dsp.cdr.loop_gains` designs ``kp`` and ``ki`` for a bandwidth.

Fixed by a rule is one solve (:func:`~linkelf.core.analysis.clipping.vga_solve_gain`). ``"clip_probability"`` takes the signal PDF
convolved with the noise and the level that sum exceeds with probability ``p_qc``. ``"peak"`` takes the peak sum of the
pulse, so there is no clipping without noise. The gain is :math:`g = F / CL`, limited and rounded by the VGA. The first
rule is the proposed Annex 178A's X3 and X4, per its draft; the text is not available to check against.

Knobs
-----

.. block-knobs: GainControl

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
     - How the gain is decided.
   * - ``gain_db``
     - dB
     - ``None``
     - Fixed: this or ``rule``, not both
     - The given gain. The VGA's range and step apply.
   * - ``rule``
     - —
     - ``None``
     - ``"clip_probability"``, ``"peak"``
     - Fixed: the rule solved once.
   * - ``rule_inputs``
     - —
     - ``{}``
     - keywords of :func:`~linkelf.core.analysis.clipping.vga_solve_gain`
     - ``h_sym_v``, ``n_levels``, ``full_scale_v``, ``clip_backoff_db``, ``p_qc`` and so on.
   * - ``detector``
     - —
     - ``'rms'``
     - ``"rms"``, ``"peak"``, ``"clip"``
     - Live: the level detector.
   * - ``target``
     - V or probability
     - ``None``
     - positive; below 1 for ``"clip"``; required for Live
     - The level wanted.
   * - ``threshold_v``
     - V
     - ``None``
     - positive
     - ``"clip"``: the level counted against. None: the engine takes the ADC's clip level, its full scale unless backed off.
   * - ``kp``
     - dB per dB
     - ``None``
     - required for Live
     - Proportional gain per update. For ``"clip"``, dB per unit of error.
   * - ``ki``
     - dB per dB
     - ``0.0``
     - not checked
     - Integral gain per update. 0: first order.
   * - ``update_ui``
     - UI
     - ``1024``
     - at least 1
     - Update interval U.
   * - ``latency_ui``
     - UI
     - ``1``
     - positive; equal to the route's; not below the sampler's reach
     - Declared latency L.
   * - ``freeze_ui``
     - UI
     - ``None``
     - symbol index
     - A mode schedule: Live until this index, then Fixed at the gain reached.
   * - ``observe``
     - —
     - ``None``
     - a block from the sampler on
     - What it reads. None: the block before the first ADC after the sampler, else the sampler.
   * - ``gain0_db``
     - dB
     - ``0.0``
     - bound by the engine
     - The initial gain, taken from the VGA.
   * - ``gain_min_db``
     - dB
     - ``-inf``
     - bound by the engine
     - Taken from the VGA.
   * - ``gain_max_db``
     - dB
     - ``inf``
     - bound by the engine
     - Taken from the VGA.
   * - ``gain_step_db``
     - dB
     - ``0.0``
     - bound by the engine
     - Taken from the VGA.

Noise
-----

It declares none and adds none. A Live loop reads noise as part of the signal it measures.

Engine views
------------

**Time-domain engine** (``step``). Input: a ``"samples"`` chunk, the observed level. Output: a ``"samples"`` chunk in
dB, the gains of the UIs the loop has now decided, from the first not handed out before. Observable ``"updates"``: rows
``(ui, level, error, requested_db, gain_db)``, kept in ``values["loops"]``. It is not on a path: the engine steps it.

**Between runs.** :func:`~linkelf.system.adapt.between_runs` steps it once per run, on what the run kept of the same probes, and sets what
it decides on the blocks. The whole run is one update interval, and its state carries over.

**Statistical engine, on a sheet.** :func:`~linkelf.system.config.configure` settles a gain control that is not Live before any
engine runs: Off takes its route off and leaves the VGA's gain, Fixed sets the VGA's ``gain_db`` to the gain it fixes (given, or
solved once by its rule on the VGA's range and step). A sheet's link then
reaches the engine as the sheet's setup, which :func:`~linkelf.system.lower.lower` makes from the link's blocks, and the VGA's gain is
the ADC chain's (:doc:`Vga <vga>`): given by the profile's ``vga_gain_db``, which configure holds equal to the block's, or
``vga_gain_db="solved"``, one solve per candidate, where :func:`~linkelf.system.run.run_system` warns when the VGA holds another
gain.
Nothing there has feedback. A Live gain control leaves its VGA taking a gain from it (``gain_input``), which lower refuses, naming the
VGA: the sheet's ADC chain holds a flat gain and nothing else.

**Statistical engine, on a link.** A walk reads no adapter. It takes the gain the VGA holds.

**Linear view.** None, since it is not on the signal path. Its linearized model is
:func:`~linkelf.core.signal.dsp.agc.agc_settling` and :func:`~linkelf.core.signal.dsp.agc.agc_transfer`, a transfer on the level.

.. list-table::
   :header-rows: 1
   :widths: 30 40 30

   * - Setting
     - ``step``
     - Statistical engine
   * - ``mode``, ``gain_db``, ``rule``, ``rule_inputs``
     - Settled before the run, unless Live.
     - On a sheet and on a link, Off and Fixed as configure settles them on the VGA (the sheet's ``vga_gain_db`` is the nearest);
       Live refused on a sheet, its VGA's ``gain_input`` the reason.
   * - ``detector``, ``target``, ``threshold_v``, ``kp``, ``ki``
     - The loop.
     - Left out: no counterpart.
   * - ``update_ui``, ``latency_ui``, ``freeze_ui``
     - Its schedule.
     - Left out: no counterpart.

Loop and modes
--------------

The route says which VGA: ``link.add_route("agc", "vga", "gain", latency_ui)``, with the adapter added by
:meth:`~linkelf.blocks.link.Link.add_adapter`.

- **Off**: the VGA holds its own ``gain_db``, or is bypassed. It does nothing. A route is allowed and is removed
  before the run.
- **Fixed**: decided once and held, with no feedback, given or by a rule. It runs in either engine mode. The VGA must not
  be bypassed. The result is in ``values["loops"]["agc"]``.
- **Live**: closed-loop mode only. The engine binds the initial gain, range and step from the VGA and, for ``"clip"``,
  the threshold from the ADC. ``freeze_ui`` is a mode schedule. In open-loop mode a Live route is refused.

Refused: a target that is not a :doc:`Vga <vga>`, a route latency that differs from ``latency_ui``, a latency below the
sampler's reach (the setting would apply before the sample it was decided from), and a control that is not Off with no
route.

A link that starts with a large level error needs the AGC settled first, as a mode schedule: at -2 dB the PAM4
decisions are wrong and a decision-directed CDR slips cycles.

Relation to the standard
------------------------

The standard defines no loops. The Fixed rules correspond to the sheet's clip rule, ``Slow`` and ``Fast`` (``Clip Method``).
``per_side`` of the solve says whether ``p_qc`` is on one tail, the default, or split between two, as the proposed text does.

Validation
----------

Unit tests:

- 24 tests: Off, Fixed and Live in a run; a CDR and an AGC together.
- 31 tests: detectors, the loop, chunk independence, the settling model, the solve.

Saved results: 28 of 28 cases. AGC settling against the linear model, within
2.7e-15 dB at a latency of whole intervals. On random PAM4, the mean of four seeds within 0.079 dB of the model, and
the settled gain within 0.025 dB. Level tracking against the transfer, 1.8e-4 relative. The clip-count AGC settles on
its target within 0.85 %. Halving the update interval converges, each difference under 0.4 of the one before.

Not modelled
------------

Not in the docstring; from the code:

- the control path's settling: a gain update is a pure delay;
- a detector with its own bandwidth: it averages one update interval exactly;
- the clip-count loop's bandwidth, which is not known;
- gain steps smaller than the VGA's own: the realized gain is limited and rounded by the VGA;
- a control on anything but one VGA.

Example
-------

A first-order AGC brings a -6 dB level to its target, 3,000 UI, NRZ, no channel.

>>> import numpy as np
>>> from linkelf.core.operators.distributions import pam_levels
>>> from linkelf.core.types import Stimulus, TimeBase
>>> from linkelf.blocks import DecisionFeedback, Link, PamTransmitter, Sampler, Vga
>>> from linkelf.engines.adapters import GainControl
>>> from linkelf.engines.timedomain import TimeDomainEngine
>>> from linkelf.profiles.base import Parameter, Profile
>>> from linkelf.system import configure
>>> tb = TimeBase(ui_s=1 / 26.5625e9, samples_per_ui=8)
>>> link = Link.chain(PamTransmitter("tx", tb, n_levels=2), Vga("vga", tb, gain_db=-6.0, gain_input=True),
...                   Sampler("smp", tb, phase_samples=4.0), DecisionFeedback("dfe", pam_levels(2), tb))
>>> link.adapters["agc"] = GainControl("agc", tb, mode="live", target=1.0, kp=0.5, update_ui=128, latency_ui=2)
>>> _ = link.add_route("agc", "vga", "gain", 2)
>>> profile = Profile("nrz", "design", {"n_levels": Parameter("n_levels", 2)})
>>> r = TimeDomainEngine().run(configure(link, profile), Stimulus("random"), 3000, mode="closed_loop", skip_ui=1000)
>>> rows = r.values["loops"]["agc"]["updates"]
>>> bool(abs(rows[-1, 4]) < 0.01), r.values["errors"].symbol_errors
(True, 0)

Gallery: :ref:`sphx_glr_auto_examples_td_plot_vga_agc.py`.
