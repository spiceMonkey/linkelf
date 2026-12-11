CtleAdaptation
==============

:class:`~linkelf.engines.adapters.CtleAdaptation` is in ``linkelf.engines.adapters``. It is an adapter of the link, not a block
(:class:`~linkelf.engines.adapters.Adapter`), and it drives a :doc:`Ctle <ctle>`.

What it models
--------------

A slow loop that moves a CTLE's main stage along its table of settings, off the through path. The
CTLE only holds its setting. This watches the slicer and sends the CTLE a setting through a route. Which setting is best in
general is the system loop's question. Live, this only walks on one metric.

Model and equations
-------------------

The metric is the slicer error, smaller is better, over the last ``measure_ui`` UI of an ``update_ui`` interval, so the
equalizers' settling after a step stays out:

.. math::

   m_n = \overline{(y_k - \hat{y}_k)^2},

with :math:`y_k` the slicer input and :math:`\hat{y}_k` the decided level. The rule is a descent with no target to
choose (:func:`~linkelf.core.signal.dsp.adapt.ctle_loop_new`). Every interval the setting moves ``index_step``, and if the metric
got worse than at the update before, the direction turns. So the setting walks to the minimum m and stays around it:
m + 1, m, m - 1, m. A frozen loop holds a setting within one step of m.

The setting of the update at :math:`nU` applies from UI :math:`nU + L`, on the absolute schedule of the other loops. No
standard defines this loop.

Knobs
-----

.. block-knobs: CtleAdaptation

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
     - How the setting is decided.
   * - ``index``
     - —
     - ``None``
     - required for Fixed
     - Fixed: the setting, 0-based.
   * - ``update_ui``
     - UI
     - ``65536``
     - at least 1; at least 8 times the FFE and DFE interval, or the engine warns
     - Update interval U.
   * - ``latency_ui``
     - UI
     - ``256``
     - positive; equal to the route's; not below the sampler's reach
     - Declared latency L.
   * - ``measure_ui``
     - UI
     - ``None``
     - 1 to U - L
     - UIs measured before each update. None: U / 4.
   * - ``index_step``
     - settings
     - ``1``
     - at least 1
     - Settings per move.
   * - ``direction``
     - —
     - ``1``
     - 1, -1
     - Of the first move.
   * - ``start_ui``
     - UI
     - ``0``
     - symbol index
     - A mode schedule: updates before this index hold the setting.
   * - ``freeze_ui``
     - UI
     - ``None``
     - symbol index
     - A mode schedule: from this index on, Fixed at the setting reached.
   * - ``observe``
     - —
     - ``None``
     - a :class:`~linkelf.blocks.receiver.DecisionFeedback` after the CTLE
     - The slicer. None: the last block of the through path.
   * - ``index0``
     - —
     - ``0``
     - bound by the engine
     - The first setting, from the CTLE.
   * - ``n_settings``
     - —
     - ``1``
     - bound by the engine
     - The size of the table, from the CTLE.
   * - ``levels_v``
     - V
     - ``None``
     - bound by the engine
     - The slicer's levels, from the slicer.

Noise
-----

It declares none and adds none. The metric counts everything the equalizers could not fix, noise included.

Engine views
------------

**Time-domain engine** (``step``). Input: a ``"samples"`` chunk, the slicer input, with
``SettingUpdate("symbols", decisions, apply_at_symbol=start)``. Output: a ``"samples"`` chunk, the settings of the UIs
the loop has now decided, one index per UI. Observable ``"updates"``: rows ``(ui, metric, index)``, kept in
``values["loops"]``.

**Statistical engine, on a sheet.** A sheet's link reaches the engine as the sheet's setup, which :func:`~linkelf.system.lower.lower`
makes from the link's blocks, and an adapter is not one: it is left out, with no refusal, in any mode, and
:func:`~linkelf.system.run.run_system` says so in the run's warnings, naming what sets the setting instead. Nothing there
has feedback. The sheet's search sets the CTLE's ``index`` (and its shelf's) again at every candidate, searching the table on the
figure of merit, in ``engines/statistical/search.py``, a different objective, and :func:`~linkelf.system.run.run_system` gives the
setting it chose as the CTLE's (``result.settings``). A Live loop's CTLE takes its setting as an input (``setting_input=True``), which
:func:`~linkelf.system.lower.lower` refuses, naming it: only a time-domain run reads it.

**Statistical engine, on a link.** A walk reads no adapter. It takes the setting the CTLE holds, and when the adapter is Fixed or Live
says so in its warnings; an Off one leaves the CTLE as it is in both engines.

**Between runs.** :func:`~linkelf.system.adapt.between_runs` steps it once per run, on what the run kept of the same probes, and sets what
it decides on the blocks. The whole run is one update interval, and its state carries over.

**Linear view.** None, since it is not on the signal path.

.. list-table::
   :header-rows: 1
   :widths: 30 40 30

   * - Setting
     - ``step``
     - Statistical engine
   * - ``mode``, ``index``
     - Settled before the run, unless Live.
     - Left out, on a sheet and on a link: a sheet's search sets the index itself, a walk takes the one the CTLE holds.
   * - ``update_ui``, ``latency_ui``, ``measure_ui``, ``index_step``, ``direction``
     - The walk and its schedule.
     - Left out, on a sheet and on a link: no counterpart.
   * - ``start_ui``, ``freeze_ui``
     - Its mode schedule.
     - Left out, on a sheet and on a link: no counterpart.

Loop and modes
--------------

The route says which CTLE: ``link.add_route("loop", "ctle", "setting", latency_ui)``, with the adapter added by
:meth:`~linkelf.blocks.link.Link.add_adapter`.

- **Off**: the CTLE keeps its own setting, or is bypassed. The block does nothing.
- **Fixed**: ``index`` given and held, with no feedback. It runs in either engine mode, and a bypassed CTLE is refused.
- **Live**: closed-loop mode only. The CTLE needs ``setting_input=True`` and starts from the setting it was built with.
  ``freeze_ui`` is a mode schedule.

Run it far slower than the FFE and DFE, which must settle after each step: the metric reads what they leave, so they must
be Live, or the level at the slicer moves with the setting. The engine warns below a ratio of 8 of the update intervals.

Refused: a target that is not a :doc:`Ctle <ctle>` on the through path, a CTLE in a section, a route latency that differs
from ``latency_ui``, and an observed block that is not a :doc:`DecisionFeedback <decision_feedback>` after the CTLE.
So a Live CTLE loop does not run on an :doc:`MlseDetector <mlse_detector>`.

Relation to the standard
------------------------

The standard defines no adaptation loop. The search of 93A.1.6 picks the CTLE setting once, on the figure of merit (93A-36).

Validation
----------

Unit tests:

- 79 tests: the loop function, with the schedule of its updates.
- 58 tests: Off and Fixed settled before the run and leaving the link as it
  was, Live from the same blocks, chunk-size independence.

Saved results: 55 of 55 cases. The sweep has its minimum inside the
table, at setting 2 of a table of 7. The loop from setting 6 and from setting 0 stays within 1 step of it once settled, and frozen it
ends 0 steps from it. The update interval there was 20,480 UI, 10 times the FFE and DFE's.

Not modelled
------------

From the docstring: anything that decides a step from more than this one metric, and a loop on the shelf's setting.

Also: a loop that holds still once settled (it keeps moving around the minimum until frozen), and a setting step that
takes time: the change is a step in the filter's state.

Example
-------

Fixed and Live are in the engine. Here the adapter itself, with its schedule:

>>> import numpy as np
>>> from linkelf.core.types import Chunk, SettingUpdate, TimeBase
>>> from linkelf.engines.adapters import CtleAdaptation
>>> tb = TimeBase(ui_s=1 / 26.5625e9, samples_per_ui=16)
>>> loop = CtleAdaptation("loop", tb, mode="live", update_ui=8, latency_ui=2, index0=1, n_settings=4,
...                       levels_v=np.array([-1.0, 1.0]))
>>> state = loop.init_state(tb, None)
>>> r = loop.step(Chunk(np.zeros(0), 0, tb, "samples", "V"), state)
>>> r.out.start, r.out.values.tolist()
(0, [1, 1, 1, 1, 1, 1, 1, 1, 1, 1])

Gallery: :ref:`sphx_glr_auto_examples_td_plot_adaptation.py`.
