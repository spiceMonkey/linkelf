DpdAdaptation
=============

:class:`~linkelf.engines.adapters.DpdAdaptation` is in ``linkelf.engines.adapters``. It is an adapter of the link, not a block
(:class:`~linkelf.engines.adapters.Adapter`), and it drives the tables of a :doc:`PamTransmitter <pam_transmitter>`: its
:doc:`memoryless DPD <memoryless_dpd>` and its :doc:`DPD FFE <tx_ffe>`.

What it models
--------------

The adaptation of the transmit DPDs, off the through path. It calls the DPD recipe (:mod:`linkelf.core.signal.dsp.dpd`)
as :doc:`EqualizerAdaptation <equalizer_adaptation>` calls the FFE's solve and LMS. ``link.add_route(adapt, tx, "dpd", latency_ui)``
and ``link.add_route(adapt, tx, "ffe", latency_ui)`` say which table.

Model and equations
-------------------

Each step reads the observed output, one sample per UI (by default the sampler's), and the transmitted symbols, runs the transmitter's
DSP on the symbols again with the tables it holds now (:meth:`~linkelf.blocks.transmitter.PamTransmitter.transmit_dsp`), and lines the
drive up with the output by their correlation (:func:`~linkelf.core.signal.dsp.dpd.record_delay`), either way, since a sampler's phase
may already hold the link's latency.

- ``"indirect"``, the memoryless DPD: indirect learning (:func:`~linkelf.core.signal.dsp.dpd.indirect_learning`). Aimed at the line
  :math:`y = g x + b` of the DPD's input x, through the outputs at its extreme inputs
  (:func:`~linkelf.core.signal.dsp.dpd.ends_line`), the post-inverse from :math:`(y - b)/g` back to the DPD's output is fitted as a
  least-squares 1D LUT (:func:`~linkelf.core.signal.dsp.dpd.lut1d_fit`) and copied in front. One step is that fit of the record, to the
  last bit; on a memoryless curve it is the curve's inverse within the straight pieces, and a further step changes nothing.
- ``"output_error"``, the DPD FFE: each entry moves by ``mu`` times the mean error of the decisions its drive reaches, each through
  the response there, over the sum of the squared responses (:func:`~linkelf.core.signal.dsp.dpd.lut2d_output_error_step`,
  :func:`~linkelf.core.signal.dsp.dpd.drive_response`): a Gauss-Newton step with the Jacobian's diagonal, aimed at the least-squares
  line of the output on the main symbol's level. On a memoryless device it is a Newton step per entry and reaches the curve's inverse
  of each pattern's target.
- ``"lms"``: an LMS step of either table on the output error (:func:`~linkelf.core.signal.dsp.dpd.lut1d_lms_step`,
  :func:`~linkelf.core.signal.dsp.dpd.lut2d_lms_step`), a slow walk that tracks a drift.

Knobs
-----

.. block-knobs: DpdAdaptation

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
     - unique among blocks and adapters
     - Adapter name.
   * - ``timebase``
     - —
     - required
     - :class:`~linkelf.core.types.TimeBase`
     - The grid.
   * - ``mode``
     - —
     - ``'off'``
     - ``"off"``, ``"fixed"``, ``"live"``
     - Off: the tables stay. Fixed: the tables given, put on before a run. Live: between runs.
   * - ``rule``
     - —
     - ``'indirect'``
     - ``"indirect"``, ``"output_error"``, ``"lms"``
     - How it fits; ``"indirect"`` the memoryless DPD only, ``"output_error"`` the DPD FFE only.
   * - ``mu``
     - —
     - ``1.0``
     - above 0
     - The step of ``"output_error"`` and ``"lms"``.
   * - ``observe``
     - —
     - ``None``
     - a block on the through path
     - What it reads, one sample per UI. Default: the sampler.
   * - ``delay_ui``
     - UI
     - ``None``
     - any
     - The output's delay behind the drive it follows most. Default: found from each record.
   * - ``max_delay_ui``
     - UI
     - ``64``
     - 0 or more
     - How far either way the record's delay is looked for.
   * - ``gain``
     - —
     - ``None``
     - not 0
     - The line's gain. Default: from each record.
   * - ``offset``
     - —
     - ``None``
     - any
     - The line's offset. Default: from each record.
   * - ``response_ui``
     - UI
     - ``(2, 6)``
     - two numbers, 0 or more
     - The decisions before and after a drive's own whose errors move its entry; ``(0, 0)``: its own alone.
   * - ``dpd_table``
     - —
     - ``None``
     - :class:`~linkelf.core.operators.lut.Lut1d`
     - Fixed: the memoryless DPD's table.
   * - ``ffe_table``
     - —
     - ``None``
     - :class:`~linkelf.core.operators.lut.Lut2d`
     - Fixed: the DPD FFE's table.
   * - ``update_ui``
     - UI
     - ``65536``
     - —
     - As every adapter's; between runs a run is one update.
   * - ``latency_ui``
     - UI
     - ``1``
     - —
     - As every adapter's; between runs 0.
   * - ``tx0``
     - —
     - ``None``
     - bound
     - The transmitter it drives, bound when it is wired.
   * - ``drives``
     - —
     - ``()``
     - bound
     - Which of its tables, ``"dpd"`` and ``"ffe"``.

Noise
-----

None of its own. What it reads carries the link's noise; a noisy record moves the tables by a noisy step.

Engine views
------------

**Between runs** (:class:`~linkelf.system.adapt.AdaptBetweenRuns`, :func:`~linkelf.system.adapt.between_runs`): the link runs with it
held, its probe is kept, and one step decides the tables, which are set on the transmitter for the next run. Its state holds the
tables, so a step goes on from the last.

**Time-domain engine, closed loop.** Refused: the transmitter's tables do not change during a run, and closed-loop mode refuses a route
whose setting is not timing, gain, taps or setting.

**Fixed, in either engine.** :func:`~linkelf.engines.adapters.settle_adaptation` puts the tables on the transmitter before a run and
takes the routes away.

**Statistical engine.** It reads the tables the transmitter holds.

Loop and modes
--------------

Off, Fixed and Live as above. A bypassed memoryless DPD, or a bypassed Tx FFE, takes only an adapter that is Off: a Fixed
or Live one is refused, as is one that drives a table the transmitter does not have (no DPD, or a Tx FFE that is not a 2D LUT), and a
rule for the other table.

Relation to the standard
------------------------

No standard defines a transmit DPD or its adaptation.

Validation
----------

- Tests: one step of indirect learning is the least-squares fit of the record to the last bit; it
  linearizes a curve and stays; the output error drives a 2D LUT to the curve's inverse per pattern to 1e-6, LMS more slowly; Fixed and
  Off; every refusal.
- Tests: the recipe's functions.
- the adapter between runs against the least-squares fits (command ``adapter``).

Not modelled
------------

Adaptation while the symbols flow (a closed-loop run), a training sequence of its own, the tables' word length, and an observation
other than one sample per UI.

Example
-------

>>> import numpy as np
>>> from linkelf.blocks import ConvolutionFIR, Link, MemorylessDpd, PamTransmitter, Sampler, TransferCurve
>>> from linkelf.core.types import Stimulus, TimeBase
>>> from linkelf.engines.adapters import DpdAdaptation
>>> from linkelf.engines.timedomain import TimeDomainEngine
>>> from linkelf.system import configure
>>> from linkelf.system.adapt import between_runs
>>> tb = TimeBase(ui_s=1e-10, samples_per_ui=4)
>>> mzm = lambda v: 0.5 * (1 + np.sin(np.pi * v))
>>> tx = PamTransmitter("tx", tb, amplitude_v=0.4, ffe_taps=(-0.1, 0.8, -0.1), dpd=MemorylessDpd.identity("tx.dpd", tb, -0.4, 0.4, 33))
>>> link = Link.chain(tx, ConvolutionFIR("dev", np.ones(1), tb).with_curve(TransferCurve("mzm", curve=mzm)), Sampler("smp", tb, phase_samples=2.0))
>>> link.adapters["adapt"] = DpdAdaptation("adapt", tb, mode="live", rule="indirect")
>>> _ = link.add_route("adapt", "tx", "dpd", 1)
>>> done = between_runs(configure(link), "adapt", TimeDomainEngine(), Stimulus("random"), 20000, runs=2)
>>> t = done.settings[-1]["tx.dpd"].table
>>> y = mzm(t(t.codes))
>>> bool(np.max(np.abs(y - np.polyval(np.polyfit(t.codes, y, 1), t.codes))) < 3e-4)
True
