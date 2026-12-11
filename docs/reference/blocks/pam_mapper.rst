PamMapper
=========

:class:`~linkelf.blocks.tx_dsp.PamMapper` is in ``linkelf.blocks.tx_dsp``.

What it models
--------------

The level table of a PAM transmitter: each symbol's level, the first stage of the transmit DSP. The transmit DSP runs
bits, Gray map, level table, then the FFE or the DPD FFE (:doc:`TxFfe <tx_ffe>`), the memoryless DPD (:doc:`MemorylessDpd
<memoryless_dpd>`) and the DAC (:doc:`TxDac <tx_dac>`). :doc:`PamTransmitter <pam_transmitter>`, the reference transmitter, holds one,
built from its ``n_levels``, ``amplitude_v`` and ``levels``; on its own it maps a ``"symbols"`` chunk to its levels, in front of a
transmitter that takes samples.

The table can move the levels off equal spacing to compensate a curve or a level mismatch: by hand, searched by an optimizer, or from
the inverse of a known curve. Which memoryless fix is exact depends on where the bandwidth sits: with the bandwidth before the curve
the Tx FFE undoes it at the sampling instant, so the curve sees the table's levels and offsets in the table are exact there; with
the bandwidth after the curve the memoryless DPD is exact instead (the probe).

Model and equations
-------------------

With :math:`s_k` the symbol, :math:`A_v` = ``amplitude_v`` and :math:`t` the normalized table:

.. math::

   a_k = A_v \, t[s_k].

The default table is equal spacing with a level separation mismatch R_LM (:func:`~linkelf.core.signal.dsp.mapper.level_table`,
:func:`~linkelf.core.signal.sources.stimulus.rlm_levels`): with R_LM = 1 it is ``pam_levels(n_levels)``, and the levels are those of
:func:`~linkelf.core.signal.sources.stimulus.symbol_levels` to the last bit. A given table holds any mismatch itself.

From a curve (:func:`~linkelf.core.signal.dsp.mapper.levels_from_curve`): the drive levels whose outputs through a monotone curve
:math:`f` are equally spaced from :math:`f(-A_v)` to :math:`f(A_v)`, found with the curve's inverse
(:class:`~linkelf.core.operators.transfer_curves.CurveInverse`). For a Mach-Zehnder at quadrature driven over 80 % of V_pi
the equally spaced drive gives optical eyes of 0.27, 0.41 and 0.27 of the range, and the table moves the two inner levels
0.03 V_pi toward the centre, which makes them 0.317 each (the sketch, command ``sketch``).

Through a chain of curves: ``levels_from_curve`` takes several curves, applied in order
(:func:`~linkelf.core.signal.dsp.mapper.chain_curves`), so a table can be solved through a driver's compression and then a
modulator's curve at its bias and swing, and the light's levels come out equal through both. On the 100G PAM4 pluggable's EML (a
threshold-cubic curve biased at its inflection), equal drive gives an RLM of 0.906 through the curve alone and 0.83 behind a driver
with 2 % THD; the table solved through the chain makes it 1 (the pluggable's builder, ``build_link(pam4_pluggable_profile(), part="transmitter")``).

Knobs
-----

.. block-knobs: PamMapper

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
     - The grid; it works at one value per UI.
   * - ``n_levels``
     - —
     - ``4``
     - 2 or more
     - Number of levels.
   * - ``amplitude_v``
     - V
     - ``1.0``
     - any
     - The peak, A_v: the table is normalized to it.
   * - ``levels``
     - —
     - ``None``
     - ``n_levels`` finite levels, increasing
     - The normalized table. None: equal spacing with ``rlm``.
   * - ``rlm``
     - —
     - ``1.0``
     - (0, 1], PAM4 for below 1; 1 with ``levels`` given
     - R_LM of the default table.
   * - ``rlm_direction``
     - —
     - ``'inner-in'``
     - ``"inner-in"``, ``"inner-out"``
     - Where the mismatch moves the inner levels.
   * - ``table``
     - —
     - derived
     - —
     - The table in use.

Bypassed, the table is the plain one, ``amplitude_v * pam_levels(n_levels)``: a mapper has no through from symbols to levels.

Noise
-----

None.

Engine views
------------

**Time-domain engine (process view).** A ``"symbols"`` chunk in, a ``"samples"`` chunk of levels out, at the chunk's start.

**Statistical engine, on a link.** It reads the level table from the transmitter: a table that is not equally spaced takes the
pulse path's interference PDF over its levels (:func:`~linkelf.core.operators.distributions.pdf_peak_distortion`) and reads the figure
side by side, each eye's distance to its threshold over the interference and noise at the detector error ratio
(:func:`~linkelf.core.analysis.patterns.shared_pdf_margins`); the pattern path reads its levels as they are. On its own, in front of a
transmitter, it is a time-domain block only.

**Statistical engine, on a sheet.** A sheet has no table; R_LM scales the signal as the annex says. A transmitter whose levels are
not equally spaced is refused, naming the block and the setting (``levels``): the run's levels are equally spaced, with its own
R_LM. A mapper on its own, in front of a transmitter, is not a block of the sheet's and is refused, naming it.

**Linear view.** None: a map of symbols to levels.

**Two-port view.** None.

.. list-table::
   :header-rows: 1
   :widths: 22 30 24 24

   * - Setting
     - ``process``
     - ``linear()``
     - Statistical engine
   * - ``levels``, ``rlm``
     - Map the symbols.
     - None.
     - On a link, the interference over the levels; the figure side by side. On a sheet, levels that are not equally spaced are
       refused (the transmitter's ``levels``).
   * - ``amplitude_v``
     - Scales the levels.
     - None.
     - On a link, the pulse's amplitude. On a sheet, a transmitter's mapper is built at the transmitter's ``amplitude_v``, which the
       mapping table reads as ``A_v``.

Loop and modes
--------------

No adapter drives it. A search can set ``levels``, by hand or as an axis of an optimizer.

Relation to the standard
------------------------

802.3 Annex 93A lists R_LM as a transmitter parameter and uses it only as a scale on the signal amplitude; the levels themselves are
equally spaced. No standard defines a level table that moves them.

Validation
----------

- Tests: the default table is ``pam_levels`` to the last bit and maps symbols as ``symbol_levels`` does, R_LM
  as the stimulus has it, offsets, the sketch (eyes 0.27, 0.41, 0.27; the inner levels moved 0.03 V_pi; equal eyes after), a
  falling curve, the inverse of a curve to the last bits, the refusals.
- Tests: a table through a driver's compression and an EAM's curve gives equal light, the
  chain the same as its composition to the bit, and a table solved through the EAM alone leaves the light unequal.
- Tests: the mapper alone and in a transmitter, bypassed, its refusals.
- Tests: the pulse path over the table's levels, the predicted error ratio against the counted
  one.
- the sketch through the blocks (command ``sketch``).

Not modelled
------------

The Gray map before it (a stimulus gives symbols), a table that changes during a run, levels that depend on the previous symbol
(that is a DPD FFE, :doc:`TxFfe <tx_ffe>`).

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import PamMapper, PamTransmitter
>>> from linkelf.core.signal.dsp.mapper import levels_from_curve
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
>>> m = PamMapper("map", tb, amplitude_v=0.4, levels=(-1.0, -0.25, 0.25, 1.0))
>>> m.process(Chunk(np.array([0, 1, 3]), 0, tb, "symbols", ""), None).out.values.tolist()
[-0.4, -0.1, 0.4]
>>> mzm = lambda v: 0.5 * (1 + np.sin(np.pi * v))
>>> table = levels_from_curve(mzm, 4, -0.4, 0.4) / 0.4
>>> tx = PamTransmitter("tx", tb, amplitude_v=0.4, levels=tuple(table))
>>> np.round(tx.mapper.levels_v, 4).tolist(), tx.equal_levels
([-0.4, -0.1027, 0.1027, 0.4], False)
