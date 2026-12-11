MemorylessDpd
=============

:class:`~linkelf.blocks.tx_dsp.MemorylessDpd` is in ``linkelf.blocks.tx_dsp``.

What it models
--------------

The memoryless DPD: a 1D LUT after the Tx FFE, one sample in and one out, over the DAC's codes. It can be filled from a
characterized curve's inverse with no training, it tracks a curve that drifts (bias, temperature) cheaply, and it works with the
linear FFE. With the bandwidth after the curve it is exact: the curve sees the FFE's output sample by sample (the probe:
0.74 % against 7.73 % for the FFE alone). With the DPD FFE beside it, it takes the curve and the DPD FFE the memory that is left.
:doc:`PamTransmitter <pam_transmitter>` holds one as ``dpd``, between the FFE and the DAC; on its own it works on a ``"samples"``
chunk.

Model and equations
-------------------

With codes :math:`x_0 < \ldots < x_{N-1}` equally spaced from ``lo`` to ``hi`` and entries :math:`u_i`
(:class:`~linkelf.core.operators.lut.Lut1d`):

.. math::

   u(x) = (1 - \alpha) \, u_i + \alpha \, u_{i+1}, \qquad x = x_i + \alpha (x_{i+1} - x_i),

and beyond the codes the end entries, as a table indexed by a saturating code.

From a curve :math:`f` (:meth:`from_curve`, :func:`~linkelf.core.signal.dsp.dpd.dpd_from_curve`): the entries are
:math:`u_i = f^{-1}\big(f(\mathrm{lo}) + (f(\mathrm{hi}) - f(\mathrm{lo})) (x_i - \mathrm{lo}) / (\mathrm{hi} - \mathrm{lo})\big)`, so
the curve after it is the straight line through its own end points at every code, to the inverse's precision
(:class:`~linkelf.core.operators.transfer_curves.CurveInverse`), and the drive's full scale stays where it was. Between codes the
straight pieces leave a second-order error, a quarter of it for twice the codes.

Its function is a curve, so it declares that curve as its own stage: a
:class:`~linkelf.blocks.stages.TransferCurve` that holds its code, linear when the table is the identity and characterized otherwise,
with ``source`` recorded. It has no curve slot to replace.

Knobs
-----

.. block-knobs: MemorylessDpd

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
   * - ``table``
     - V
     - required
     - :class:`~linkelf.core.operators.lut.Lut1d`
     - Its entries on the DAC codes.
   * - ``source``
     - —
     - ``''``
     - text
     - Where the entries come from, on its curve. Default: its table.

Noise
-----

None: it acts before any noise.

Engine views
------------

**Time-domain engine (process view).** A ``"samples"`` chunk in and out, ``table(x)``.

**Statistical engine, on a link.** Read from the transmitter, whose stages list its curve: one that is not linear sends the link to
the pattern path, which runs it on each pattern's drive (and, in the small-signal passes, on the small swing, so its slope at the
operating point is there). The pulse path refuses it.

**Statistical engine, on a sheet.** A sheet's parameters hold no DPD, and its run is linear: a transmitter whose DPD is not bypassed
is refused, naming the block and the setting (``dpd``, compared as whether a DPD acts, which an identity table does too), and one whose
table is not the identity also as a curve the linear run cannot hold. A bypassed DPD lowers as the transmitter alone.

**Linear view.** None.

**Two-port view.** None.

.. list-table::
   :header-rows: 1
   :widths: 22 30 24 24

   * - Setting
     - ``process``
     - ``linear()``
     - Statistical engine
   * - ``table``
     - The lookup.
     - None.
     - On a link, the pattern path, unless the identity. On a sheet, refused unless the DPD is bypassed.

Loop and modes
--------------

Its table is set by a :doc:`DpdAdaptation <dpd_adaptation>` through the route ``"dpd"`` to its transmitter: by indirect learning or LMS
between runs, or Fixed. A bypassed one takes only an adapter that is Off.

Relation to the standard
------------------------

No standard defines a transmit DPD.

Validation
----------

- Tests: a curve after its DPD from the inverse is its end-to-end line at every code to the last bits, for a rising,
  a falling and a compressing curve; the second order between codes; indirect learning against the inverse.
- Tests: the DPD alone and in a transmitter, its declared curve, an identity table linear, bypassed a through, a
  curve followed by its DPD in a link linear to 1e-7, ``transmit_dsp`` as the run drives.
- Tests: the pattern path against the time domain per level on links with a DPD.
- the probe through the blocks, the agreement of the two engines on Mach-Zehnder links with DPDs
  (commands ``probe`` and ``agreement``).

Not modelled
------------

A table's word length and its interpolation in hardware (linear here), a DPD at more than one sample per symbol, and a table that
changes during a run.

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import MemorylessDpd, PamTransmitter
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
>>> mzm = lambda v: 0.5 * (1 + np.sin(np.pi * v))
>>> d = MemorylessDpd.from_curve("tx.dpd", tb, mzm, -0.4, 0.4, 257)
>>> x = d.table.codes
>>> line = mzm(-0.4) + (mzm(0.4) - mzm(-0.4)) * (x + 0.4) / 0.8
>>> bool(np.max(np.abs(mzm(d.process(Chunk(x, 0, tb, "samples", "V"), None).out.values) - line)) < 1e-15)
True
>>> tx = PamTransmitter("tx", tb, amplitude_v=0.4, dpd=d)
>>> [type(s).__name__ for s in tx.stages()][3:], tx.dsp_is_linear
(['TransferCurve', 'Filter', 'TransferCurve'], False)
