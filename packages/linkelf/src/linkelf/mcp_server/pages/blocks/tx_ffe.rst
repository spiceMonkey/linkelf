TxFfe
=====

:class:`~linkelf.blocks.tx_dsp.TxFfe` is in ``linkelf.blocks.tx_dsp``.

What it models
--------------

The transmitter's FFE, in one of two forms: ``"taps"``, the linear **FFE**, or ``"2d_lut"``, the **DPD FFE**, a 2D LUT
over the pattern of symbols in its span. With the common ``bypass`` it has three states a search can try: bypassed (no Tx
equalization), taps, and 2D LUT. :doc:`PamTransmitter <pam_transmitter>` holds one, given as ``ffe`` or built from ``ffe_taps``; on its
own it works on a ``"samples"`` chunk of levels, one per UI. A bypassed FFE passes the levels as they are in both views, inside a
transmitter too.
It speaks the equalizer contract (:class:`~linkelf.blocks.equalizer.TapEqualizer`, role ``"tx_ffe"``)
as the ideal FIR; its taps come from its design's solve, not from an :doc:`EqualizerAdaptation <equalizer_adaptation>`.

The DPD FFE is a DPD with memory: a neighbour's correction may depend on the main symbol and on the other neighbours, which a sum of
taps cannot do. With entries equal to the taps' sums it is the FFE itself. It holds every function of the symbols in its span, a
linear FFE followed by a memoryless DPD among them (at one DAC sample per symbol), so on both sides of a curve it does best of the
transmit forms (the probe: 2.74 % against 3.67 % for the FFE, command ``probe``).

Model and equations
-------------------

Form ``"taps"``, with :math:`a_k` the levels:

.. math::

   y_k = \sum_{i} c_i \, a_{k - i}.

Form ``"2d_lut"``, with a span of :math:`L` symbols and the main symbol at place :math:`m` of the window (the precursors):

.. math::

   y_k = T\big[s_{k - m}\big]\big[(s_k, \ldots, s_{k - L + 1}) \setminus s_{k - m}\big],

rows the main symbol and columns the pattern of its neighbours read as a number in base ``n_levels``, newest first
(:class:`~linkelf.core.operators.lut.Lut2d`): :math:`4^L` entries for PAM4, 64 for a span of 3 and 1,024 for 5. Filled from taps
(:meth:`linear_table`, :func:`~linkelf.core.operators.lut.lut2d_from_taps`) each entry is what the FIR gives for its window, by the
FIR's own arithmetic, so a lookup equals the FFE to the last bit; a FIR run in chunks adds its state at a chunk's start, which may round
the last bit otherwise there (at most 2 ulp of the output, and nowhere on exact, dyadic, arithmetic). The table may also be filled from
the Volterra form (:func:`~linkelf.core.operators.volterra.lut2d_from_volterra`), fitted, or adapted
(:doc:`DpdAdaptation <dpd_adaptation>`).

Before the first symbol the window holds symbol 0, so the first :math:`L - 1` outputs differ from the FFE's, which starts from zeros.
A table's linear part, the least-squares FFE closest to it over every window equally likely
(:func:`~linkelf.core.operators.lut.lut2d_linear_part`), stands for it where a linear FFE is needed (``linear_taps``).

Knobs
-----

.. block-knobs: TxFfe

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
   * - ``taps``
     - —
     - ``(1.0,)``
     - any
     - Form ``"taps"``: the FFE's taps, the main one delaying the data by its index.
   * - ``form``
     - —
     - ``'taps'``
     - ``"taps"``, ``"2d_lut"``
     - Which form runs.
   * - ``table``
     - —
     - ``None``
     - :class:`~linkelf.core.operators.lut.Lut2d`; required with ``"2d_lut"``
     - The DPD FFE's table, its one setting.
   * - ``floating_banks``
     - UI
     - ``()``
     - as :doc:`SymbolFFE <symbol_ffe>`'s; form ``"taps"`` only
     - Banks of taps far from the others.
   * - ``n_fixed``
     - UI
     - ``None``
     - 0 to the first bank's start
     - Length of the fixed part of ``taps``.
   * - ``levels_v``
     - V
     - ``None``
     - the levels of its input, increasing
     - Form ``"2d_lut"`` on its own: the levels by which it finds each symbol. Not needed inside a transmitter.
   * - ``tap_mask``
     - —
     - derived
     - —
     - Which taps may be non-zero, None with no banks.

Noise
-----

None: it acts on symbols, before any noise.

Engine views
------------

**Time-domain engine (process view).** A ``"samples"`` chunk in and out. Form ``"taps"`` runs :func:`~linkelf.core.signal.dsp.taps.fir_stream`
(or :func:`~linkelf.core.signal.dsp.taps.fir_sparse` with banks), as a transmitter always has; form ``"2d_lut"`` looks up
:func:`~linkelf.core.operators.lut.lut2d_chunk`, with its window carried between chunks. Alone in form ``"2d_lut"`` it refuses a value
that is none of ``levels_v``.

**Statistical engine, on a link.** Read from the transmitter. Form ``"taps"`` and a linear table are its taps on the pulse. A table
that is not linear is a :class:`~linkelf.blocks.stages.Filter` that is not linear (form ``"lut"``), so the statistical engine refuses
the link, naming the time-domain engine, which runs the table on each window of symbols (:doc:`/guide/time_domain`).

**Statistical engine, on a sheet.** A sheet's Tx FFE is its taps, the search's own (set again at every candidate and given back
as the block's). Its other settings are compared with the sheet's reference transmitter's (``ffe.<field>``) and one
that differs is refused, naming it: form ``"2d_lut"``, linear or not (one that is not linear also as a block the sheet's linear run
cannot hold), and banks (``floating_banks``, ``n_fixed``), which the standard's Tx FFE does not have.

**Linear view.** The taps' response, symbol-spaced, in form ``"taps"`` or with a linear table; none for a table that is not linear.

**Two-port view.** None.

.. list-table::
   :header-rows: 1
   :widths: 22 30 24 24

   * - Setting
     - ``process``
     - ``linear()``
     - Statistical engine
   * - ``taps``, ``floating_banks``
     - The FIR.
     - Its response.
     - On a link, the pulse's Tx FFE. On a sheet, the taps are the search's own; banks are refused.
   * - ``form``, ``table``
     - The lookup.
     - The linear part, when linear.
     - On a link, linear: its taps; otherwise refused (the time domain runs it). On a sheet, form ``"2d_lut"`` is refused, linear or
       not.

Loop and modes
--------------

Its table is set by a :doc:`DpdAdaptation <dpd_adaptation>` through the route ``"ffe"`` to its transmitter, between runs or Fixed. A
bypassed one takes only an adapter that is Off.

Relation to the standard
------------------------

802.3 defines the transmitter's equalizer as taps (93A.1.4.2), which form ``"taps"`` is. No standard defines a DPD FFE.

Validation
----------

- Tests: a table filled from taps is the FFE to the last bit over any sequence, dyadic entries exact, lookups
  across chunks, the linear part, the refusals.
- Tests: the FFE alone is the transmitter's; the 2D LUT of linear entries equals the FFE bit for bit on exact
  arithmetic, and per window otherwise (only a chunk's start may differ, by at most 2 ulp); a table that is not linear; the three
  states; the transmitter assembled with it.
- Tests: a linear table walked by its taps.
- the probe through the blocks, the 2D LUT on 20,000 and 100,000 fitting symbols
  (command ``probe``).

Not modelled
------------

A table per sample phase at more than one DAC sample per symbol, the table's word length, taps beyond the span alongside a table
(give them in the table's span), and a table that changes during a run.

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import TimeBase
>>> from linkelf.blocks import PamTransmitter, TxFfe
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
>>> ffe = TxFfe("tx.ffe", tb, taps=(-0.1, 0.8, -0.1))
>>> tx = PamTransmitter("tx", tb, amplitude_v=0.4, ffe=ffe)
>>> lut = ffe.linear_table(tx.mapper.levels_v)
>>> dpd_ffe = tx.with_settings(ffe=ffe.with_settings(form="2d_lut", table=lut))
>>> lut.span, lut.size, dpd_ffe.tx_ffe.is_lut, dpd_ffe.dsp_is_linear
(3, 64, True, True)
>>> sym = np.random.default_rng(1).integers(0, 4, 200)
>>> bool(np.array_equal(tx.transmit_dsp(sym).drive_v[2:], dpd_ffe.transmit_dsp(sym).drive_v[2:]))
True
