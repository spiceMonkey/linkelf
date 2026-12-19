SymbolFFE
=========

:class:`~linkelf.blocks.receiver.SymbolFFE` is in ``linkelf.blocks.receiver``. Its adapter is
:doc:`EqualizerAdaptation <equalizer_adaptation>`.

What it models
--------------

The symbol-spaced Rx FFE: an FIR on samples, one per UI, after the sampler and the ADC and before the slicer or the sequence
detector. It holds its taps and takes updates, nothing else. How the taps are chosen lives elsewhere: in an
adapter, or in the statistical engine's search. It speaks the equalizer contract
(:class:`~linkelf.blocks.equalizer.TapEqualizer`, role ``"ffe"``) as the ideal UI-spaced FIR: it applies its taps as
given and its basis is the ideal one.

Model and equations
-------------------

.. math::

   y_k = \sum_i c_i \, x_{k-i}.

The cursor tap delays the data by ``cursor`` UI. That delay is in the taps. ``cursor`` itself changes nothing in the
filter: it tells the engine and the loops where the cursor is. Bypassed, the block passes its input and delays nothing, so the delay
of the decisions after it, which a clock recovery and a data-aided DFE or adaptation are aligned to, does not count its cursor.

With ``taps_input=True`` the taps change per UI and new taps act on the input history at once
(:func:`~linkelf.core.signal.dsp.adapt.fir_varying`).

**Floating banks** are groups of taps far from the others, for a reflection far out in the pulse. ``taps`` stays one
flat line, tap i being i UI of delay. ``floating_banks`` and ``n_fixed`` say which of its taps may be non-zero
(:func:`~linkelf.core.signal.dsp.taps.tap_mask`, the one definition for this block, the DFE and the Tx FFE):

- the **fixed part**, the first ``n_fixed`` taps, by default everything before the first bank;
- the **banks**, each ``(start, length)``, with ``start`` an index into ``taps``.

Every other tap is a gap. It must be zero, and a loop keeps it exactly zero. Banks are sorted on input and may touch but not overlap,
the line must reach the last bank, and the cursor must be a tap that may be non-zero. Without ``n_fixed`` every tap before the first
bank is free, so give it whenever a loop drives the block. Given, the banks are used as they are. Not given, there are none, and
nothing selects them: positions are design parameters, for you or the optimization engine to vary, and
a profile holds only limits on them. With banks the filter is :func:`~linkelf.core.signal.dsp.taps.fir_sparse`, one product per non-zero tap,
so a far bank costs its own length and not its distance. With no banks the path is the one it always was, to the bit.

The reference receiver's Rx FFE is defined by the draft Annex 178A, 178A.1.8.1, cited from ``healey_3dj_01_2401``. It is not available to check against. The equation above is a plain FIR, and only how its taps are solved comes from that text.

Knobs
-----

.. block-knobs: SymbolFFE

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
   * - ``taps``
     - —
     - required
     - real, flattened
     - The flat line of taps, tap i being i UI of delay, or the first taps with ``taps_input``.
   * - ``timebase``
     - —
     - required
     - :class:`~linkelf.core.types.TimeBase`
     - The engine grid.
   * - ``cursor``
     - UI
     - ``0``
     - index into ``taps``
     - Which tap is the cursor. Read by the engine and the loops, not by the filter.
   * - ``taps_input``
     - —
     - ``False``
     - needs a Live adaptation
     - The taps come per UI from :doc:`EqualizerAdaptation <equalizer_adaptation>`.
   * - ``floating_banks``
     - UI
     - ``()``
     - sorted on input, no overlap, inside ``taps``
     - Banks of taps, each ``(start, length)``, ``start`` an index into ``taps``. None: no banks, and nothing selects them.
   * - ``n_fixed``
     - UI
     - ``None``
     - 0 to the first bank's start
     - Length of the fixed part of ``taps``. None: everything before the first bank, or every tap with no banks.
   * - ``noise``
     - —
     - ``()``
     - voltage sources
     - Passed to the linear view. No engine takes it: a time-domain run does not draw it and a statistical run does not weigh
       it, and each raises a :class:`~linkelf.blocks.noise.BlockNoiseNotTakenWarning` and says so in its result's warnings.
   * - ``tap_mask``
     - —
     - derived
     - —
     - Which taps may be non-zero, None with no banks (:func:`~linkelf.core.signal.dsp.taps.tap_mask`).

Noise
-----

It declares none and adds none. Noise that joined upstream passes through the taps, in the time domain as signal does.
Noise declared at the slicer joins after this block (see :doc:`NoiseAdder <noise_adder>`).

Engine views
------------

**Time-domain engine (process view).** A ``"samples"`` chunk in and out. With ``taps_input=True`` it holds input it has no taps
for, and ``observables["input"]`` is the input of the UIs emitted.

**Statistical engine, on a sheet.** A sheet's link reaches the engine as the sheet's setup, which :func:`~linkelf.system.lower.lower`
makes from the link, and an Rx FFE after the sampler (and any ADC) and before the DFE is the sheet's, where the sheet has one; on a
sheet with none it is refused, naming it. Its ``taps`` are the search's own: the search solves them per candidate
(``engines/statistical/search.py``, ``candidate.py``), by ``MMSE``, ``FV-LMS`` or another ``FFE_OPT_METHOD``, and applies them to the
pulse, and :func:`~linkelf.system.run.run_system` gives the taps it chose as the block's (``result.settings``), with a warning naming
the block when it held others. Every other setting is compared with the Rx FFE the sheet's reference link holds (its cursor the
sheet's precursor count, no banks) and one that differs is refused, naming the block, the setting and both values: ``cursor``,
``taps_input``, ``floating_banks`` and ``n_fixed``, and a declared ``noise``.

**Statistical engine, on a link.** Its taps go on the pulse at the decision, and with ``placement="physical"`` the spectra cross its response.

**Linear view.** The DTFT of the taps at the UI spacing, periodic in :math:`f_b`. No engine calls it today; tests do.

**Two-port view.** None.

.. list-table::
   :header-rows: 1
   :widths: 22 30 24 24

   * - Setting
     - ``process``
     - ``linear()``
     - Statistical engine
   * - ``taps``
     - The FIR.
     - The DTFT.
     - On a sheet, the search's own, given back as the block's; held taps that differ are named in a warning. On a link, on the
       pulse at the decision.
   * - ``cursor``
     - No effect in the filter.
     - No effect.
     - On a sheet, refused when it is not the sheet's ``ffe_pre_tap_len``. On a link, where the walk reads the cursor.
   * - ``taps_input``
     - Taps per UI.
     - The first taps.
     - On a sheet, refused (only a time-domain run takes it). On a link, the walk takes ``taps``, the first taps.
   * - ``floating_banks``, ``n_fixed``
     - A sparse filter; refused taps in a gap.
     - No effect: the taps are in h.
     - On a sheet, refused when given (the sheet's Rx FFE has none). On a link, the taps as they are, a gap's zero.

Loop and modes
--------------

Driven by :doc:`EqualizerAdaptation <equalizer_adaptation>`, through ``link.add_route("adapt", "ffe", "taps", latency_ui)``:

- **Off**: the block keeps the taps it was built with.
- **Fixed**: the engine sets ``taps`` before the run, given or solved once from a pulse, in either engine mode.
- **Live**: needs ``taps_input=True`` and closed-loop mode.

In every mode the loop reads ``tap_mask`` and keeps the banks where they are. A solve runs on the taps of the mask alone, and a loop
sends the flat line, so ``ffe_limits`` and ``anchor_taps`` count on that line.

Relation to the standard
------------------------

The Rx FFE of the draft Annex 178A (above). Sheet parameters: ``ffe_pre_tap_len``, ``ffe_post_tap_len``, ``ffe_pre_tap1_max``,
``ffe_post_tap1_max``, ``ffe_tapn_max``, ``N_bf``, ``N_bg``, ``N_f``, ``bmaxg``, ``FFE_OPT_METHOD``.

The reference receiver picks the positions of its floating banks per channel. This block has no such step: ``floating_banks`` is what
a bank in that search would be once found, and ``N_bg``, ``N_bf`` and ``N_f`` bound it through a profile
(:func:`~linkelf.profiles.design.check_bank_limits`), as how many, how long, and the largest post-cursor from the cursor.

Verification switches (``eq-mmse-inverted-limits``, ``eq-floating-bank-search``, ``eq-circular-ffe``). All are on the
solve or on how the statistical engine applies an FFE to a pulse. The block has no solve and filters linearly, so none of them
reaches it.

Validation
----------

Unit tests:

- 60 tests: chunk-size independence, linear view against the process view,
  taps per UI under any cut of input and taps.
- 13 tests: the sampled chain with the pulse.
- 58 tests: with its loop.

Saved results: gate 1: the noiseless stream against the statistical engine's
operators, 2.4e-14 of the peak at worst on 13 cases, including 9 with floating taps.
55 of 55 cases.

19 of 19 cases, on the pulse :math:`1 + r z^{-D}`, r = 0.25, D = 40 UI. A bank on the
reflection leaves its closed form, :math:`r^3 / (1 + r^2)` at D and :math:`-r^2 / (1 + r^2)` at 2 D, 0.0148 and -0.0588 against 0.0147
and -0.0588. A bank elsewhere stays at zero and leaves 0.25. Live LMS and a fit reach the same tap, and across every update the gaps
hold no non-zero tap.

Not modelled
------------

The docstring has no list. From the code:

- tap quantization and range: the taps are ideal numbers, and limits live in the loop;
- a bank that moves during a run: positions are settings;
- the cost of a long delay line in hardware;
- a fractionally spaced FFE (one in the continuous-time path before the sampler may be: :doc:`AnalogFfe <analog_ffe>`);
- an adaptive slicer reference;
- the block's arithmetic: word length and rounding in a hardware FFE.

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import SymbolFFE
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
>>> ffe = SymbolFFE("ffe", [-0.1, 1.0, -0.2], tb, cursor=1)
>>> r = ffe.process(Chunk(np.array([1.0, 0.0, 0.0, 0.0]), 0, tb, "samples", "V"), ffe.init_state(tb, None))
>>> r.out.values.round(12).tolist()
[-0.1, 1.0, -0.2, 0.0]

A bank of one tap on a reflection of 0.25, 5 UI out. It leaves the echo of the known answer, -0.25^2 at 10 UI:

>>> x = np.zeros(11)
>>> x[[0, 5]] = 1.0, 0.25
>>> ffe = SymbolFFE("ffe", [1.0, 0.0, 0.0, 0.0, 0.0, -0.25], tb, floating_banks=((5, 1),), n_fixed=1)
>>> ffe.process(Chunk(x, 0, tb, "samples", "V"), ffe.init_state(tb, None)).out.values.round(12).tolist()
[1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -0.0625]

A tap in a gap is refused:

>>> SymbolFFE("ffe", [1.0, 0.1, 0.0, -0.25], tb, floating_banks=((3, 1),), n_fixed=1)
Traceback (most recent call last):
...
ValueError: ffe: tap 1 is non-zero, outside the fixed part and the floating banks
