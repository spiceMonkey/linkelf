Ctle
====

:class:`~linkelf.blocks.analog.Ctle` and :class:`~linkelf.blocks.analog.CtleStage` are in ``linkelf.blocks.analog``. Its adapter is
:doc:`CtleAdaptation <ctle_adaptation>`.

What it models
--------------

The continuous-time linear equalizer of the receiver, on the waveform, between the channel (or the VGA) and the
sampler. It is a thin wrapper over :func:`~linkelf.core.signal.analog.filters.ctle_zpk` and :class:`~linkelf.blocks.linear.RationalFilter`, with the family's
settings as knobs. The transfer function is the one the statistical engine uses: ``ctle_zpk`` of the selected setting,
nothing added.

Model and equations
-------------------

One stage, IEEE 802.3 Eq. (93A-22):

.. math::

   H(s) = \frac{g + s / \omega_z}{(1 + s / \omega_{p1})(1 + s / \omega_{p2})}, \qquad g = 10^{g_{DC} / 20}.

The block is the main stage and, with ``shelf``, the low-frequency stage in cascade. In Eq. (93A-22) that stage is
:math:`(10^{g_{DC2}/20} + j f / f_{LF}) / (1 + j f / f_{LF})`, read against the text of Annex 93A. A CL120d
shelf is ``CtleStage(f_lf, f_lf, np.inf, g_dc2)``. A CL120e shelf is ``CtleStage(f_hp_z, f_hp_p)``; its clause is not available to check against, so that form was not read against the text.

In this family :math:`g_{DC}` is the peaking knob: it lowers DC and leaves the high-frequency gain alone, so a stage has
one knob, not two. A flat gain is the VGA's job. :attr:`~linkelf.blocks.analog.Ctle.peaking_db` reads the peaking of a setting,
the largest gain from 0 to :math:`f_b` against the DC gain.

The manual names a setting by that peaking, the height of the response's peak over DC, and gives the standard's :math:`g_{DC}`
beside it. They are different numbers, related through the zero and the poles. With the zero and the first pole
together at :math:`f_b / 4` and the second pole at :math:`f_b` (the form of IEEE 802.3 Table 93-8, the reference designs' CTLE),
:math:`g_{DC}` sets DC against the gain the response would reach at high frequency, and the second pole turns it down near
:math:`f_b / 2` before it gets there: the peak lies 1.85 dB below that gain at :math:`g_{DC}` = -11 dB, 9.15 dB of peaking
(g_DC -11 dB), and the table's settings give 0 to 10.13 dB of peaking (g_DC 0 to -12 dB), whatever :math:`f_b`. With the zero below
the first pole, as in the gallery's example, the response rises by :math:`f_{p1} / f_z` before the second pole turns it down, and
the peaking exceeds :math:`|g_{DC}|`.

The block runs as a discrete filter by the bilinear transform, the statistical engine's operator. A setting that changes
during a run keeps the filter's state (:func:`~linkelf.core.operators.sampled_filters.sos_df2_chunk`). Where the poles stay, as they do
when only :math:`g_{DC}` moves, the output steps at once onto what the new setting gives on the same input, and nothing
rings.

Knobs
-----

Settings go by index (the fields below) or by value: :meth:`~linkelf.blocks.analog.Ctle.with_setting` takes ``index``, ``shelf_index``,
``dc_gain_db``, ``shelf_dc_gain_db``, ``peaking_db`` and ``bypass`` and returns a new block. With a one-value stage
``dc_gain_db`` is a continuous knob. ``peaking_db`` picks the table entry nearest in peaking.

Ctle
~~~~

.. block-knobs: Ctle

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
     - The engine grid. A run on another grid is refused.
   * - ``main``
     - —
     - ``None``
     - :class:`~linkelf.blocks.analog.CtleStage`; required without ``sparams``
     - The main stage, a value or a table per field.
   * - ``shelf``
     - —
     - ``None``
     - :class:`~linkelf.blocks.analog.CtleStage`
     - The low-frequency stage. None: CL93, the main stage alone.
   * - ``index``
     - —
     - ``0``
     - 0 to ``n_settings - 1``
     - Setting of the main stage, 0-based.
   * - ``shelf_index``
     - —
     - ``None``
     - within the shelf's table
     - Setting of the shelf. None: the same as ``index``, or its only setting.
   * - ``setting_input``
     - —
     - ``False``
     - needs a Live loop; refused in a section
     - The main stage's setting comes per UI from :doc:`CtleAdaptation <ctle_adaptation>`.
   * - ``ui0_sample``
     - samples
     - ``None``
     - —
     - The waveform sample of UI 0. None: the engine sets it to the sampling instant of UI 0.
   * - ``noise``
     - —
     - ``()``
     - voltage sources
     - Passed to the linear view. The process view realizes nothing from it, so a run warns.
   * - ``filter``
     - —
     - derived
     - —
     - The :class:`~linkelf.blocks.linear.RationalFilter` of the selected setting, None with ``sparams``.
   * - ``sparams``
     - —
     - ``None``
     - path, two-port block, or a table of them
     - One measurement per setting: ``{index: file}``, or ``{(index, shelf_index): file}`` when ``shelf_index`` is set.
   * - ``input_port``
     - —
     - ``None``
     - :class:`~linkelf.blocks.network.RxPort`
     - The input a section ending at this block sees. Used only when a section ends here.
   * - ``ports``
     - —
     - ``None``
     - 2 or 4, or ``None``
     - How many ports its measured data has per block: 2 is one differential port per side, 4 is the four pins in both modes. ``None`` takes it from the data.
   * - ``port_order``
     - —
     - ``None``
     - indices or named pins
     - Which file ports are (in+, in-, out+, out-), given as indices or as pin names. Detected from the file when not given, and the order used is recorded.
   * - ``discretization``
     - —
     - ``'prewarp'``
     - ``"prewarp"`` or ``"bilinear"``
     - How the analog stages become discrete sections: the bilinear transform prewarped at half the symbol rate, where the response is then exact, or the plain bilinear transform, whose frequency axis is warped (the statistical engine's operator on sampled responses, which a sheet's reference link keeps).

CtleStage
~~~~~~~~~

Each field is one value or one value per setting, and a one-value field holds for every setting. The
``(f_z, f_p1, f_p2, g_dc_db)`` tuples of :func:`~linkelf.engines.statistical.chain.ctle_settings` have this form.

.. block-knobs: CtleStage

.. list-table::
   :header-rows: 1
   :widths: 16 8 14 22 40

   * - Field
     - Unit
     - Default
     - Range
     - Meaning
   * - ``f_zero_hz``
     - Hz
     - required
     - not checked
     - Zero frequency :math:`f_z`. The actual zero sits at :math:`g f_z`.
   * - ``f_pole1_hz``
     - Hz
     - required
     - ``inf`` removes it
     - First pole.
   * - ``f_pole2_hz``
     - Hz
     - ``inf``
     - ``inf`` removes it
     - Second pole.
   * - ``dc_gain_db``
     - dB
     - ``0.0``
     - negative for peaking; not checked
     - DC gain :math:`g_{DC}`.

Noise
-----

It declares none and the process view adds none. The CTLE's noise is not modelled. Receiver noise declared at
``Node("ctle", "input")`` runs through it with the signal, which is how Annex 178A's S_rn reaches the slicer in the
physical bench.

Engine views
------------

**Time-domain engine (process view).** A ``"waveform"`` chunk in and out. With ``bypass=True`` it returns the chunk. With
``setting_input=True`` it holds back input it has no setting for and emits it when the setting arrives: UI k covers the
waveform samples from ``k M + ui0_sample``. Observable ``"setting"``.

**Statistical engine, on a sheet.** A sheet's link reaches the engine as the sheet's setup, which :func:`~linkelf.system.lower.lower`
makes from the link, and the engine searches the CTLE table itself, in ``engines/statistical/search.py``, with the same
``ctle_zpk`` and the same sections. The stages' frequencies are the block's: the mapping table's rows read them into the run (``f_z``,
``f_p1``, ``f_p2``, and the shelf's ``f_HP_PZ``, or ``f_HP_Z`` and ``f_HP_P``). Their DC gains are the search's axes (``g_DC``,
``g_DC_HP``), compared with the sheet's and refused, naming the setting, when they differ; ``index`` and ``shelf_index`` are the
search's own, set again at every candidate; a bypassed CTLE is refused, since the run would take the sheet's whatever the bypass says. :func:`~linkelf.system.run.run_system` gives the setting the search chose as the block's own
(``result.settings``, and ``result.link`` at it).

**Statistical engine, on a link.** The setting the block holds shapes the pulse by its sampled form, and the spectrum of a source before it by its analytical H(f).

**Linear view.** The discretized filter, what the process view does; h = 1 when bypassed. Its note states the
discretization error. No engine calls it today; tests do.

**Two-port view.** With ``sparams`` and only then. :meth:`~linkelf.blocks.analog.Ctle.with_setting` moves along the table without reading a file
again, the section is cascaded with the setting it finds when it is built, and a setting the table does not have is an
error. Without ``sparams`` the block has no two-port view and ends a section.

.. list-table::
   :header-rows: 1
   :widths: 22 30 24 24

   * - Setting
     - ``process``
     - ``linear()``
     - Statistical engine
   * - ``main``, ``shelf``
     - The stages.
     - The stages.
     - On a sheet, the stages' frequencies are the block's, read into the run by the mapping table's rows; their DC gains, the
       search's axes, are compared with the sheet's ``g_DC`` and ``g_DC_HP`` and refused, naming the setting, when they differ. On a
       link, the stages of the setting held: the pulse by their sampled form, a source's spectrum by H(f).
   * - ``index``, ``shelf_index``
     - The selected setting.
     - The selected setting.
     - On a sheet, the search's own (over ``g_DC``, and ``g_DC_HP`` for a shelf with a setting of its own), set again at every
       candidate and given back as the block's. On a link, the setting held.
   * - ``bypass``
     - A through.
     - h = 1.
     - On a sheet, refused: the run would take the sheet's CTLE whatever the bypass says. On a link, a through.
   * - ``setting_input``
     - Setting per UI.
     - The first setting.
     - On a sheet, refused when set (only a time-domain run reads it). On a link, no effect: the walk takes the setting the block
       holds, as with no loop.
   * - ``discretization``
     - The sections.
     - The sections.
     - On a sheet, refused when it is not the sheet's reference link's (the bilinear transform). On a link, the sections the block
       runs, as the time domain does.

Loop and modes
--------------

Driven by :doc:`CtleAdaptation <ctle_adaptation>`, through ``link.add_route("loop", "ctle", "setting", latency_ui)``:

- **Off**: the CTLE keeps its own setting, or is bypassed.
- **Fixed**: the engine sets ``index`` before the run, in either engine mode.
- **Live**: needs ``setting_input=True``, a CTLE that is not bypassed, and closed-loop mode.

Selecting the best setting is not this block's work: it provides knobs. The search of 93A.1.6 is the statistical
engine's for now.

Relation to the standard
------------------------

The receiver equalizer of 93A.1.4.3, Eq. (93A-22), searched in 93A.1.6. Sheet parameters: ``g_DC``, ``f_z``, ``f_p1``,
``f_p2``, ``g_DC_HP``, ``f_HP_PZ``, ``f_HP_Z``, ``f_HP_P``, ``CTLE_type`` (CL93, CL120d, CL120e), ``G_Qual`` and
``G2_Qual``. The block holds each type of the sheet's table.

A setting with no second pole has :math:`f_{p2}` infinite. In the figure of merit (93A-36) no term depends on the absolute level
after the CTLE. That is a property of the search, not of this block.

Verification switches (``noise-ctle-first-element``, ``noise-srn-ctf-cl120e``). Both are on the statistical engine's receiver-noise path, which takes the setting evaluated, with its shelf (:func:`~linkelf.engines.statistical.noise.rx_noise_ctf`). Blocks
always use the selected setting's terms.

Validation
----------

Unit tests:

- 62 tests, with :doc:`Tia <tia>` and :doc:`TxDriver <tx_driver>`: exactly the
  family's filter, every type of the engine's table, the engine's tuples as they are, settings by index and by value,
  peaking, chunk-size independence, linear view against the process view, bypass, the setting per UI with nothing ringing.
- 33 tests: a table of measurements per setting.
- 58 tests: with its loop.

Saved results:

- 16 of 16 cases. At 32 samples per UI the bilinear CTLE is within
  0.0087 dB and 0.16 degrees of the analog response up to :math:`f_b`.
- 55 of 55 cases. A setting change: output against the new setting's own
  output, 5.3e-16 V.

Not modelled
------------

From the docstring: the CTLE's noise, and its output swing limits and compression. Real silicon's pole and zero movement
with the setting is there only if the table says so. A real circuit's step on a setting change has a settling time of
its own, which is not modelled.

Also: a Live change of the shelf's setting, and DC offset.

Example
-------

>>> from linkelf.core.types import TimeBase
>>> from linkelf.blocks import Ctle, CtleStage
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
>>> c = Ctle("ctle", tb, CtleStage(10.625e9, 26.5625e9, 53.125e9, (-9.0, -6.0, -3.0, 0.0)), index=1)
>>> c.dc_gain_db, c.with_setting(index=3).dc_gain_db, c.with_setting(dc_gain_db=-9.0).index
(-6.0, 0.0, 0)
>>> bool(c.with_setting(index=0).peaking_db > c.peaking_db > c.with_setting(index=3).peaking_db)
True
>>> c.with_setting(bypass=True).linear([1e9]).h.tolist()
[(1+0j)]

Gallery: :ref:`sphx_glr_auto_examples_filters_plot_ctle_family.py`,
:ref:`sphx_glr_auto_examples_td_plot_ctle_discretization.py`.
