PackagedChannel
===============

:class:`~linkelf.blocks.channel.PackagedChannel` and :class:`~linkelf.blocks.channel.RxFilter` are in ``linkelf.blocks.channel``.
:func:`~linkelf.system.reference.packaged_channel` builds one from a sheet.

What it models
--------------

The channel of IEEE 802.3 Annex 93A: a measured channel with its boards and packages, closed by the die terminations, with the
transmitter's edge and the receiver's filter on the path's transfer function. A channel is several paths at once, the through path
and its crosstalk paths, so it is a :class:`~linkelf.blocks.channel.Channel`. Each path is one
:class:`~linkelf.blocks.network.NetworkSection`, with the file, the boards and the packages as separate blocks that cascade first and
convert once. The block on the through path is that path's section. Each crosstalk path is another block of the same
class, on the path of its own transmitter.

The channel holds the crosstalk data, and the link holds the paths. :meth:`~linkelf.blocks.channel.Channel.add_crosstalk` puts one
aggressor path on a link per crosstalk network, each joining the through path at a named block. Each path is cascaded by itself.

Model and equations
-------------------

On one path, with the blocks of the path in signal order, the cascade is

.. math::

   S = S_{\mathrm{pkg,Tx}} \star \left(S_{\mathrm{brd,Tx}} \star S_{\mathrm{file}} \star S_{\mathrm{brd,Rx}}\right) \star S_{\mathrm{pkg,Rx}},

where the boards and the file are one :class:`~linkelf.blocks.network.NetworkGroup` with the reflections of the group scaled by
:math:`\kappa_1`, :math:`\kappa_2`. The star product is associative as mathematics and not bit for bit, so the grouping is part of
the definition: this is the order in which Annex 93A assembles a channel. The same blocks in a row, left folded, agree with this to
6.5e-16 of the largest term. That cascade is closed by the die terminations, Eq. (93A-18), once:

.. math::

   H(f) = H_t(f)\, \frac{S_{21} (1 - \Gamma_t)(1 + \Gamma_r)}{1 - S_{11}\Gamma_t - S_{22}\Gamma_r - S_{21} S_{12} \Gamma_t \Gamma_r + S_{11} S_{22} \Gamma_t \Gamma_r}\;
          H_r(f)\, H_{\mathrm{preset}}(f).

:math:`H_t` is the Gaussian edge of Eq. (93A-46), held by the source port (:class:`~linkelf.blocks.network.GaussianEdge`). :math:`H_r` is
:class:`~linkelf.blocks.channel.RxFilter`: the Butterworth filter of Eq. (93A-20), a Bessel-Thomson filter, and a raised-cosine band
limit, each only if the sheet uses it. :math:`H_{\mathrm{preset}}` is a package's Tx FFE preset, when the sheet gives one. The process
view is one FIR of this H(f), with the steps of :func:`~linkelf.core.signal.analog.network.impulse_of_response`.

H_r is a factor of H(f), and not a block after the section, because a block of its own would be a second FIR, cut by a threshold of its
own. One FIR is what the standard's transfer function is. Every crosstalk path has the same H_t and H_r.

The amplitudes are not here. A_v, A_fe and A_ne are the transmitters' ``amplitude_v``, so a path's FIR is a unit-amplitude response.

**Package case.** ``package_lengths_mm`` holds, per kind of path, one row of package segment lengths per package case. ``package_case``
picks the row and cascades the section again, from the same blocks, so no file is read again. A crosstalk path has the knob too, so
a package case on a link is a set of settings (:func:`~linkelf.system.reference.package_case_settings`), which also holds the amplitudes
of that case.

**A design's own part.** :meth:`~linkelf.blocks.channel.PackagedChannel.with_network` puts another block in the place of the network of its
name, on the path or inside the group.

Knobs
-----

.. block-knobs: PackagedChannel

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
   * - ``through``
     - —
     - required
     - two-port blocks
     - The path's networks in signal order: the Tx package, the group, the Rx package.
   * - ``crosstalk``
     - —
     - ``()``
     - :class:`~linkelf.blocks.channel.Crosstalk`
     - The same for each crosstalk path, with its kind.
   * - ``blocks``
     - —
     - derived
     - —
     - ``through`` at the package case: what the section cascades.
   * - ``timebase``
     - —
     - ``None``
     - required, keyword
     - The engine grid.
   * - ``source``
     - —
     - ``None``
     - :class:`~linkelf.blocks.network.TxPort`
     - The Tx die, with the edge. None: matched, for a sheet with no package.
   * - ``load``
     - —
     - ``None``
     - :class:`~linkelf.blocks.network.RxPort`
     - The Rx die.
   * - ``f_hz``
     - Hz
     - ``None``
     - increasing
     - The grid. None: the file's.
   * - ``f_step_hz``
     - Hz
     - ``10000000.0``
     - above 0
     - As :class:`~linkelf.blocks.network.NetworkSection`.
   * - ``rules``
     - —
     - ``ResponseRules()``
     - :class:`~linkelf.core.signal.analog.network.ResponseRules`
     - How H(f) leaves its grid. Its two truncation fields follow the knobs below.
   * - ``block_len``
     - samples
     - ``None``
     - positive integer
     - As :class:`~linkelf.blocks.linear.ConvolutionFIR`.
   * - ``noise``
     - —
     - ``()``
     - —
     - A section realizes none.
   * - ``kind``
     - —
     - ``'thru'``
     - ``"thru"``, ``"fext"``, ``"next"``
     - Which path this is, so which lengths it takes.
   * - ``package_case``
     - —
     - ``0``
     - a row of ``package_lengths_mm``
     - Which package case, 0-based. A knob.
   * - ``package_lengths_mm``
     - mm
     - ``None``
     - ``{"thru", "fext", "next", "rx"}``, each cases by segments
     - None: each package keeps its ``length_mm``.
   * - ``rx_filter``
     - —
     - ``None``
     - :class:`~linkelf.blocks.channel.RxFilter`
     - H_r, in the path's FIR.
   * - ``tx_ffe_presets``
     - —
     - ``None``
     - one row per package case
     - A package's Tx FFE preset, on top of H_r.
   * - ``f_baud_hz``
     - Hz
     - ``None``
     - above 0
     - The rate of the preset. None: 1 / UI.
   * - ``truncation_threshold``
     - —
     - ``0.001``
     - above 0
     - Of the FIR. A knob.
   * - ``truncation_length_ui``
     - UI
     - ``None``
     - above 0
     - A length limit of the FIR. A knob.
   * - ``ports``
     - —
     - ``None``
     - 2, 4
     - As :class:`~linkelf.blocks.network.NetworkSection`.
   * - ``wrapped_precursor``
     - —
     - ``'keep'``
     - ``"keep"``, ``"fold"``
     - A sheet's channel keeps its record as the inverse transform gives it, cut at the threshold, so a sheet's figures
       stay to the bit; ``"fold"`` asks for a section's fold of a precursor that wraps.
   * - ``response``
     - —
     - derived
     - —
     - The cascade, and H(f) with H_r and the preset.
   * - ``impulse``
     - —
     - derived
     - —
     - The FIR, with the levels of its response step.
   * - ``fir``
     - —
     - derived
     - —
     - What the process view runs.

RxFilter
~~~~~~~~

Not a block: settings a channel holds, read on one grid.

.. block-knobs: RxFilter

.. list-table::
   :header-rows: 1
   :widths: 16 8 14 22 40

   * - Field
     - Unit
     - Default
     - Range
     - Meaning
   * - ``butterworth_hz``
     - Hz
     - ``None``
     - above 0
     - Corner of the fourth-order Butterworth filter. None: not used.
   * - ``bessel_hz``
     - Hz
     - ``None``
     - above 0
     - 3 dB frequency of the Bessel-Thomson filter. None: not used.
   * - ``bessel_order``
     - —
     - ``4``
     - positive integer
     - Its order.
   * - ``rc_start_hz``
     - Hz
     - ``None``
     - above 0
     - Start of the raised-cosine band limit. None: not used.
   * - ``rc_end_hz``
     - Hz
     - ``None``
     - above ``rc_start_hz``
     - Its end.

Noise
-----

A section realizes no noise, and neither does this. The loss of the channel has none here, and noise declared on a member or placed
inside a path is refused. Noise after the block, at ``Node("channel", "output")``, joins as an adder.

Engine views
------------

**Time-domain engine (process view).** As :class:`~linkelf.blocks.network.NetworkSection`: one FIR by overlap-save, a waveform in and a
waveform out. A run reports its truncation like any section's. :meth:`Link.with_sections <linkelf.blocks.link.Link.with_sections>` leaves
it as it is: it stands on the link as a section already.

**Statistical engine, on a sheet.** A sheet's link reaches the engine as the sheet's setup, which :func:`~linkelf.system.lower.lower`
makes from the link: the block is compared with what the sheet's reader gives, as a whole, and refused when it differs; its file is
the one the run opens (unless other files are given, which are compared with it); and the setup assembles the same path from its
own records.

**Statistical engine, on a link.** Its FIR shapes the pulse, and it carries what the sheet says through the receiver's noise path.

**Linear view.** H(f) as above, moved by ``rules`` onto any other grid.

**Two-port view.** None: this is the result of a cascade. Its members have them, and ``response.s`` is the cascade.

.. list-table::
   :header-rows: 1
   :widths: 24 76

   * - Field
     - Effect
   * - ``package_case``
     - Cascades again from the same blocks.
   * - ``rx_filter``, ``tx_ffe_presets``
     - Factors of H(f), in the one FIR.
   * - ``truncation_threshold``, ``truncation_length_ui``
     - Cut the FIR again; H(f) stays.

Loop and modes
--------------

No loop drives it. A package case is a setting between runs, not during one.

Relation to the standard
------------------------

Annex 93A: the path of 93A.1.4, the package and board models of 93A.1.2 and 93A.1.3, the conversion of Eq. (93A-18), H_t of Eq.
(93A-46) and H_r with Eq. (93A-20). The sheet's parameters reach it through the rows of the role ``channel`` of the mapping table
(:data:`~linkelf.system.table.SHEET_BINDINGS`).

Validation
----------

- A channel built from a sheet alone, through and crosstalk paths, with and without boards, against the statistical engine's own
  assembly: the cascade, H(f), and the FIR times the amplitude, each equal bit for bit. The same blocks in a row are within 6.5e-16.
- Tests: the group, the edge, the filter, the package case, the crosstalk paths, both modes, a design's own
  network, a link written out and read back.
- Tests: the sheet's reader through a profile, the structure, what a sheet's switches do, the choice of a
  search as settings, what ``configure`` finds.
- Tests: a run against the bench's link, on one quick case by default and on the 13 bench cases with
  ``-m e2e``: the same symbols, decisions and error counts, and the waveforms within 1e-13 of the peak.

Not modelled
------------

From the docstring: crosstalk through one network, a file with more than one pair per side, the common-mode waveform on the path, and
a Tx FFE preset's own noise.

Also: a calibration path, which is a declared noise, not a crosstalk path, and a time-domain input, which has no network to cascade.

Example
-------

>>> import numpy as np
>>> from linkelf.blocks import BoardNetwork, PackagedChannel, PackageNetwork, RxFilter, RxPort, TxPort
>>> from linkelf.core.types import TimeBase
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
>>> tx = PackageNetwork("tx_package", 12.0, 95.0, [0.0, 1e-3, 1e-4], 0.006)
>>> line = BoardNetwork("line", 100.0, 100.0, [0.0, 1e-3, 1e-4], 0.006)
>>> rx = PackageNetwork("rx_package", 12.0, 95.0, [0.0, 1e-3, 1e-4], 0.006, flip=True)
>>> lengths = {"thru": np.array([[5.0], [30.0]]), "rx": np.array([[5.0], [30.0]])}
>>> ch = PackagedChannel("channel", (tx, line, rx), source=TxPort("tx_die", r_ohm=50.0), load=RxPort("rx_die", r_ohm=50.0), timebase=tb,
...                 f_hz=np.linspace(0.0, 100e9, 501), package_lengths_mm=lengths, rx_filter=RxFilter(butterworth_hz=40e9))
>>> long = ch.with_settings(package_case=1)
>>> long.through[0].length_mm.tolist(), long.through[1] is ch.through[1]
([30.0], True)
>>> bool(abs(long.linear([26e9]).h[0]) < abs(ch.linear([26e9]).h[0]))
True
