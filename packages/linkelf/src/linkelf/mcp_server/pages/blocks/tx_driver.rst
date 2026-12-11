TxDriver
========

:class:`~linkelf.blocks.analog.TxDriver` is in ``linkelf.blocks.analog``.

What it models
--------------

A transmitter output stage: a gain and one pole, or a Bessel-Thomson response, with a compression in its curve slot
where one is given. It sits at the head of the through path in one of
two forms. With ``kind="symbols"`` it is the first block, takes symbols and holds each level for the UI. With
``kind="waveform"`` it follows a :doc:`PamTransmitter <pam_transmitter>`, which then owns the Tx FFE, noise and
jitter.

Model and equations
-------------------

.. math::

   H(s) = \frac{g}{1 + s / (2 \pi f_{bw})}

run as a discrete filter by the bilinear transform (:class:`~linkelf.blocks.linear.RationalFilter`), so the linear view is the frequency
response of the process view. With ``response="bessel-thomson"`` the pole is replaced by a Bessel-Thomson low-pass of order N
(``response_order``, 4 by default) set by its -3 dB frequency,

.. math::

   H(s) = g\,\frac{\theta_N(0)}{\theta_N(s\,x_N / (2 \pi f_{bw}))},

with :math:`\theta_N` the reverse Bessel polynomial and :math:`x_N` the prototype's -3 dB frequency in units of its scale (2.1139 for
the fourth order, :func:`~linkelf.core.operators.filters.bessel_thomson_3db_scale`), so that :math:`|H|^2 = g^2 / 2` at
:math:`f_{bw}`: the maximally flat group delay a linear EML driver's response is modelled by (a data sheet's 45 to 48 GHz), as the
reference receivers of the optical clauses take a fourth-order one.

**Compression.** A driver's nonlinearity goes in its curve slot, on its output
(:meth:`~linkelf.blocks.base.Block.with_curve`): a tanh, y = L tanh(x / L) (:class:`~linkelf.core.operators.transfer_curves.TanhCompression`),
fitted to a 1 dB point or a third-order intercept (:meth:`TransferCurve.compression <linkelf.blocks.stages.TransferCurve.compression>`)
or to a data sheet's total harmonic distortion at full swing (:meth:`TransferCurve.compression_from_thd
<linkelf.blocks.stages.TransferCurve.compression_from_thd>`): the harmonics' RMS over the fundamental's for a tone of peak A at the
curve's input, a function of A / L alone (:func:`~linkelf.core.operators.transfer_curves.tanh_thd`, about (A / L)^2 / 12 for a small
swing). A linear EML driver's 2 % puts the full swing at 0.505 of the limit, its 4 % at about 0.74. A curve that is not linear sends
the link to the statistical engine's pattern path.

With ``kind="symbols"``, g is the output swing: the outer levels settle at plus and minus g, peak to peak 2 g.
With ``kind="waveform"``, g is a gain in V/V; a negative one is taken as given, an inverting stage, so the link's cursor is
negative; the receiver corrects that polarity in every engine and says so, as the :doc:`DecisionFeedback <decision_feedback>` page
says.

R_LM moves the PAM4 levels, the outer ones staying at plus and minus 1
(:func:`~linkelf.core.signal.sources.stimulus.rlm_levels`):

.. math::

   \text{levels} = [-1, -ES, ES, 1], \qquad
   ES = \frac{R_{LM}}{3} \ (\text{"inner-in"}), \qquad ES = \frac{2 - R_{LM}}{3} \ (\text{"inner-out"}).

Both directions give the same :math:`R_{LM} = \min(3 ES, 2 - 3 ES)`. Annex 93A uses R_LM only as a scale on the
signal amplitude (93A.1.6 c), :math:`A_s = R_{LM} h^{(0)}(t_s) / (L - 1)`, read against the standard's text. It does not
say how the levels sit. The measurement definition in clause 120D is not available to check against, so the
level placement is unverified and the default direction is provisional.

Knobs
-----

.. block-knobs: TxDriver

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
     - The engine grid.
   * - ``bandwidth_hz``
     - Hz
     - ``None``
     - above 0, below fs / 2; required without ``sparams``
     - The -3 dB frequency of the analog response: the pole's, or the Bessel-Thomson's.
   * - ``gain``
     - V or V/V
     - ``1.0``
     - not checked
     - Peak level for ``kind="symbols"``, gain for ``kind="waveform"``.
   * - ``kind``
     - —
     - ``'symbols'``
     - ``"symbols"``, ``"waveform"``
     - What it takes.
   * - ``n_levels``
     - —
     - ``4``
     - 4 for ``rlm != 1``
     - ``kind="symbols"`` only, and then held equal to its lane's other blocks: :func:`~linkelf.system.config.configure` refuses a lane whose blocks disagree on it.
   * - ``rlm``
     - —
     - ``1.0``
     - above 0, at most 1
     - Level separation mismatch ratio, ``kind="symbols"`` only.
   * - ``rlm_direction``
     - —
     - ``'inner-in'``
     - ``"inner-in"``, ``"inner-out"``
     - Where the mismatch moves the inner levels. ``"inner-out"`` is the direction of a compressing driver.
   * - ``noise``
     - —
     - ``()``
     - voltage sources
     - Passed to the linear view. The process view realizes nothing from it, so a run warns.
   * - ``filter``
     - —
     - derived
     - —
     - The :class:`~linkelf.blocks.linear.RationalFilter`, None with ``sparams``.
   * - ``sparams``
     - —
     - ``None``
     - path or two-port block; needs ``kind="waveform"``
     - A measurement of the block.
   * - ``output_port``
     - —
     - ``None``
     - :class:`~linkelf.blocks.network.TxPort`
     - The source a section starting after this block sees. Used only when a section starts here.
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
   * - ``response``
     - —
     - ``'pole'``
     - ``"pole"``, ``"bessel-thomson"``; keyword only
     - The analog response's form at ``bandwidth_hz``. ``"pole"`` is the block as before, to the bit.
   * - ``response_order``
     - —
     - ``4``
     - 1 or more; keyword only
     - The Bessel-Thomson's order, with ``response="bessel-thomson"``.

Noise
-----

It declares none of its own, and the process view adds none. Tx noise and jitter stay in
:doc:`PamTransmitter <pam_transmitter>`. Noise placed by :func:`~linkelf.blocks.noise.place_noise` at this block's input or output is
carried by the chain. With ``sparams`` a declared source is an error, because a network section realizes no noise.

Engine views
------------

**Time-domain engine (process view).** ``kind="symbols"``: a ``"symbols"`` chunk in, a ``"waveform"`` chunk in V
out, from sample ``chunk.start * M``. ``kind="waveform"``: a waveform in and out. Another kind of chunk is refused.

**Statistical engine, on a sheet.** A sheet's link reaches the engine as the sheet's setup, which :func:`~linkelf.system.lower.lower`
makes from the link. The sheet has no driver block, so a sheet's link that holds one is refused, naming it. The setup keeps ``R_LM`` as a scale on
A_s, so ``rlm`` and ``R_LM`` do different things: ``rlm`` shrinks one eye, and R_LM scales every eye in the
figure of merit. It has no driver gain or pole.

**Statistical engine, on a link.** Behind a :class:`~linkelf.blocks.transmitter.PamTransmitter` (``kind="waveform"``) its response shapes the pulse. Nothing else of it is on the pulse. As a link's first block (``kind="symbols"``) it has no statistical view: the pattern path and a walk refuse it, naming the block, since they read a transmitter's levels, Tx FFE, noise and jitter from a :class:`~linkelf.blocks.transmitter.PamTransmitter`, and the walk's message names the way round. A ``PamTransmitter`` first, with the driver's ``gain`` as its ``amplitude_v`` and its ``n_levels`` (and, for ``rlm != 1``, ``levels=rlm_levels(n_levels, rlm, rlm_direction=...)``, :func:`~linkelf.core.signal.sources.stimulus.rlm_levels`, its R_LM as a level table), and the driver behind it with ``kind="waveform"`` and ``gain=1`` give the same waveform in the time domain, to the bit, and a walk takes that link. A driver of symbols on a crosstalk path is refused the same way.

**Linear view.** The discretized filter; for ``kind="symbols"`` also the hold, so the input is one level per UI.
With ``rlm != 1`` it raises ``NotImplementedError`` and ``views`` leaves it out. No engine calls it today; tests do.

**Two-port view.** With ``sparams`` and only then: the block then offers ``two_port`` alone and joins the adjacent
section. Without it, the block has no two-port view and ends a section, and ``output_port`` says what a section
starting after it sees.

.. list-table::
   :header-rows: 1
   :widths: 22 30 24 24

   * - Setting
     - ``process``
     - ``linear()``
     - Statistical engine
   * - ``bandwidth_hz``, ``response``, ``response_order``
     - The pole, or the Bessel-Thomson.
     - The same.
     - On a sheet, the block is refused, whatever its settings (the sheet has no driver; bypassed, it counts for none). On a link,
       the response on the pulse, behind a transmitter (``kind="waveform"``).
   * - ``gain``
     - Swing or gain.
     - In h.
     - On a sheet, the block is refused (the sheet's swing is ``A_v``). On a link, the gain on the pulse, behind a transmitter.
   * - ``rlm``, ``rlm_direction``
     - Move the levels.
     - Refused for ``rlm != 1``.
     - On a sheet, the block is refused (the sheet's ``R_LM`` is a scale on A_s, not a level). On a link, a driver of symbols
       (the only kind ``rlm`` acts on) has no statistical view: the pattern path and a walk refuse it. Give the levels to a
       ``PamTransmitter`` first as its level table (``levels=rlm_levels(...)``), the driver behind it as a waveform, or run it in the
       time domain.
   * - ``sparams``
     - Gone: the section runs.
     - Gone: the section gives it.
     - On a sheet, the block is refused. On a link, in the section a walk builds, as in a time-domain run.

Loop and modes
--------------

No loop drives it.

Relation to the standard
------------------------

The standard has ``R_LM`` as a scale on A_s only (93A.1.6 c). It has no driver block, and gain and pole have no counterpart there. A
moved level changes one eye, not A_s, so this block's eyes differ from that readout.

Validation
----------

Unit tests:

- 62 tests, with :doc:`Tia <tia>` and :doc:`Ctle <ctle>`: R_LM levels known
  answers, both directions, the measured ratio and the middle eye, settled levels at the swing, chunk-size
  independence, linear view against the process view, the same waveform alone and behind a transmitter.
- 33 tests: the block with ``sparams`` and ``output_port``.
- Tests: the Bessel-Thomson 3 dB down at its bandwidth, its discretized view the
  analog one warped by the bilinear transform, the pole as before to the bit, the refusals; a compression set from its THD has that THD at that swing (by quadrature, not
  the FFT that set it).

Not modelled
------------

From the docstring: anything else a driver does. No Tx FFE, noise or jitter of its own, no asymmetric mismatch (ES_1 != ES_2)
or level skew (R_LM moves the PAM levels, it is not a transfer curve), no rise-fall asymmetry. Without ``output_port`` or
``sparams``, no output impedance and no back-reflection. A compression other than a tanh is a curve of points
(:meth:`TransferCurve.from_points <linkelf.blocks.stages.TransferCurve.from_points>`).

Also: a swing that depends on the Tx FFE setting, supply limits on the swing, and any level mismatch with
``kind="waveform"``, which is refused because a waveform carries no levels to move.

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import TxDriver
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
>>> tx = TxDriver("tx", tb, bandwidth_hz=60e9, gain=0.4)
>>> r = tx.process(Chunk(np.array([3, 0]), 5, tb, "symbols", ""), tx.init_state(tb, None))
>>> r.out.start, r.out.n, r.out.unit
(80, 32, 'V')
>>> sorted(TxDriver("tx", tb, bandwidth_hz=60e9, rlm=0.95).views)
['process']
>>> from linkelf.blocks.stages import TransferCurve
>>> drv = TxDriver("drv", tb, bandwidth_hz=45e9, kind="waveform", response="bessel-thomson").with_curve(
...     TransferCurve.compression_from_thd(thd=0.02, amplitude_v=0.33, source="2 % THD at full swing"))
>>> round(0.33 / drv.transfer_curve.curve.limit, 3)
0.505
