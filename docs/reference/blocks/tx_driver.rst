TxDriver
========

:class:`~linkelf.blocks.analog.TxDriver` is in ``linkelf.blocks.analog``.

What it models
--------------

A transmitter output stage: a gain and one pole, or a Bessel-Thomson response, with a compression in its curve slot
where one is given. It sits at the head of the through path in one of
two forms. With ``kind="symbols"`` it is the first block, takes symbols and holds each level for the UI. With
``kind="waveform"`` it follows a :doc:`PamTransmitter <pam_transmitter>`, which then owns the Tx FFE and jitter. Its own noise,
input- or output-referred, it draws itself (the driver half; the Noise section).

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
the link to the time-domain engine: the statistical engine refuses it (:doc:`/guide/time_domain`).

A 1 dB compression point given to :meth:`TransferCurve.compression <linkelf.blocks.stages.TransferCurve.compression>`
(``input_1db_v``) is the static curve's: the input at which the curve itself is 1 dB under the linear gain. A data sheet's P1dB is
usually a tone's, the amplitude at which the tone's fundamental is 1 dB down, which for a tanh is 1.164 times the static point:
divide a tone's figure by 1.164 before giving it. The time domain applies the curve to each sample at the grid's rate, with no
oversampling before it and no filter after it, so what the curve makes above half the sample rate folds back into the band. At
this driver's point (2 % THD at the full swing, after the 45 GHz Bessel-Thomson response) the folded products are 5e-6 of the outer
level (RMS, below :math:`f_b`) at 8 samples per UI, 9e-8 at 16 and none at 32, beside a compression of 4.7 %; what the grid costs
the filter itself is larger, 0.9 %, 0.2 % and 0.04 % against 64 samples per UI. A hard limiter, or a curve on a waveform that
fills the band, folds more.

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
     - Sources at its output, output-referred: drawn after its response and curve, weighed by a walk (the Noise section).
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
   * - ``noise_v_per_rthz``
     - V/√Hz
     - ``0.0``
     - 0 or more; ``kind="waveform"``; keyword only
     - Its own noise, input-referred and flat: through its response and its curve.
   * - ``noise_input_v2_per_hz``
     - V²/Hz
     - ``None``
     - a Psd, a table ``(f_hz, density)`` or a callable; ``kind="waveform"``; keyword only
     - Its own noise, input-referred, a one-sided spectrum, summed with ``noise_v_per_rthz`` into one source.
   * - ``noise_output_v2_per_hz``
     - V²/Hz
     - ``None``
     - a Psd, a table or a callable; keyword only
     - Its own noise, output-referred: the density of the voltage it drives into a matched load (an open-circuit figure is four
       times it), added after its response and its curve.
   * - ``quoted_load``
     - —
     - ``None``
     - :class:`~linkelf.core.signal.analog.driver_circuit.QuotedLoad`; keyword only
     - The load its response and gain were quoted into: 50 ohm per leg, with or without its own C_out on its pad (the twin of a TIA's
       quoted source). A port of another resistance warns; quoted with C_out, a capacitance beside it warns, on its
       output port or on the first shunt element of the piece after it (a package's die pad, a shunt capacitance).

Noise
-----

Its own noise (the driver half), in the forms of a TIA's and a CTLE's:

- **input-referred**, ``noise_v_per_rthz`` (flat) and ``noise_input_v2_per_hz`` (a spectrum), summed into one source,
  ``<name>.input_noise``. It joins the input before the response and the curve, so it is filtered by the response, gain included,
  and compressed with the signal. A driver of symbols has no input voltage and refuses it;
- **output-referred**, ``noise_output_v2_per_hz`` (``<name>.output_noise``) and the sources of ``noise``: the density of the voltage
  the driver drives into a matched load, the waveform's own unit (the :doc:`network section <networks>` after it reads the waveform
  so; a data sheet's open-circuit density is twice the voltage, four times the power). It joins the output after the response and
  the curve, so the curve does not compress it.

The block draws them itself (``realizes_noise``): the time domain draws each on a grid of 4,097 points from 0 to fs / 2 with a shaping
filter of 4,096 points, from the block's own generator, so the driver's noise moves no other block's draws. A statistical walk weighs
them at its output, the input-referred one through the sampled response:

.. math::

   S_{out}(f) = |H(f)|^2 \left(e_n^2 + S_{in}(f)\right) + S_{o}(f),

and its variance at the driver's output is :math:`\int_0^{f_s/2} S_{out}(f)\,df`. With no form given, nothing is drawn and the
driver runs as before, to the bit; :meth:`~linkelf.blocks.analog.TxDriver.quiet` gives the same driver with none; a bypassed driver
draws nothing. With ``sparams`` any form is an error, because a network section realizes no noise.

Once the noise is in the waveform, it moves each edge's crossing by its value over the edge's slope there: a random jitter the run
holds of itself. It is not a second jitter to state on the transmitter.

**Given twice** (:class:`~linkelf.blocks.analog.TxFrontEndDoubleCountWarning`, the rule: either level, never both):
two of its forms on the one block warn when it is built; a :doc:`PamTransmitter <pam_transmitter>`'s noise per symbol
(``noise_rms_v`` or ``snr_tx_db``) with a driver that has noise of its own right after it (its output stage) warns when the link is
built; a voltage noise placed at its input or output beside its own warns at the placement. A driver behind a channel, a separate
chip, is not warned. The warning is a :class:`~linkelf.warn.LevelDoubleCountWarning`, so the one filter that
reaches a CTLE's or a TIA's double count reaches it too.

**Its edge and its C_out, once** (the same warning). A transmitter's own edge (``PamTransmitter.edge``) right before
the driver warns: a driver right after the transmitter is its output stage, whose response already holds that stage's edge, a DAC's
response among it. A driver states the load its response was quoted into (``quoted_load``): quoted with its own C_out on the pad, the
response holds C_out's pole, so a capacitance on its output port (``output_port``, a ``TxPort`` right after it or the source of the
section after it), or on the first shunt element of the piece after it (a ``PackageNetwork``'s die pad, its ball where it is turned
round; a shunt capacitance; a section's first piece's), counts C_out twice and warns; quoted without it, the port is where C_out goes.
A port whose resistance is not the quote's warns too: the response is taken at another load than it was quoted into. The 100G
pluggable's and the SiPh design's drivers state theirs (their ports' 50 and 45 ohm, the pad inside the response).

Engine views
------------

**Time-domain engine (process view).** ``kind="symbols"``: a ``"symbols"`` chunk in, a ``"waveform"`` chunk in V
out, from sample ``chunk.start * M``. ``kind="waveform"``: a waveform in and out. Another kind of chunk is refused. Its own noise as
the Noise section says: the input-referred one before the response, the output-referred ones after the curve.

**Statistical engine, on a sheet.** A sheet's link reaches the engine as the sheet's setup, which :func:`~linkelf.system.lower.lower`
makes from the link. The sheet has no driver block, so a sheet's link that holds one is refused, naming it. The setup keeps ``R_LM`` as a scale on
A_s, so ``rlm`` and ``R_LM`` do different things: ``rlm`` shrinks one eye, and R_LM scales every eye in the
figure of merit. It has no driver gain or pole.

**Statistical engine, on a link.** Behind a :class:`~linkelf.blocks.transmitter.PamTransmitter` (``kind="waveform"``) its response shapes the pulse, and its own noise, referred to its output, joins the walk's noise after it, through what follows it to the sampler. Nothing else of it is on the pulse. As a link's first block (``kind="symbols"``) it has no statistical view: a walk refuses it, naming the block, since they read a transmitter's levels, Tx FFE, noise and jitter from a :class:`~linkelf.blocks.transmitter.PamTransmitter`, and the walk's message names the way round. A ``PamTransmitter`` first, with the driver's ``gain`` as its ``amplitude_v`` and its ``n_levels`` (and, for ``rlm != 1``, ``levels=rlm_levels(n_levels, rlm, rlm_direction=...)``, :func:`~linkelf.core.signal.sources.stimulus.rlm_levels`, its R_LM as a level table), and the driver behind it with ``kind="waveform"`` and ``gain=1`` give the same waveform in the time domain, to the bit, and a walk takes that link. A driver of symbols on a crosstalk path is refused the same way.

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
       (the only kind ``rlm`` acts on) has no statistical view: a walk refuses it. Give the levels to a
       ``PamTransmitter`` first as its level table (``levels=rlm_levels(...)``), the driver behind it as a waveform, or run it in the
       time domain.
   * - ``sparams``
     - Gone: the section runs.
     - Gone: the section gives it.
     - On a sheet, the block is refused. On a link, in the section a walk builds, as in a time-domain run.
   * - ``noise_v_per_rthz``, ``noise_input_v2_per_hz``, ``noise_output_v2_per_hz``, ``noise``
     - Drawn: input-referred before the response, output-referred after the curve.
     - In ``noise``, referred to its output.
     - On a sheet, the block is refused. On a link, weighed at its output, the input-referred part through its sampled response.
   * - ``quoted_load``
     - Read by the link's checks only.
     - Read by the link's checks only.
     - Read by the link's checks only.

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
- Tests: the block alone: its transfer against its own reverse Bessel polynomial and the
  bilinear map, the Gaussian edge of Eq. (93A-46); its noise against e^2 times the integral of :math:`|H|^2` and e_o^2 f_s / 2 in the time
  domain's own draws, the output-referred noise after the curve and the input-referred before it, the ratios by quadrature; with no
  noise the driver as before, to the bit; each setting referring the noise again; the two engines on a minimal link (cursors, noise
  variance); its warnings and refusals; the SiPh design's driver noise into a matched load.
- Tests: the Bessel-Thomson 3 dB down at its bandwidth, its discretized view the
  analog one warped by the bilinear transform, the pole as before to the bit, the refusals; a compression set from its THD has that THD at that swing (by quadrature, not
  the FFT that set it).

Not modelled
------------

From the docstring: anything else a driver does. No Tx FFE or jitter of its own, no asymmetric mismatch (ES_1 != ES_2)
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
