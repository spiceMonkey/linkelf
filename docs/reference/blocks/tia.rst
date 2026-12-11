Tia
===

:class:`~linkelf.blocks.analog.Tia` is in ``linkelf.blocks.analog``.

What it models
--------------

A transimpedance amplifier, first version: a gain and one pole, current in, voltage out. It sits at the start of a
current-input receiver, before the :doc:`Vga <vga>`. What drives it is a network section closed by an
:class:`~linkelf.blocks.network.RxPort` with ``sense="current"``, whose output is in A, or a
:doc:`Photodetector <photodetector>`. Its domain is A in and V out, so a link refuses a voltage before it when it is built.

Model and equations
-------------------

.. math::

   Z_T(s) = \frac{Z_{T0}}{1 + s / (2 \pi f_{bw})} \quad \text{(V/A)},

run as a discrete filter by the bilinear transform (:class:`~linkelf.blocks.linear.RationalFilter`), so the linear view is the frequency
response of the process view. :math:`f_{bw}` is the -3 dB frequency of the analog response. It is given, not derived
from a source impedance. No standard applies.

Input-referred noise of density :math:`i_n` reaches the output as

.. math::

   S_{out}(f) = |Z_T(f)|^2 \, i_n^2.

Knobs
-----

.. block-knobs: Tia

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
   * - ``z_t_ohm``
     - ohm (V/A)
     - ``None``
     - required without ``sparams``
     - Transimpedance at DC.
   * - ``bandwidth_hz``
     - Hz
     - ``None``
     - above 0, below fs / 2; required without ``sparams``
     - The pole.
   * - ``noise_a_per_rthz``
     - A/√Hz
     - ``0.0``
     - 0 with ``sparams``; otherwise not checked
     - Input-referred current noise density, flat.
   * - ``noise``
     - —
     - derived
     - —
     - Stays empty, so placed noise is not declared twice in a link.
   * - ``filter``
     - —
     - derived
     - —
     - The :class:`~linkelf.blocks.linear.RationalFilter`, None with ``sparams``.
   * - ``sparams``
     - —
     - ``None``
     - path or two-port block
     - A measurement of the block.
   * - ``input_port``
     - —
     - ``None``
     - :class:`~linkelf.blocks.network.RxPort`, normally ``sense="current"``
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

Noise
-----

The process view is noiseless. The noise is a declaration: :meth:`~linkelf.blocks.analog.Tia.block_noise` gives a
:class:`~linkelf.core.noise.declarations.BlockNoise` with the source ``<name>.input_noise``, current, flat, at
``Node(name, "input")``, referred to the input. :func:`~linkelf.system.config.configure` places it on the block's output, shaped by
:math:`|Z_T|^2`, through the transfer :attr:`~linkelf.blocks.analog.Tia.transfer`, and every engine then takes it:

.. code-block:: python

   conf = configure(link, profile, noise=NS.NoiseSet(blocks=(tia.block_noise(),)),
                    noise_options={"transfers": {tia.name: tia.transfer}})

Without that declaration ``noise_a_per_rthz`` reaches no run, and no run says so: the block's ``noise`` field is empty, so that the
placed noise is not declared twice, and the warning a run gives for a block's noise it leaves out reads that field.

Without the transfer the placement refuses a current source. The linear view gives the same noise referred to the
output as one voltage source. With ``sparams``, ``noise_a_per_rthz`` is refused: a section realizes no noise, so
declare it at the block after it.

Engine views
------------

**Time-domain engine (process view).** A ``"waveform"`` chunk of unit ``"A"`` in, unit ``"V"`` out. Any other unit is
an error, so a voltage cannot reach the input by mistake; a link refuses it before that, when it is built.

**Statistical engine, on a sheet.** A sheet's link reaches the engine as the sheet's setup, which :func:`~linkelf.system.lower.lower`
makes from the link, and the standard defines no TIA: a sheet's link that holds one is refused, naming it.

**Statistical engine, on a link.** Its response shapes the pulse and the spectrum of a source before it. Its noise reaches a walk as it reaches a time-domain run: placed in the link by :func:`~linkelf.system.config.configure`, as a source carried through what follows it.

**Linear view.** h = Z_T, the discretized filter, in V/A, with the noise referred to the output. No engine calls it
today; tests do.

**Two-port view.** With ``sparams`` and only then. A measured TIA has wave ports, and what drives it is a section's
source, in V or in A. Without it the block has no two-port view and ends a section, and ``input_port`` says what the
section ending at it sees.

.. list-table::
   :header-rows: 1
   :widths: 22 30 24 24

   * - Setting
     - ``process``
     - ``linear()``
     - Statistical engine
   * - ``z_t_ohm``
     - DC gain.
     - DC gain.
     - On a sheet, the block is refused, whatever its settings (the standard defines no TIA). On a link, the gain on the pulse.
   * - ``bandwidth_hz``
     - The pole.
     - The pole.
     - On a sheet, the block is refused. On a link, the pole on the pulse and on a source before it.
   * - ``noise_a_per_rthz``
     - None by itself: it needs the declaration above.
     - One voltage source at the output.
     - On a sheet, the block is refused. On a link, none by itself, as in a time-domain run: with the declaration above, a source
       through :math:`|Z_T|^2` carried through what follows it; without it, left out, and every run says so in its warnings.
   * - ``input_port``
     - Closes the section before it.
     - No effect on the block.
     - On a sheet, the block is refused. On a link, what the section ending at the block sees, as in a time-domain run.

Loop and modes
--------------

No loop drives it. The gain that follows it belongs to the :doc:`Vga <vga>` and its
:doc:`GainControl <gain_control>`.

Relation to the standard
------------------------

The standard defines no TIA.

Validation
----------

Unit tests:

- 62 tests, with :doc:`TxDriver <tx_driver>` and :doc:`Ctle <ctle>`: amperes
  in and volts out, a voltage refused, gain and bandwidth against the analog pole, the settled step, chunk-size
  independence, linear view against the process view, output noise density against the input noise through Z_T, the
  two referred views agree, the placement gives the declared RMS.
- 33 tests: the block with ``sparams`` and ``input_port``.

Not modelled
------------

From the docstring: the frequency shape of real TIA noise (1/f, the f² rise of the input-referred density), shot
noise, noise from the feedback resistor as its own source, input capacitance and source impedance (the bandwidth is
given, not derived), a second pole and peaking, output swing limits and compression, and DC offset.

A negative ``z_t_ohm`` is taken as given: it inverts the link after the photodiode, so the received levels fall as the
symbol rises on the link's own axis; the receiver corrects that polarity in every engine and says so, as the :doc:`DecisionFeedback
<decision_feedback>` page says.

Also: a settable gain (a flat gain is the :doc:`Vga <vga>`'s job) and any supply noise.

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import Tia
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
>>> tia = Tia("tia", tb, z_t_ohm=1e3, bandwidth_hz=40e9, noise_a_per_rthz=12e-12)
>>> round(float(abs(tia.z_t(0.0))), 6)
1000.0
>>> r = tia.process(Chunk(np.full(4, 1e-3), 0, tb, "waveform", "A"), tia.init_state(tb, None))
>>> r.out.unit
'V'
>>> [d.source_id for d in tia.block_noise().resolve([0.0, 1e9], 1e9)[0]]
['tia.input_noise']

A section closed by a current-sensing port gives it its input:

>>> from linkelf.blocks import BoardNetwork, NetworkSection, RxPort
>>> line = BoardNetwork("line", 50.0, 100.0, [0.0, 0.0, 0.0], 0.0064 / 2)
>>> NetworkSection("sec", [line], tb, load=RxPort("tia_in", r_ohm=25.0, sense="current")).output_unit
'A'
