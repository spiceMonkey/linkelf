Vga
===

:class:`~linkelf.blocks.gain.Vga` is in ``linkelf.blocks.gain``. Its adapter is :doc:`GainControl <gain_control>`.

What it models
--------------

A variable gain amplifier on the waveform, normally right after the TIA. It sets how large the signal is
at the ADC's fixed range. It models gain, bandwidth and noise. The ADC is what clips.

Chain inside the block: input noise, gain, bandwidth, output noise. A curve given to the block (``with_curve``) bends the signal and
the input noise, and the output noise joins after it. Whether it is bypassed is a system configuration
choice: ``bypass=True`` keeps the block, so the block names and the seeded streams of every other block stay as
they were.

Model and equations
-------------------

A requested gain is limited to the range, then rounded to the step on a grid that starts at ``gain_min_db``, or at 0 dB
when that is infinite (:func:`~linkelf.core.signal.analog.vga.vga_gain`). A ``gain_max_db`` off the grid is replaced by the last
grid point below it. The realized gain G is what the chain uses and what results report:

.. math::

   g = 10^{G / 20}, \qquad H(s) = \frac{g}{1 + s / (2 \pi f_{bw})},

with one real pole by the bilinear transform, or flat with ``bandwidth_hz=None``.

Referred to the VGA's input, an ADC of full scale F and clip backoff b behind this gain has clip level and step

.. math::

   CL = \frac{F \, 10^{-b / 20}}{g}, \qquad \mathrm{LSB} = \frac{2 F}{g (2^N - 1)}.

The clip rule redone for every setting is therefore an ideal VGA in front of a fixed range: at b = 0, with
:math:`g = F / CL_{rule}`, the LSB at the VGA's input does not depend on F. The rule and a fixed ADC range are two
settings of one chain. With a backoff the solved gain puts the rule's level on the clip level, so the clip
probability stays the rule's and the LSB at the VGA's input is larger by the backoff. No standard defines a VGA.

Knobs
-----

.. block-knobs: Vga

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
   * - ``gain_db``
     - dB
     - ``0.0``
     - any; limited and rounded
     - The requested gain.
   * - ``gain_min_db``
     - dB
     - ``-inf``
     - not above ``gain_max_db``
     - Lower limit, closed. Infinite: no limit.
   * - ``gain_max_db``
     - dB
     - ``inf``
     - not below ``gain_min_db``
     - Upper limit, closed.
   * - ``gain_step_db``
     - dB
     - ``0.0``
     - not negative
     - Gain step. 0: continuous.
   * - ``bandwidth_hz``
     - Hz
     - ``None``
     - positive
     - One real pole. None: flat.
   * - ``noise_declared``
     - —
     - ``()``
     - voltage declarations or :class:`~linkelf.core.noise.declarations.BlockNoise` on this block; empty with ``sparams``
     - Noise realized here, see Noise.
   * - ``gain_input``
     - —
     - ``False``
     - needs a Live gain control; refused in a section
     - The gain comes per UI from :doc:`GainControl <gain_control>`.
   * - ``ui0_sample``
     - samples
     - ``None``
     - —
     - The waveform sample of UI 0. None: the engine sets it to the sampling instant of UI 0.
   * - ``n_fft``
     - samples
     - ``4096``
     - positive integer
     - Shaping-filter length of the noise streams.
   * - ``setting``
     - —
     - derived
     - —
     - :class:`~linkelf.core.signal.analog.vga.VgaGain`: realized gain, request, whether the range cut it.
   * - ``sos``
     - —
     - derived
     - —
     - The bandwidth's sections.
   * - ``notes``
     - —
     - derived
     - —
     - Assumptions made while resolving the noise.
   * - ``sparams``
     - —
     - ``None``
     - path, two-port block, or ``{gain_db: file}``
     - A measurement per gain. A single one is the table of the present gain.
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

Noise
-----

``noise_declared`` takes declarations (:func:`~linkelf.core.noise.devices.vga_noise`, or
:class:`~linkelf.core.noise.declarations.NoiseDeclaration` and :class:`~linkelf.core.noise.declarations.BlockNoise`), each on
this block's ``"input"`` or ``"output"`` node and referred to that same side. They are realized here, so a bypassed
VGA has none, and input-referred noise follows the gain in force. Input noise goes through the gain and the bandwidth;
output noise joins after them.

The linear view carries the sources referred to the output at the realized gain (``vga.linear(f).noise``). Noise placed by
:func:`~linkelf.blocks.noise.place_noise` at the VGA's nodes also works, and it stays when the VGA is bypassed. With ``sparams``,
``noise_declared`` is refused, because a section realizes no noise.

Engine views
------------

**Time-domain engine (process view).** A ``"waveform"`` chunk in and out, observable ``"gain_db"``, the gain in force at
the end of the chunk. With ``gain_input=True`` it holds back input it has no gain for and emits it when the gain arrives,
as a timed sampler does: UI k of the gain schedule covers the waveform samples from ``k M + ui0_sample`` on.

**Statistical engine, on a sheet.** A sheet's link reaches the engine as the sheet's setup, which :func:`~linkelf.system.lower.lower`
makes from the link. The setup has the same chain as an :class:`~linkelf.core.signal.ams.adc.AdcChain`, read from a design profile's
``adc_full_scale_v``, ``adc_clip_backoff_db``, ``vga_gain_db``, ``vga_gain_min_db``, ``vga_gain_max_db``, ``vga_gain_step_db`` and
``adc_clipping``. With ``vga_gain_db="solved"`` the gain is solved per candidate. There the VGA has gain, range and step and nothing
else: ``bandwidth_hz`` and its noise do not exist in the statistical engine. So a VGA on a sheet's link is the sheet's only as a flat
gain under such a chain, on the part of the through path the crosstalk shares and before the sampler; any other is
refused, naming it.

**Statistical engine, on a link.** Its gain shapes the pulse, and its noise is a source carried through what follows it. Nothing clips.

The same profile names bind the time-domain link: a :class:`~linkelf.blocks.gain.Vga` built at another gain than a given ``vga_gain_db`` is
refused (:func:`~linkelf.system.config.configure`).

**Linear view.** The realized gain times the bandwidth's discrete response, with the output-referred noise; a through
when bypassed. No engine calls it today; tests do.

**Two-port view.** With ``sparams`` and only then. The section is cascaded at the realized gain it finds when it is
built, and a gain the table does not have is an error.

.. list-table::
   :header-rows: 1
   :widths: 22 30 24 24

   * - Setting
     - ``process``
     - ``linear()``
     - Statistical engine
   * - ``gain_db``
     - Gain, unless Live.
     - In h.
     - On a sheet, the ADC chain's: a given ``vga_gain_db``, which configure holds equal to the block's, or one solved per candidate
       (the run's; :func:`~linkelf.system.run.run_system` warns); with no chain with a full scale the VGA is refused. On a link,
       the gain held, limited and rounded, on the pulse.
   * - ``gain_min_db``, ``gain_max_db``, ``gain_step_db``
     - Limit and round.
     - Limit and round.
     - On a sheet, compared with the chain's and refused when they differ; configure holds them equal to ``vga_gain_min_db``,
       ``vga_gain_max_db`` and ``vga_gain_step_db`` where the profile names them. On a link, they limit and round the gain.
   * - ``bandwidth_hz``
     - The pole.
     - In h and in the input noise.
     - On a sheet, a VGA with one is refused: the chain's VGA is a flat gain. On a link, the pole on the pulse and on a source
       before it.
   * - ``noise_declared``
     - Streams on each side.
     - Sources at the output.
     - On a sheet, a VGA with declared noise is refused. On a link, its sources carried through what follows it.
   * - ``bypass``
     - A through.
     - h = 1, no noise.
     - On a sheet, refused under an ADC chain with a full scale (the chain takes its VGA whatever the bypass says); with no such
       chain, a through that counts for none. On a link, a through.

Loop and modes
--------------

Driven by :doc:`GainControl <gain_control>`, through ``link.add_route("agc", "vga", "gain", latency_ui)``:

- **Off**: the VGA holds its ``gain_db``, or is bypassed.
- **Fixed**: the engine sets ``gain_db`` before the run, from a given gain or a rule, in either engine mode.
- **Live**: needs ``gain_input=True``, a VGA that is not bypassed, and closed-loop mode.

Relation to the standard
------------------------

The standard defines no VGA. The clip rule of sheet parameters ``P_qc`` and ``Clip Method``, redone per candidate, is the same as an
ideal VGA in front of a fixed range, as above. With no chain the engine runs that rule.

Validation
----------

Unit tests:

- 31 tests: limits, step and grid, the gain on the waveform, the bandwidth, no
  compression, noise on each side, bypass and seeded streams, the scheduled gain, the solve, the detectors.
- 24 tests: in a run, with its loop.
- 25 tests: the chain in the statistical engine. A solved VGA
  gives the rule's margin within 1e-9 dB.
- 60 tests: the block contract, bypassed and not.

Saved results: 28 of 28 cases. The statistical engine's reported clip
probability, the at-the-ADC form, against counted: inside the counted 99.9 % interval at every target from 1e-5
to 1e-1, and at a clip level backed off 6 dB from the full scale. The clip rule's own form reads 49, 9 and 2 times the count at 1e-5, 1e-4
and 1e-3. The engine's ADC counts behind a fixed VGA at -7.97 and -7.68 dB, inside the interval. How far the additive white clipping model
holds, against the realized eye margin: 0.09 dB off at a clip probability of 1e-2, 1.4 dB at 3e-2, 2.0 dB at 1e-1.

Not modelled
------------

Compression and saturation of its own: without a curve the block is linear at any level, and its linear view's note says so. The ADC is
what clips. A curve is given with :meth:`Block.with_curve <linkelf.blocks.base.Block.with_curve>`.

Also: a bandwidth that moves with the gain, a noise figure that varies other than by input-referred noise following
the gain, DC offset, and the settling of a gain change: an update is a pure delay. A measured table does not
interpolate between gains.

Example
-------

>>> import numpy as np
>>> from linkelf.core.noise.devices import vga_noise
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import Vga
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
>>> vga = Vga("vga", tb, gain_db=7.3, gain_min_db=-6.0, gain_max_db=12.0, gain_step_db=0.5, bandwidth_hz=30e9,
...           noise_declared=vga_noise("vga", input_v2_per_hz=1e-18))
>>> vga.setting.gain_db
7.5
>>> r = vga.process(Chunk(np.ones(8), 0, tb), vga.init_state(tb, np.random.default_rng(0)))
>>> r.observables["gain_db"], [s.source_id for s in vga.linear([1e9]).noise]
(7.5, ['vga.input_noise'])
>>> Vga("vga", tb, gain_db=7.3, bypass=True).linear([1e9]).h.tolist()
[(1+0j)]

Gallery: :ref:`sphx_glr_auto_examples_td_plot_vga_agc.py`.
