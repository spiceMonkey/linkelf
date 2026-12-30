Building blocks
===============

One page per block of a link: what it models, its equations, every knob, its noise, what each engine does with it, its
loop, how it relates to the standard, how it was validated, and what it leaves out. The function pages describe one function each. These
pages describe a block as a whole.

A link's through path, in signal order:

- transmit: :doc:`PamTransmitter <pam_transmitter>`, the reference transmitter, assembled from the transmit DSP's blocks:
  :doc:`PamMapper <pam_mapper>` (the level table), :doc:`TxFfe <tx_ffe>` (the FFE, or the DPD FFE as a 2D LUT),
  :doc:`MemorylessDpd <memoryless_dpd>` (the memoryless DPD, a 1D LUT) and :doc:`TxDac <tx_dac>`, with the lane's
  :doc:`TxPrecoder <precoding>` ahead of the levels, or in place of the TxFfe the driver's own FFE, :doc:`DriverFfe <driver_ffe>`; or
  :doc:`TxDriver <tx_driver>`, or a ring modulator's driver as its circuit, :doc:`SwitchingDriver <switching_driver>`, or a laser's, :doc:`LaserDriver <laser_driver>`;
- channel: :doc:`S-parameter networks <networks>`, with passive parts among them, or a plain :doc:`ConvolutionFIR <channel>`;
- analog receive: :doc:`Tia <tia>`, :doc:`Vga <vga>`, :doc:`Ctle <ctle>`, and an analog FFE, :doc:`AnalogFfe <analog_ffe>`;
- sample and convert: :doc:`Sampler <sampler>`, :doc:`AdcQuantizer <adc_quantizer>`;
- digital receive: :doc:`SymbolFFE <symbol_ffe>`, then :doc:`DecisionFeedback <decision_feedback>` (whose slicer thresholds are a
  setting) or :doc:`MlseDetector <mlse_detector>`, and a precoded lane's :doc:`RxPrecodingDecoder <precoding>` last;
  or, right after the sampler, the analog :doc:`AnalogDfe <analog_dfe>`, a DFE whose feedback is a summer's.

An optical link puts its optics between the driver and the TIA: an electrical-to-optical block, :doc:`MachZehnder <mach_zehnder>`, :doc:`DepletionMachZehnder <depletion_mach_zehnder>` or :doc:`MicroRing <micro_ring>` fed by a
:doc:`CwLaser <cw_laser>` through an optional :doc:`PmFiber <pm_fiber>` and a :doc:`Coupler <coupler>` on a side chain, or an
:doc:`Eml <eml>` or a directly modulated :doc:`Vcsel <vcsel>` or :doc:`MicroLed <micro_led>`; then :doc:`SingleModeFiber <single_mode_fiber>` or :doc:`MultimodeFiber <multimode_fiber>`, or for the last an :doc:`ImagingFiber <imaging_fiber>`, :doc:`Reflections <reflections>` and
:doc:`OpticalAttenuator <coupler>`, and a demultiplexer's :doc:`RingFilter <ring_filter>`; then the :doc:`Photodetector <photodetector>`, whose current goes into the :doc:`Tia <tia>`.
A driver reaches a modulator straight, or through a network: a :doc:`TxPort <networks>` and network blocks into the modulator's
electrical port, a :doc:`lumped or travelling-wave electrode <modulator_electrodes>`, as the photodiode reaches the TIA.
Every optical block observes ``"power_w"``, the power at its optical port, from which :mod:`linkelf.core.analysis.optical.measure` reads
the OMA, extinction ratio, average power, eye and RIN referred to OMA.
Every block says what it takes and gives, V, A or an optical field, and a link refuses a connection across domains when it is
built.

A :doc:`NoiseAdder <noise_adder>` can stand anywhere on a path, and a :doc:`SineInterferer <sine_interferer>` on a waveform (a stressed
receiver test signal's interferer). Off the through path, :doc:`ClockRecovery <clock_recovery>` is a loop block
and drives the sampler. What sets the others is not a block: it is an adapter of the link, in the optimization engine (:mod:`linkelf.engines.adapters`). :doc:`GainControl <gain_control>` drives the VGA, :doc:`CtleAdaptation <ctle_adaptation>` the CTLE,
:doc:`EqualizerAdaptation <equalizer_adaptation>` the FFE and the DFE, and :doc:`DpdAdaptation <dpd_adaptation>` the transmitter's
memoryless DPD and DPD FFE. Their pages are here because each goes with the blocks it drives.

What every block has
--------------------

Every block is a :class:`~linkelf.blocks.base.Block`. The knob tables on these pages list each block's own fields; these
are common to all of them.

.. list-table::
   :header-rows: 1

   * - Name
     - What it is
   * - ``bypass``
     - Keyword only, default False. The block becomes a through: its output is its input, its linear view is 1, and a network's
       S-parameters are a through. It stays in the link, so the noise streams of the other blocks stay as they are. A block
       that cannot be a through says why in ``no_through()`` and refuses: one that turns one signal kind into another, a
       termination, a loop, and a block that makes the decisions.
   * - ``latency_samples``
     - Keyword only, default 0. Delay the block declares beyond its response. It does not delay the data; it counts in the
       latency of a route given without one (:meth:`Link.route_latency_ui <linkelf.blocks.link.Link.route_latency_ui>`).
   * - ``views``
     - Which of ``"linear"``, ``"process"``, ``"two_port"``, ``"four_port"`` and ``"one_port"`` it offers.
   * - ``noise_dependent``
     - True if the block behaves differently when noise is present.
   * - ``knobs()``, ``settings()``, ``with_settings()``
     - The settings a run, a profile or a search may change, their present values, and a new block with some changed.
   * - ``observables``, ``probes()``
     - The names the block puts in ``ProcessResult.observables``, and what can be read of it (:class:`~linkelf.blocks.base.Probe`): each
       observable, its input and its output by time and by frequency, and with a linear view its response. A probe in a run's ``record``
       keeps that signal. What a run keeps is drawn by :func:`~linkelf.viz.observe.observable`.
   * - ``input_kinds``, ``output_kind``
     - The chunks it takes and gives. :meth:`Link.check <linkelf.blocks.link.Link.check>` compares neighbours.
   * - ``input_domain``, ``output_domain``
     - What it takes and gives: ``"V"``, ``"A"`` or ``"field"``; ``input_domain`` is None for a source of light. A link compares
       neighbours when it is built, a run of network blocks as one section from its source's unit to its load's.
   * - ``side_inputs``, ``polarization_dependent``
     - Its named second inputs with their domains, such as a modulator's ``{"carrier": "field"}``, each fed by a side chain of the
       link (:meth:`Link.add_feed <linkelf.blocks.link.Link.add_feed>`); and whether it treats the two polarization components of a
       field differently, which gives the whole link two (:func:`~linkelf.system.config.configure`).
   * - ``stages()``
     - Its ordered :mod:`stages <linkelf.blocks.stages>`, one step of its path each. Every block of this package lists its own.
       A block written elsewhere that lists none is one stage, holding its ``forward``.
   * - ``process()``, ``walk()``, ``runner()``
     - One step of the process view, through the stages. One stage of a block holds its code and runs, which ``runner()`` finds
       once, so that an engine does not list the stages per chunk. Other than one running stage is refused.

.. toctree::
   :maxdepth: 1

   pam_transmitter
   pam_mapper
   tx_ffe
   memoryless_dpd
   precoding
   dpd_adaptation
   tx_dac
   tx_driver
   switching_driver
   laser_driver
   driver_ffe
   channel
   networks
   packaged_channel
   tia
   vga
   gain_control
   ctle
   ctle_adaptation
   analog_ffe
   noise_adder
   sine_interferer
   sampler
   adc_quantizer
   symbol_ffe
   decision_feedback
   analog_dfe
   mlse_detector
   clock_recovery
   digital_cdr
   equalizer_adaptation
   cw_laser
   coupler
   mach_zehnder
   depletion_mach_zehnder
   eml
   vcsel
   micro_led
   single_mode_fiber
   multimode_fiber
   imaging_fiber
   reflections
   pm_fiber
   micro_ring
   ring_filter
   modulator_electrodes
   photodetector

A link from a standard
----------------------

A standard's sheet describes a link. :func:`~linkelf.system.reference.reference_link` builds it, with one
:doc:`PackagedChannel <packaged_channel>` path per channel file and every setting a search would choose left neutral, and
:func:`~linkelf.system.reference.to_time_domain_settings` puts a search's choice on it. ``configure`` with the same profile then finds
no conflict.

Links as data
-------------

A link's structure can change, so it is data: it is edited and written out, not fixed in code. Each of these gives a new link
and leaves the old one as it was.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - To
     - Use
   * - Change a setting
     - :meth:`Link.with_settings <linkelf.blocks.link.Link.with_settings>`, with keys ``"block.knob"``. Blocks, order and names stay.
   * - Add a block
     - :meth:`Link.insert <linkelf.blocks.link.Link.insert>`, ``after=`` or ``before=`` a named block, on the through path, an aggressor's,
       or a side chain (``path="mzm.carrier"``).
   * - Feed a block's second input
     - :meth:`Link.add_feed <linkelf.blocks.link.Link.add_feed>`, or ``Link.chain(..., feeds={"mzm.carrier": [laser, coupler]})``. A side
       chain may carry an aggressor's own symbols, ``add_feed(..., symbols_of="a1")``, starting with a transmitter: a block on the
       victim's light driven by a neighbour's data, such as a transmit bus's other modulator rings.
   * - Take a block out
     - :meth:`Link.remove <linkelf.blocks.link.Link.remove>`, with the routes it sends. It refuses what a path or a route depends on.
   * - Swap a block
     - :meth:`Link.replace <linkelf.blocks.link.Link.replace>`. It keeps the place, and a new name follows on the paths and routes.
   * - Take a block out of the signal, and keep it
     - ``with_settings({"block.bypass": True})``. The noise streams of the other blocks stay as they are. Removing a block can move them.
   * - Write it out and read it back
     - :meth:`Link.to_spec <linkelf.blocks.link.Link.to_spec>` and :meth:`Link.from_spec <linkelf.blocks.link.Link.from_spec>`.
   * - See what can be built
     - :func:`~linkelf.blocks.base.block_types`, every block class by name; ``cls.KNOBS`` lists what a type offers to set.

A link keeps what was done to its structure in ``edits``, oldest first, a bypass included. A setting alone is no edit. A run of an
edited link says so in its provenance warnings: it is no longer the link a profile describes, so it makes no compliance claim.

A spec is plain JSON, which ``json.dumps`` takes as it is (:mod:`linkelf.blocks.spec`). A block is written as its type and the fields
it was built from, so reading builds it again: what it derives is not written, and a block that reads a file reads it again.
A number JSON lacks, a tuple, an array and a data type of ``linkelf`` take a tagged form. Only types from ``linkelf`` are built
when reading, so a spec cannot start other code. A function has no plain form, and ``to_spec`` refuses one. That is why a passive
part holds Z(f) as numbers or a table (:doc:`networks`).

>>> import json
>>> from linkelf.blocks import FIRBlock, Link, block_types, series_r
>>> from linkelf.core.types import TimeBase
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=4)
>>> a = Link.chain(FIRBlock("tx", [1.0], tb), FIRBlock("rx", [1.0, 0.5], tb))
>>> b = a.insert(series_r("r", 10.0), after="tx").with_settings({"rx.taps": [1.0], "r.r_ohm": 20.0})
>>> b.through, b.edits, a.through
(('tx', 'r', 'rx'), ('insert r after tx',), ('tx', 'rx'))
>>> c = Link.from_spec(json.loads(json.dumps(b.to_spec())))
>>> c.blocks["r"].r_ohm, c.edits == b.edits
(20.0, True)
>>> sorted(k.name for k in block_types()["SeriesImpedance"].KNOBS)
['c_f', 'l_h', 'r_ohm']

Three layers
---------------------------

Selection does not live in a block.

#. **Blocks** expose settings and observables. They hold no selection criterion and no algorithm: a CTLE provides knobs, and an
   FFE holds its taps and takes updates.
#. **Loops** are separate and optional, and each joins the link by a route. :class:`~linkelf.blocks.clock.digital.DigitalCdr` is a loop block,
   which is Live by being on the link: Off and Fixed are a sampler without one. The rest are adapters, algorithms of the optimization
   engine and not blocks: :class:`~linkelf.engines.adapters.GainControl`, :class:`~linkelf.engines.adapters.EqualizerAdaptation` and
   :class:`~linkelf.engines.adapters.CtleAdaptation`, each with a ``mode`` field with the Off, Fixed and Live. A loop that is not
   Live has no feedback, so it is settled before the run, in either engine mode. A Live loop runs in closed-loop mode,
   with a declared update interval and latency, at absolute symbol indices, so the result does not depend on the chunk size. An adapter
   can also be stepped between runs, on the same probes (:func:`~linkelf.system.adapt.between_runs`).
#. **A system loop** runs an engine over block settings against an objective, and the search of 93A.1.6 is one named strategy of it.
   :func:`~linkelf.system.run.run_system` is its entry: with no optimizer it evaluates the
   settings the blocks hold, and an optimizer passed by name chooses them (:class:`~linkelf.engines.base.GridSearch`,
   :class:`~linkelf.engines.base.BayesianSearch`, :class:`~linkelf.system.adapt.AdaptBetweenRuns`), by an objective. On a link built
   from a whole sheet the candidates are evaluated by the statistical engine's search code (``engines/statistical/search.py``), and a
   grid over every point the sheet permits is the search of 93A.1.6.

S-parameter sections
-----------------------------------

Reflections belong to a network, not to a block, so a block described by S-parameters has no transfer function of its own. Adjacent
blocks with a two-port view cascade into one network first, and only that network becomes a transfer function, once, with the
terminations at its two ends. A link finds its sections by itself: :meth:`~linkelf.blocks.link.Link.with_sections` puts one :class:`~linkelf.blocks.network.NetworkSection` in
place of each run of such blocks, and the rest of a link knows nothing of S-parameters.

A resistor, an inductor or a capacitor joins a section the same way, as a :class:`~linkelf.blocks.network.SeriesImpedance` or a
:class:`~linkelf.blocks.network.ShuntAdmittance`, so its reflections are kept. An active block joins a section only when it is built from a measurement: :class:`~linkelf.blocks.analog.Ctle`, :class:`~linkelf.blocks.analog.Tia`, :class:`~linkelf.blocks.analog.TxDriver` and
:class:`~linkelf.blocks.gain.Vga` take ``sparams=``, and then offer the two-port view and only that one. Without it they keep their behavioural form, have
no two-port view, and end the section. See :doc:`networks`.

Transfer curves
------------------------------

Every analog block supplies a transfer curve (:class:`~linkelf.blocks.stages.TransferCurve`), but the pieces of a network section, which
are linear by construction: the identity unless a characterized curve
replaces it (:meth:`Block.with_curve <linkelf.blocks.base.Block.with_curve>`), while an optical block holds its device's own curve, a
modulator's transmission or a photodetector's square law. In the transmit DSP, the level table, the memoryless DPD and the DPD FFE
shape the symbols before the DAC. The statistical engine walks a link's pulse while every curve is linear and
refuses it otherwise, naming the curved blocks and the time-domain engine, which runs each block's filter and then its curve
(:doc:`/guide/time_domain`). What a block leaves out of its device's behaviour, its page says under "Not modelled".

What holds on every block
-------------------------

Ten conventions, each checked on every block it reaches:

- **A noise joins where it is stated.** An input-referred noise joins before the block's response and its curve, an output-referred one
  after both.
- **A block's field** ``noise`` **is what the user gives, at its output.** What a block works out itself (a transmitter's, a sampler's, a
  VGA's, a converter's) is in its linear view and its stages. A block that realizes none refuses one when it is built: declare it to
  :func:`~linkelf.system.config.configure`, or put a :doc:`NoiseAdder <noise_adder>` after the block.
- **A table is read by its kind.** A phase noise, a laser's RIN or another table in dB is straight in dB against log frequency; a
  response with a phase is read in magnitude and phase; an electro-absorption modulator's curve is straight in dB against its voltage,
  other device curves are smooth and monotone; a declared density in V²/Hz or A²/Hz is straight between its points.
- **Beyond a table's ends its end value is held**, and a :class:`~linkelf.warn.TableRangeWarning` says so where that part matters. Two
  are read otherwise: a declared noise's table falls to 0 above its last point, and the same warning says when that matters; a
  transfer curve given by its points goes on straight at its end slope (:class:`~linkelf.core.operators.transfer_curves.CurvePoints`).
- **A view's note on compression is written from the curve the block holds.**
- **A measured network is** ``sparams=`` **and a modulator's electro-optic response** ``eo_s21=``. A port's ``path=`` is the old name of
  ``sparams=`` and still works.
- **A response runs by the bilinear transform**, and each page gives what that costs. A TIA with no filter after it can take
  ``discretization="matched"``, which keeps one pole's noise.
- **What a noiseless pass takes away is what a block's stages declare**, a noise, a jitter, or the interference of a reflection's copies.
- **Every analog block has a transfer curve**, the identity where it is linear, but the pieces of a network section.
- **A physical constant has one home**, :mod:`linkelf.core.constants`; a TIA's sampled transfer is ``z_t_sampled``, its circuit's analog
  one ``z_t``.

Reading a page
--------------

Every page has the same ten sections, in the same order. A section that does not apply says so in a line.

**Knobs** lists every field of the block's dataclass. The Range column gives the values a field takes, and most of them are checked
when the block is built or run. "not checked" means nothing stops a wrong value. "required" means no default. "derived" means the
block computes it and it is not a constructor argument. "bound by the engine" means the field exists so the engine can hand the block
a value it read from a neighbour.

**Engine views** is the same on every page in one respect. The time-domain engine takes a configured link (:func:`~linkelf.system.config.configure`) and runs the process views, each block through its stages.
The statistical engine has two ways in. On a config sheet, :meth:`StatisticalEngine.run <linkelf.engines.statistical.engine.StatisticalEngine.run>`
takes :class:`~linkelf.engines.statistical.setup.SheetSetup` and searches, and no block setting reaches it: each page says what plays the same role, or that nothing
does. On a :class:`~linkelf.system.config.ConfiguredLink` it searches nothing and reads the settings the blocks hold, through their stages
(:func:`~linkelf.engines.statistical.walk.walk`): a Filter shapes the pulse and the spectrum of whatever enters before it, a Source becomes a spectrum or a jitter
level, a TransferCurve must be linear, and the sampler and the decision build the PDF. A link with any other curve (an
optical device's, or a characterized curve given to an analog block) is refused, its message naming the curved blocks and the
time-domain engine, which runs it. :mod:`~linkelf.blocks.paths` holds what both engines read
of a link, so a time-domain run of a solve sees the noise of a statistical run. A sheet's run with a link goes through
:func:`~linkelf.system.lower.lower`, which reads the blocks back into the parameters. The ADC's range and the VGA's gain are also given to both engines by a
design profile, which :func:`~linkelf.system.config.configure` checks against the blocks.

:func:`~linkelf.engines.statistical.walk.walk` calls ``linear()`` for a filter with no form of its own, and :mod:`~linkelf.blocks.paths` for the spectrum of a source.
Tests do too, and :meth:`~linkelf.blocks.link.Link.check` looks at whether the view exists. The two-port and one-port views are called by a network section.

Two declarations are common to every block, so they are in the first table above and in no block's. ``latency_samples`` is 0 unless
given, and it does not delay the data: a route given without a latency adds it up from the blocks
(:meth:`Link.route_latency_ui <linkelf.blocks.link.Link.route_latency_ui>`). Nothing reads ``noise_dependent``:
:func:`~linkelf.blocks.noise.place_noise` finds the slicer by the block that decides.

**Validation** gives what each block's tests check and how many there are, and the numbers of its saved results. Counts are for a
whole test file, so a file shared by several blocks appears on each of their pages.

**Standards.** Equations of Annex 93A and its 802.3ck amendment were read against the published standards'
text. Annex 178A is a draft: its equations are cited from the task force's public comment
reports and proposed-text decks, named where they are used, and a page says so where a draft number was not read against the draft
text.
