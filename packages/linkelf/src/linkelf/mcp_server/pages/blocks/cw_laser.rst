CwLaser
=======

:class:`~linkelf.blocks.optical.CwLaser` is in ``linkelf.blocks.optical``.

What it models
--------------

A continuous-wave laser, the source of light of the external-laser architecture: a DFB laser whose
field reaches an external modulator through a :doc:`Coupler <coupler>`. It takes no input. It is the first block of a
side chain that feeds a modulator's second input, ``"carrier"``
(:meth:`Link.add_feed <linkelf.blocks.link.Link.add_feed>`), and a link refuses it anywhere else: on the through path, after
an electrical block, or inside a side chain.

Model and equations
-------------------

The complex envelope of the field, in √W (convention of :mod:`linkelf.core.signal.optical.field`):

.. math::

   E(t) = \sqrt{P_0\,(1 + n(t))}\; e^{j\phi(t)},

with :math:`P_0` the average power, :math:`\phi` a Wiener process whose change over a time :math:`\tau` has variance
:math:`2\pi\Delta\nu|\tau|` (:math:`\Delta\nu` the Lorentzian full linewidth), and :math:`n` the relative intensity noise, a
Gaussian process whose one-sided PSD is the RIN. The carrier frequency :math:`c/\lambda` travels with every chunk. The field
is :func:`~linkelf.core.signal.optical.laser.cw_laser_new` read chunk by chunk (:func:`~linkelf.core.signal.optical.laser.cw_laser_read`), which is the
field :func:`~linkelf.core.signal.optical.laser.cw_laser_field` gives on the whole run. With two polarization components the light is in the
first.

Knobs
-----

.. block-knobs: CwLaser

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
   * - ``power_dbm``
     - dBm
     - ``0.0``
     - any
     - Average power. A knob.
   * - ``wavelength_nm``
     - nm
     - ``1310.0``
     - above 0
     - Vacuum wavelength of the carrier. A knob.
   * - ``linewidth_hz``
     - Hz
     - ``0.0``
     - 0 or more
     - Lorentzian full width at half maximum; 0 holds the phase. A knob.
   * - ``rin_db_per_hz``
     - dB/Hz
     - ``None``
     - a level, a table ``(f_hz, dB/Hz)`` or a callable
     - One-sided relative intensity noise; ``None``: none. A knob.
   * - ``polarizations``
     - —
     - ``None``
     - 1, 2 or ``None``
     - Components of the field it gives. ``None``: as :func:`~linkelf.system.config.configure` chooses for the link.
   * - ``phase0_rad``
     - rad
     - ``0.0``
     - any
     - Phase of the first sample.

Noise
-----

Its RIN and its phase noise are declared once, in its :class:`~linkelf.blocks.stages.Source` stage, as
:class:`~linkelf.blocks.optical.OpticalNoise` (``<name>.rin``, quantity ``"intensity"``; ``<name>.phase``, quantity
``"phase"``), and realized by its own code from the generator the engine spawns for the block from the run's seed, so a run
is reproducible from (seed, link) and does not depend on the chunk size.

Engine views
------------

**Time-domain engine (process view).** Each time the modulator it feeds takes a chunk, the engine runs the side chain first:
the laser is stepped with a chunk of the samples the drive holds (its values unused) and gives a ``"field"`` chunk of the
same start and length.

**Statistical engine.** An optical link is taken by its symbol patterns (:func:`~linkelf.engines.statistical.patterns.pattern_walk`): the laser runs, quiet (no RIN,
no phase noise), in a noiseless pass of the time-domain engine, and its RIN, given as a number, a table or a function alike, and its
phase noise are given to each pattern to first order on the field at the modulator's curve, through the modulator's own optical
output filter and the optical blocks after it as they act on the field. With two polarization components the
noise rides on both and each component's term is summed before the variance, as the photodiode adds their powers; into a
:doc:`micro_ring` it rides on the carrier and crosses the ring's resonator along each pattern's own drive. The labelled
linearized screen (``nonlinear="linearized"``, :func:`~linkelf.engines.statistical.patterns.linearized_walk`) takes the RIN and the
phase noise at one field, a carrier at the mean received power, through what the optical blocks do to a small intensity and phase change
of it: dispersion, an echo or a ring's resonator turns the phase noise into intensity noise there too, a ring taken at its mean drive and
a Jones block per component; the two terms are uncorrelated, since the laser draws them apart, and add.
``Link.check("statistical")`` still asks for linear views, which the pattern path does not need.

**Linear view.** None: it is a source.

Loop and modes
--------------

No loop drives it. Its settings are held for a run.

Relation to the standard
------------------------

The IEEE 802.3 optical PMDs specify RIN referred to OMA at the transmitter; that observable comes. No number
here is checked against a clause's text.

Validation
----------

- Tests: the block is :func:`~linkelf.core.signal.optical.laser.cw_laser_field` whatever the chunks, a
  stream read in pieces is the one-read field, two components hold the light in the first, its declarations, its refusals.
- Tests: through the engine, the phase-noise variance against the linewidth per sample and
  over a lag, the RIN's level, a run reproducible from its seed, the side chain over the drive's samples whatever the chunks.

Not modelled
------------

A relaxation-oscillation peak beyond what a RIN table states, wavelength drift and chirp of the laser itself, light
reflected back into the cavity (optical feedback, which comes with the directly modulated laser).

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import CwLaser
>>> tb = TimeBase(ui_s=1 / 106.25e9, samples_per_ui=4)
>>> laser = CwLaser("laser", tb, power_dbm=10.0, wavelength_nm=1271.0, linewidth_hz=1e6)
>>> out = laser.process(Chunk(np.zeros(8), 0, tb, "waveform", ""), laser.init_state(tb, np.random.default_rng(1))).out
>>> out.kind, out.n, round(float(np.mean(np.abs(out.values) ** 2)) * 1e3, 6)
('field', 8, 10.0)
>>> [d.source_id for d in laser.stages()[0].declares]
['laser.phase']
