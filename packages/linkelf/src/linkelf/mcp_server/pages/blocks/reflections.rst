Reflections and ReflectionPair
==============================

:class:`~linkelf.blocks.optical.Reflections` and :class:`~linkelf.blocks.optical.ReflectionPair` are in ``linkelf.blocks.optical``.

What it models
--------------

Reflections along a fiber (connectors, splices, facets) and the multipath interference (MPI) they cause. Two reflections a
distance :math:`d` apart send a weak copy of the field after it, light reflected backwards at the second and forwards again at
the first. The copy carries the laser's phase of a round trip earlier, so at the photodiode it beats with the signal and turns
the laser's phase noise into intensity noise: a noise in the incoherent regime, a slowly drifting offset in the coherent one.
Each pair is a :class:`~linkelf.blocks.optical.ReflectionPair`;
a block holds one or more.

Model and equations
-------------------

.. math::

   E_{out}(t) = T \Bigl(E(t) + \sum_k a_k\, J_k\, E(t - \tau_k)\, e^{j\theta_k}\Bigr), \qquad
   a_k = \sqrt{R_{1k} R_{2k}}\; 10^{-\alpha\, 2 d_k / 20}, \qquad \tau_k = \frac{2 n_g d_k}{c}, \qquad
   T = \prod_k \sqrt{(1 - R_{1k})(1 - R_{2k})},

:math:`T` the main path's losses through every point, :math:`\alpha` the fiber's loss over the round trip, :math:`J_k` the
pair's polarization factor with one component, its rotation by :math:`\arccos` of it or its Jones matrix with two, and
:math:`\theta_k` its phase: ``"carrier"``, :math:`-2\pi f_c \tau_k`, fixed by the spacing; ``"random"``, uniform per run from the
block's generator; or a number, to sweep the worst case. At the photodiode the beat of one pair is
:math:`2 a T^2 \sqrt{P(t) P(t-\tau)} \cos(\phi(t) - \phi(t-\tau) - \theta)`: with :math:`\tau` much longer than the coherence time
its variance is :math:`2 R_1 R_2 P_s P_d` (:func:`~linkelf.core.noise.optical.mpi.mpi_intensity_variance_w2`), with :math:`\tau` much
shorter it stays within :math:`\pm 2\sqrt{R_1 R_2}\,P`. The field model needs no switch between the regimes: the laser's phase,
the delay and the square law make them. Copies of copies, of order :math:`R^2`, are left out.

Each delay is the nearest whole number of samples (a quarter of a millimetre of fiber at 8 samples per UI and 106 GBd); the
carrier phase takes the exact :math:`\tau`. The block keeps the last samples in a buffer as long as its longest delay,
microseconds of field at the engine's rate, carried across chunks, so a run gives the same result whatever its chunks, to the
last bit. There was no light before the run: its first :math:`\tau` has no copy.

Knobs
-----

.. block-knobs: Reflections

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
   * - ``pairs``
     - —
     - ``()``
     - one pair or more
     - The :class:`~linkelf.blocks.optical.ReflectionPair` of each pair; one pair alone is taken too. A knob.
   * - ``copied``
     - —
     - ``None``
     - places in ``pairs``
     - The pairs whose copy is applied; the others keep their main path's loss only. None: every pair. The statistical engine's
       noiseless pass leaves out the copies it takes as MPI noise.
   * - ``through_loss``
     - —
     - ``True``
     - True or False
     - Whether the signal loses the (1 - R) of each pair's points. False: the points' loss is held by blocks of their own (a
       connection's insertion loss), as a cabling channel built by :func:`~linkelf.system.optical_channel.channel_blocks` has it.

.. block-knobs: ReflectionPair

.. list-table::
   :header-rows: 1
   :widths: 16 8 14 22 40

   * - Field
     - Unit
     - Default
     - Range
     - Meaning
   * - ``reflectance1_db``
     - dB
     - required
     - below 0
     - Power reflectance of the first point (-26 dB for a connector, -55 dB for a good one).
   * - ``reflectance2_db``
     - dB
     - required
     - below 0
     - Of the second.
   * - ``spacing_m``
     - m
     - required
     - 0 or more
     - The fiber between them.
   * - ``group_index``
     - —
     - ``1.4677``
     - above 0
     - Of that fiber (a standard single-mode fiber's at 1310 nm).
   * - ``attenuation_db_per_km``
     - dB/km
     - ``0.0``
     - 0 or more
     - The fiber's loss, taken over the round trip.
   * - ``phase_rad``
     - rad
     - ``'carrier'``
     - a number, ``"carrier"`` or ``"random"``
     - The round trip's phase: from the carrier and the spacing, drawn per run, or given.
   * - ``polarization_factor``
     - —
     - ``1.0``
     - [0, 1]
     - Overlap of the copy's polarization with the signal's; 1 is the worst case.
   * - ``jones``
     - —
     - ``None``
     - a 2x2 complex matrix
     - On the copy, in place of the rotation: the block is then polarization-dependent, so the link carries two components.

Noise
-----

None declared: the MPI comes out of the field model, from the laser's phase noise. A random phase is
a draw per run from the block's generator, which the engine spawns from the run's seed.

Engine views
------------

**Time-domain engine (process view).** A ``"field"`` chunk in and out, of the same carrier and the same components for the
whole run. The block observes ``"power_w"``, the power at its output. Since the MPI of the incoherent regime varies over about
one over the linewidth, microseconds, a run of a few hundred thousand symbols sees few independent values: a run gives
realizations, and the statistics come from many runs or from the statistical engine.

**Statistical engine.** A link with it is taken by its symbol patterns (:func:`~linkelf.engines.statistical.patterns.pattern_walk`). A pair whose round trip is at most
:data:`~linkelf.engines.statistical.patterns.ECHO_UI` is an echo, part of the signal, and stays in the noiseless pass; a longer one is
multipath interference: the pass leaves its copy out (``copied``) and each decision gets the beat of its own field with the copy's
mean field at equally likely values of the pair's angle (:func:`~linkelf.core.noise.optical.mpi.mpi_beat_phasors`: an arcsine far
from coherence, an offset near it) and the copy's own symbols as a Gaussian, or ``mpi="gaussian"``. An echo's copy carries the laser's
RIN and phase noise of its own moment on its own field; with two components the block's own code gives the rotated or
Jones-mapped copy's response in each, and the photodiode's beat of each component with its own noise is summed before the variance.
The linearized screen takes an echo at the mean field: its copies' intensity and phase responses at the carrier, a
Jones-mapped copy's per component; a copy rotated by ``polarization_factor`` with no Jones block on the link is
scaled by it there, as on one component.

**Linear view.** None: a random phase and a Jones matrix are not a scalar response.

Loop and modes
--------------

No loop drives it. Bypassed, it passes the field unchanged and reports its input's power.

Relation to the standard
------------------------

The 802.3 single-mode PMDs specify the optical return loss a transmitter must tolerate and count MPI in their link budgets; the
clause text is not covered by LinkElf, so no 802.3 number is used here.

Validation
----------

- Tests: in the incoherent regime the realized beat's variance against
  :func:`~linkelf.core.noise.optical.mpi.mpi_intensity_variance_w2` (a 10 MHz laser, 1 us of delay, within five standard errors); in
  the coherent regime the beat within the bound, its mean and its exact variance; the copy against
  :func:`~linkelf.core.signal.optical.reflections.reflection_pair` on a periodic record; the (1 - R) losses; several pairs; the phases; the
  polarization factor with one and two components; chunked equals one-shot through the engine to the last bit; the refusals.
- Tests: the core functions it builds on.

Not modelled
------------

Light reflected back into the laser (optical feedback, which raises its RIN; with the directly modulated laser), reflections of
other lanes, a delay that is not a whole number of samples, copies of copies.

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import ReflectionPair, Reflections
>>> tb = TimeBase(ui_s=1 / 106.25e9, samples_per_ui=4)
>>> mpi = Reflections("mpi", tb, ReflectionPair(-20.0, -20.0, 0.2, phase_rad=np.pi))
>>> mpi.delays_samples()
(832,)
>>> x = Chunk(np.full(900, np.sqrt(1e-3) + 0j), 0, tb, "field", "sqrt(W)", carrier_hz=229e12)
>>> p = mpi.process(x, mpi.init_state(tb, np.random.default_rng(1))).observables["power_w"] / 1e-3
>>> round(float(p[0]), 6), round(float(p[-1]), 6)                    # the copy in antiphase: (1 - 0.01)^2 less
(0.9801, 0.960596)
