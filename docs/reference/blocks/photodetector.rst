Photodetector
=============

:class:`~linkelf.blocks.optical.Photodetector` is in ``linkelf.blocks.optical``.

What it models
--------------

A PIN photodiode, the optical-to-electrical interface: field in, current (A) out, into the :doc:`Tia <tia>`. Its square law,
its bandwidth, its dark current and its shot noise.

Model and equations
-------------------

.. math::

   i(t) = h_{pd} * \Bigl(R \sum_p |E_p(t)|^2\Bigr) + I_d + i_{shot}(t),

the square law summing the power of every polarization component (:func:`~linkelf.core.signal.optical.photodetector.photocurrent_a`), a
single pole :math:`h_{pd}` on the photocurrent, and the dark current. Shot noise is drawn per sample from the instantaneous
noiseless current :math:`i`: Gaussian with variance :math:`2 q i B`, :math:`B = f_s/2` the band of the samples
(:func:`~linkelf.core.noise.optical.shot.shot_noise_density_a2_per_hz`), so the higher levels carry more. A current below 0, which a
filter's ringing could give, carries none.

Knobs
-----

.. block-knobs: Photodetector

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
   * - ``responsivity_a_per_w``
     - A/W
     - ``1.0``
     - 0 or more
     - R; :func:`~linkelf.core.signal.optical.photodetector.quantum_responsivity_a_per_w` gives it from a quantum efficiency. A knob.
   * - ``bandwidth_hz``
     - Hz
     - ``None``
     - below fs / 2
     - The diode's pole (RC and transit time as one); ``None``: none. A knob.
   * - ``dark_current_a``
     - A
     - ``0.0``
     - 0 or more
     - I_d, which carries shot noise as the photocurrent does. A knob.
   * - ``shot_noise``
     - —
     - ``True``
     - flag
     - Whether its shot noise is realized. A knob.
   * - ``pole``
     - —
     - derived
     - —
     - The pole's :class:`~linkelf.blocks.linear.RationalFilter`, or None.

Noise
-----

Shot noise, declared once in its :class:`~linkelf.blocks.stages.Source` stage as an
:class:`~linkelf.blocks.optical.OpticalNoise` (``<name>.shot``, quantity ``"current"``, level 2q per ampere, signal-dependent)
and realized by its own code from a white stream seeded from the run, so it does not depend on the chunk size. What follows,
the TIA, shapes it as it shapes the signal; the TIA's own noise is declared on the TIA.

Engine views
------------

**Time-domain engine (process view).** A ``"field"`` chunk in, a ``"waveform"`` chunk of unit ``"A"`` out. Its
:class:`~linkelf.blocks.stages.TransferCurve` holds the square law and runs.

**Statistical engine.** Square-law detection breaks the pulse-response shortcut, so a link with it is taken by its symbol
patterns (:func:`~linkelf.engines.statistical.patterns.pattern_walk`): the block runs, quiet (no shot noise), in a noiseless pass of the time-domain engine, and its shot
noise 2 q (i + I_d) is given to each pattern from that pattern's own current, through what follows it. With
``nonlinear="linearized"`` its small-signal response is part of the labelled screen.

**Linear view.** None: the square law is nonlinear.

Loop and modes
--------------

No loop drives it. It cannot be bypassed: it turns a field into a current.

Relation to the standard
------------------------

The 802.3 PMDs specify the receiver by its stressed sensitivity, an observable of a whole receiver; it comes with the
reference receivers of step O-D.

Validation
----------

- Tests: the square law summed over the components with the dark current, the pole on the
  current, shot-noise variance 2qiB per sample on two levels, chunk independence, its declaration, no noise on no current.
- Tests: through the engine, shot-noise variance 2qiB per sample and its rise with the level,
  the current into a TIA and a decision.

Not modelled
------------

An APD's gain and excess noise, the diode's capacitance as a load on the TIA, saturation, a responsivity that varies with the
wavelength.

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import Photodetector
>>> tb = TimeBase(ui_s=1 / 106.25e9, samples_per_ui=4)
>>> pd = Photodetector("pd", tb, responsivity_a_per_w=0.8, dark_current_a=1e-8, shot_noise=False)
>>> x = Chunk(np.full((2, 3), np.sqrt(0.5e-3) + 0j), 0, tb, "field", "sqrt(W)", carrier_hz=229e12)
>>> out = pd.process(x, pd.init_state(tb, np.random.default_rng(1))).out
>>> out.unit, np.round(out.values * 1e3, 9).tolist()
('A', [0.80001, 0.80001, 0.80001])
