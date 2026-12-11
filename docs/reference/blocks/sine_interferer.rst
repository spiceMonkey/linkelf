SineInterferer
==============

:class:`~linkelf.blocks.noise.SineInterferer` is in ``linkelf.blocks.noise``.

What it models
--------------

The sinusoidal amplitude interferer of a stressed receiver conformance test signal (IEEE Std 802.3-2022 121.8.10.1, Figure 121-8):
a tone added to the pattern generator's drive before the E/O converter. With the finite edges of the signal it also makes some jitter.
:func:`~linkelf.system.stressed_rx.calibrate_stressed_signal` sets its amplitude so that the signal's SECQ is the receive table's.

Model and equations
-------------------

.. math::

   y(n) = x(n) + A \sin(2 \pi f n \, \Delta t + \varphi),

at each sample's absolute index :math:`n` (:func:`~linkelf.core.noise.streams.sine_noise_new`), so the result does not depend on how a
run is cut into chunks.

Knobs
-----

.. block-knobs: SineInterferer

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
     - The waveform's grid.
   * - ``amplitude_v``
     - V
     - ``0.0``
     - 0 or more
     - The tone's peak; 0 adds nothing.
   * - ``f_hz``
     - Hz
     - ``1000000000.0``
     - in (0, fs / 2)
     - Its frequency. The clauses bound it: 100 MHz to 2 GHz (121.8.10.1), above 200 MHz (P802.3dj D3.3 180.9.15 and its followers).
   * - ``phase_rad``
     - rad
     - ``0.0``
     - any
     - Its phase at sample 0.

Noise
-----

It is a deterministic tone, not a noise source: it declares none.

Engine views
------------

**Time-domain engine (process view).** A ``"waveform"`` chunk in and out, the tone added.

**Statistical engine, on a link.** Refused (:func:`~linkelf.engines.statistical.walk.time_domain_stages`): a tone is not a noise
spectrum.

**Statistical engine, on a sheet.** No counterpart: a sheet's link that holds one is refused by
:func:`~linkelf.system.lower.lower`, with the walk's message, so the two statistical entries agree.

**Linear view.** None.

**Two-port view.** None.

.. list-table::
   :header-rows: 1
   :widths: 22 30 24 24

   * - Setting
     - ``process``
     - ``linear()``
     - Statistical engine
   * - ``amplitude_v``, ``f_hz``, ``phase_rad``
     - The tone.
     - None.
     - Refused.

Loop and modes
--------------

No loop. A calibration sets ``amplitude_v`` (:mod:`linkelf.system.stressed_rx`).

Relation to the standard
------------------------

IEEE Std 802.3-2022 121.8.10.1 and 121.8.10.2 (the interferer's range, and its part in setting SECQ), followed by 122.8.10, 124.8.10,
140.7.13 and 151.8.13; P802.3dj D3.3 180.9.15 to 183.9.15 (above 200 MHz).

Validation
----------

- Tests: the block's tone, chunked as one; its frequency's range in a calibration; the calibration
  with it.

Not modelled
------------

A generator's harmonics and its own noise.

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import SineInterferer
>>> tb = TimeBase(ui_s=1e-10, samples_per_ui=4)
>>> si = SineInterferer("si", tb, amplitude_v=0.5, f_hz=10e9)
>>> si.process(Chunk(np.zeros(4), 0, tb, "waveform", "V"), si.init_state(tb, None)).out.values.round(12).tolist()
[0.0, 0.5, 0.0, -0.5]
