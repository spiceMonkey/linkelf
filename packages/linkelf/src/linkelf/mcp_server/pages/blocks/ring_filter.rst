RingFilter
==========

:class:`~linkelf.blocks.optical.RingFilter` is in ``linkelf.blocks.optical``.

What it models
--------------

An add-drop ring between two buses, the filter of a wavelength demultiplexer: the light near the ring's resonance couples into the
ring from the input bus and out of it onto the drop bus, and the rest passes on the input bus to the through port. The block
passes one port on, the drop port by default (the lane the filter picks out) or the through port (the lanes it leaves). It is
passive and linear in the field.

Model and equations
-------------------

The ring is one mode of amplitude :math:`a`, coupled to the input bus at :math:`1/\tau_e`, to the drop bus at :math:`1/\tau_d`, and
losing :math:`1/\tau_l`:

.. math::

   \frac{da}{dt} = \Bigl(j\omega_0 - \frac{1}{\tau}\Bigr) a + \kappa_e\, s_{in}, \qquad s_{through} = s_{in} - \kappa_e a, \qquad
   s_{drop} = -\kappa_d a, \qquad \frac{1}{\tau} = \frac{1}{\tau_e} + \frac{1}{\tau_d} + \frac{1}{\tau_l},

:math:`\kappa = \sqrt{2/\tau}` of each coupling and :math:`\omega_0 = 2\pi(f_{res} - f)` (B. E. Little et al., "Microring resonator
channel dropping filters", J. Lightwave Technol. 15(6), 1997). It is the all-pass ring with the drop's coupling as one more loss,
so the block runs :func:`~linkelf.core.signal.optical.microring.micro_ring_read` (exact for a field held over each sample, stable
for any step) and reads the drop as :math:`s_{drop} = \sqrt{\tau_e/\tau_d}\,(s_{through} - s_{in})`. In the steady state
(:func:`~linkelf.core.signal.optical.microring.ring_add_drop_transmission`)

.. math::

   t = \frac{1/\tau_l + 1/\tau_d - 1/\tau_e - j\omega_0}{1/\tau - j\omega_0}, \qquad
   d = \frac{-2\sqrt{1/(\tau_e \tau_d)}}{1/\tau - j\omega_0}, \qquad
   |t|^2 + |d|^2 + \frac{4/(\tau_e\tau_l)}{1/\tau^2 + \omega_0^2} = 1.

The block is given by its linewidth (FWHM :math:`= f_{res}/Q_L`), its intrinsic :math:`Q_i` and the drop's share of the coupling
(:func:`~linkelf.core.signal.optical.microring.add_drop_rates`): :math:`1/\tau = \pi\,\mathrm{FWHM}`, :math:`1/\tau_l = \pi f_{res}/Q_i`.
With equal couplings the drop passes :math:`(1 - Q_L/Q_i)^2` on resonance, so a wider filter loses less (0.92 dB at 57.2 GHz and
:math:`Q_i` 40,000, 1.34 dB at 40 GHz, 0.51 dB at 100 GHz); a neighbour :math:`\Delta f` away is isolated by
:math:`10\log_{10}(1 + (2\Delta f/\mathrm{FWHM})^2)` dB (:meth:`~linkelf.blocks.optical.RingFilter.isolation_db`: 22.9, 28.9 and
32.5 dB at 400, 800 and 1200 GHz for 57.2 GHz).

That is one resonance. A ring has one every free spectral range (FSR, ``fsr_hz``), and a neighbour then sees every order at once.
With an FSR the block's steady state is the exact ring of round trip :math:`T = 1/\mathrm{FSR}`, its rates per round trip
(:math:`r_e = e^{-T/\tau_e}`, :math:`r_d = e^{-T/\tau_d}`, :math:`a = e^{-T/\tau_l}`, :math:`\phi = 2\pi(f_{res} - f)T = \omega_0 T`):

.. math::

   t = \frac{r_e - r_d a\, e^{j\phi}}{1 - r_e r_d a\, e^{j\phi}}, \qquad
   d = \frac{-\sqrt{(1 - r_e^2)(1 - r_d^2)\,a}\; e^{j\phi/2}}{1 - r_e r_d a\, e^{j\phi}}, \qquad
   \text{isolation} = 10\log_{10}\Bigl(1 + \frac{4\rho\sin^2(\pi\Delta f/\mathrm{FSR})}{(1 - \rho)^2}\Bigr),

:math:`\rho = r_e r_d a = e^{-\pi\,\mathrm{FWHM}/\mathrm{FSR}}`, which near each resonance is the coupled-mode ring
(the linewidth within 0.1 %, the drop's peak within 0.002 dB). The neighbours interfere: with the design's FSR of 1.99 THz a
57.2 GHz filter isolates 22.35, 26.5 and 26.45 dB at 400, 800 and 1200 GHz, where one resonance gives 22.9, 28.9 and 32.5 dB and the
nearest order alone 28.8 dB at 1200 GHz. In time the block runs the nearest order's coupled-mode ring (with the drop's sign of that
order) and adds the other orders' still response at the carrier: a still field gets the exact ring to 1e-12, and a modulated one
within 0.011 dB of it within 13 GHz of a resonance, under 0.11 dB 26.6 GHz away at a neighbour 1,200 GHz off.

*Reference:* B. E. Little et al., J. Lightwave Technol. 15(6), 1997.

Knobs
-----

.. block-knobs: RingFilter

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
   * - ``linewidth_hz``
     - Hz
     - required
     - above 0, wider than the loss alone gives
     - FWHM of the resonance with both buses, :math:`f_{res}/Q_L`.
   * - ``q_intrinsic``
     - —
     - ``inf``
     - above 0
     - :math:`Q_i`, the ring's own loss; ``inf`` a lossless ring.
   * - ``drop_share``
     - —
     - ``0.5``
     - (0, 1)
     - The drop bus's share of the coupling; 0.5 equal couplings.
   * - ``detuning_hz``
     - Hz
     - ``0.0``
     - any
     - :math:`f_{res}` less the chunk's carrier: 0 a filter tuned to its lane. A knob.
   * - ``resonance_hz``
     - Hz
     - ``None``
     - above 0
     - :math:`f_{res}` itself, in place of ``detuning_hz``, for lanes on carriers of their own through one filter.
   * - ``port``
     - —
     - ``'drop'``
     - ``"drop"`` or ``"through"``
     - The port the block passes on.
   * - ``fsr_hz``
     - Hz
     - ``None``
     - finite, above the linewidth
     - The ring's free spectral range: every order of the ring, the exact ring in the steady state. ``None``: one resonance.

Noise
-----

None of its own.

Engine views
------------

**Time-domain engine (process view).** A ``"field"`` chunk in and out, every polarization component filtered alike; the ring is
stepped exactly over each sample's hold and both ports are read at its middle, as the all-pass ring is; its
amplitude is carried across chunks, and a run starts in the steady state of its first sample. Its stages are the resonator (which
runs) and its curve, the identity: it is linear in the field. It observes ``"power_w"``.

**Statistical engine.** None: the block has no linear view.

**Linear view.** None. ``transmission()`` gives the port's steady field transmission at an offset from the carrier, and
``isolation_db()`` the drop's isolation of a neighbour, both with every order when ``fsr_hz`` is given.

Loop and modes
--------------

No loop. Its thermal tuning is held where it is set. It can be bypassed: the field passes unchanged.

Relation to the standard
------------------------

The OCI MSA's and IEEE 802.3's optical receivers are specified at their input (sensitivity, stressed sensitivity, the
neighbours' power), not their demultiplexer; the filter's loss and isolation enter those figures through the link's run.

Validation
----------

- power conserved to 1e-14 with the loss's share; the drop's peak, its loss with
  equal couplings and at critical coupling (5.11 and 9.54 dB at :math:`Q_L` 4,000 and :math:`Q_i` 9,000); the isolation at 400,
  800 and 1200 GHz and at half and one FWHM (3.01 and 6.99 dB); the block's still field at its steady state to 1e-12, a tone through
  it at the exact recursion's response, read at the hold's middle, to 1e-9; with an FSR, the isolation against the closed form to 1e-12, one resonance and the
  nearest order beside it, the linewidth and the drop's peak, a lossless ring's power, a still field through the block at six
  detunings (two near other orders) at the exact ring to 1e-12; the refusals.
- its detuning moved through a link gives the filter built with that value;
  on a minimal link after a ring modulator its output in the time domain is its own process of the ring's output, to 1e-12, and a
  still field settles to its steady drop; the statistical engine refuses the link (its ring and photodiode).

Not modelled
------------

The other orders' memory in time (their still response is taken; see above), backscatter's splitting of the resonance, a coupling that changes with
wavelength, thermal drift and the tuning loop, polarization (every component filtered alike), light reflected back by the ring.

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import RingFilter
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)
>>> demux = RingFilter("demux", tb, 57.2e9, q_intrinsic=40000.0)
>>> x = Chunk(np.full(64, np.sqrt(1e-3) + 0j), 0, tb, "field", "sqrt(W)", carrier_hz=228.8e12)
>>> p = np.abs(demux.process(x, demux.init_state(tb, None)).out.values) ** 2 / 1e-3
>>> round(float(10 * np.log10(p[-1])), 2), np.round(demux.isolation_db([400e9, 800e9]), 1).tolist()
(-0.92, [22.9, 28.9])
