SingleModeFiber
===============

:class:`~linkelf.blocks.optical.SingleModeFiber` is in ``linkelf.blocks.optical``.

What it models
--------------

A length of standard single-mode fiber: its loss and its chromatic dispersion, which act on the field. After a square-law
detector dispersion fades the detected response to notches, which is why the optical signal is a field and not a power.

Model and equations
-------------------

On the complex envelope (convention of :mod:`linkelf.core.signal.optical.field`, the group delay taken out):

.. math::

   H(f) = 10^{-aL/20}\, \exp\!\left(-j\frac{\beta_2}{2} L \omega^2 - j\frac{\beta_3}{6} L \omega^3\right), \quad \omega = 2\pi f,

with :math:`\beta_2, \beta_3` from D and S at the carrier (:func:`~linkelf.core.signal.optical.fiber.dispersion_to_beta`), and D from the fit
:math:`D(\lambda) = (S_0/4)(\lambda - \lambda_0^4/\lambda^3)` unless D is given (:func:`~linkelf.core.signal.optical.fiber.smf_dispersion_ps_per_nm_km`).
The fiber takes its wavelength from the chunks' carrier. It runs as the FIR of :func:`~linkelf.core.signal.optical.fiber.fiber_fir`: N
complex taps, centred, so its output is delayed by N/2 samples. ``"periodic"`` is H on the N-point grid: over a periodic
record of N samples its output is :func:`~linkelf.core.signal.optical.fiber.apply_fiber` on that record, exactly, and between the grid's
frequencies it ripples by about 1e-3. The default design, ``"window"``, is the same under a Tukey window; in band it is
within about 1e-6 of H. N is by default a power of 2 of at least four times the response's length
(:func:`~linkelf.core.signal.optical.fiber.fiber_spread_s`) and at least 256; a fiber with no length or no dispersion is one tap, the loss.

Knobs
-----

.. block-knobs: SingleModeFiber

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
   * - ``length_m``
     - m
     - ``0.0``
     - 0 or more
     - Length; 0 is a through. A knob.
   * - ``attenuation_db_per_km``
     - dB/km
     - ``0.0``
     - 0 or more
     - Loss (power). A knob.
   * - ``dispersion_ps_per_nm_km``
     - ps/(nm km)
     - ``None``
     - any
     - D at the carrier; ``None``: from the fit below.
   * - ``slope_ps_per_nm2_km``
     - ps/(nm² km)
     - ``None``
     - any
     - S at the carrier, with D; ``None``: 0.
   * - ``zero_dispersion_wavelength_nm``
     - nm
     - ``1312.0``
     - above 0
     - λ0 of the fit (not a standard's worst case).
   * - ``zero_dispersion_slope_ps_per_nm2_km``
     - ps/(nm² km)
     - ``0.092``
     - any
     - S0 of the fit.
   * - ``wavelength_nm``
     - nm
     - ``None``
     - above 0
     - The carrier, for the linear view; a run then refuses another. ``None``: the first chunk's carrier.
   * - ``n_taps``
     - —
     - ``None``
     - 1 or more
     - Taps of the FIR; ``None``: the default above.
   * - ``fir_design``
     - —
     - ``'window'``
     - ``"window"`` or ``"periodic"``
     - As :func:`~linkelf.core.signal.optical.fiber.fiber_fir`.

Noise
-----

None.

Engine views
------------

**Time-domain engine (process view).** A ``"field"`` chunk in and out; every polarization component gets the same transfer.
The last N - 1 inputs stay in its state, so the result does not depend on the chunk size, and a carrier that moves during a
run is refused.

**Statistical engine.** An optical link is taken by its symbol patterns (:func:`~linkelf.engines.statistical.patterns.pattern_walk`): the block runs in a noiseless
pass of the time-domain engine, and the laser's noise riding on the field crosses it as the field does.

**Linear view.** With ``wavelength_nm``, the FIR's response on the field at two-sided offsets from the carrier, delay
included.

Loop and modes
--------------

No loop drives it. A bypassed fiber passes the field unchanged.

Relation to the standard
------------------------

ITU-T G.652 and the IEEE 802.3 single-mode PMD clauses bound λ0 and S0 in the fit's form; their texts are not covered by
LinkElf, so the defaults are LinkElf's values, marked unverified in :mod:`linkelf.core.signal.optical.fiber`.

Validation
----------

- Tests: the periodic design equals :func:`~linkelf.core.signal.optical.fiber.apply_fiber` on a periodic
  record whatever the chunks; the windowed design holds it on a band-limited record and holds H in band at four wavelengths;
  the same transfer on each component; chunk independence; a zero-length fiber is a through; a lossless fiber keeps the
  power; the linear view against the FIR; the refusals.
- Tests: through the engine, the dispersion notch of a Mach-Zehnder's detected response
  where :func:`~linkelf.core.signal.optical.fiber.dispersion_notch_frequencies_hz` puts it, without chirp and with, and the chunked fiber
  against the one-shot transfer on the same record.

Not modelled
------------

PMD (about 0.3 ps over 10 km against a 9.4 ps symbol at 106 GBd), fiber nonlinearity, reflections and MPI.

Example
-------

>>> from linkelf.core.types import TimeBase
>>> from linkelf.blocks import SingleModeFiber
>>> tb = TimeBase(ui_s=1 / 106.25e9, samples_per_ui=8)
>>> smf = SingleModeFiber("smf", tb, length_m=10e3, attenuation_db_per_km=0.35, wavelength_nm=1271.0)
>>> round(smf.dispersion_at(1271e-9)[0], 3), smf.n_taps_at(1271e-9), smf.delay_samples_at(1271e-9)
(-3.958, 1024, 512)
>>> SingleModeFiber("short", tb).n_taps_at(1271e-9)
1
