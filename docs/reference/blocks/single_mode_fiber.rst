SingleModeFiber
===============

:class:`~linkelf.blocks.optical.SingleModeFiber` is in ``linkelf.blocks.optical``.

What it models
--------------

A length of standard single-mode fiber: its loss, its chromatic dispersion and, on request, its polarization mode dispersion (PMD),
which act on the field. After a square-law
detector dispersion fades the detected response to notches, which is why the optical signal is a field and not a power.
A fiber of many modes is :doc:`multimode_fiber`. One of a single mode at 1060 nm is this block with its own figures, for
example ``dispersion_ps_per_nm_km=-31.0`` and ``attenuation_db_per_km=0.77`` (E. Simpanen et al., J. Lightwave Technol. 37(13), 2019).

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

**Polarization mode dispersion** (:mod:`linkelf.core.signal.optical.pmd`). To first order a fiber carries light in two orthogonal
principal states that part by the differential group delay :math:`\Delta\tau` (DGD). With the mean delay taken out, its Jones matrix is

.. math::

   J(f) = \cos(\pi f \Delta\tau)\, I - j \sin(\pi f \Delta\tau)\; \hat{s}\cdot\vec{\sigma},

:math:`\hat{s}` the slow state's Stokes vector. The photodiode adds the two states' powers, so light with a share g of its power in the
slow state is detected with the response :math:`|H(f)|^2 = 1 - 4g(1-g)\sin^2(\pi f \Delta\tau)`, worst at a half:
:math:`|\cos(\pi f \Delta\tau)|`. At 106.25 GBd a DGD of 2.24 ps costs 0.62 dB at the Nyquist frequency, and at 212.5 GBd 2.7 dB (20 log of the detected amplitude).

- ``dgd_ps`` states the DGD, between linear states with the slow one at ``launch_angle_deg`` to the light's x (:math:`g = \cos^2`).
- ``pmd_ps_per_sqrt_km`` gives the fiber's PMD coefficient: the mean DGD is the coefficient times the root of the length, and each run
  draws its own fiber from its seed, three Gaussian components per section, so its DGD is Maxwellian (above 3 times the mean with a
  probability of 4.2e-5). One section is first-order PMD; with more, the DGD and the states change with frequency.

A fiber's PMD drifts over minutes to hours, so it stands still in a run: run several seeds for the spread, or state the DGD an
allowance is written for. It runs as four FIRs after the dispersion's, which hold J within about 1.5e-5 to a quarter of the sample rate.

*Reference:* G. P. Agrawal, *Fiber-Optic Communication Systems*, 4th ed.; the fiber's small-signal response with chirp, F. Devaux, Y. Sorel and J. F. Kerdiles, J. Lightwave Technol. 11(12), 1993.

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
   * - ``dgd_ps``
     - ps
     - ``None``
     - 0 or more
     - A stated DGD, whatever the length; ``None`` or 0: none. A knob.
   * - ``launch_angle_deg``
     - deg
     - ``45.0``
     - any
     - With ``dgd_ps``: the slow state's angle to x; 45 splits the power in half. A knob.
   * - ``pmd_ps_per_sqrt_km``
     - ps/√km
     - ``0.0``
     - 0 or more
     - The PMD coefficient, its DGD drawn per run; not with ``dgd_ps``. A knob.
   * - ``pmd_sections``
     - —
     - ``1``
     - 1 or more
     - With the coefficient: the sections drawn.
   * - ``output_rotation_deg``
     - deg
     - ``0.0``
     - any
     - Turns both polarizations at the output, for a part that takes one only. A knob.

Noise
-----

None.

Engine views
------------

**Time-domain engine (process view).** A ``"field"`` chunk in and out; every polarization component gets the same transfer, unless
the fiber has PMD or an output rotation: then it is polarization-dependent, configure gives the link two components, and the four
FIRs' centre adds to its delay.
The last N - 1 inputs stay in its state, so the result does not depend on the chunk size, and a carrier that moves during a
run is refused.

**Statistical engine.** An optical link's curves are not linear (the modulator's, the photodiode's square law), so the statistical
engine refuses it, its message naming the curved blocks and the time-domain engine, which runs it (:doc:`/guide/time_domain`); there the laser's noise riding on the field crosses the fiber as the field does.

**Linear view.** With ``wavelength_nm`` and no PMD, the FIR's response on the field at two-sided offsets from the carrier, delay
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
- Tests: PMD. The detected power of a random waveform is the two states' shares, each by its own delay, within
  3e-5; a null where the halves are half a cycle apart; the DGD read back from the Jones matrix; the Maxwellian's tail at 3 to 4 times
  the mean and the mean and spread of 20,000 drawn fibers, at 1 and 20 sections; the chunks; off, the fiber without it to the bit.
- Tests: a Mach-Zehnder link's detected response with 4 and 6 ps of DGD, through the engine.

Not modelled
------------

The rotation of the light's polarization but for ``output_rotation_deg`` (the light leaves in its launched polarization at the
carrier, as through an ideal polarization controller), a PMD that drifts during a run, polarization-dependent loss, fiber
nonlinearity, and reflections, which :doc:`reflections` adds.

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
>>> SingleModeFiber("split", tb, length_m=2e3, pmd_ps_per_sqrt_km=0.1).mean_dgd_ps     # ps, the mean of the drawn DGD
0.14142135623730953
