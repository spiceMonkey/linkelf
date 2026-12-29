ImagingFiber
============

:class:`~linkelf.blocks.optical.ImagingFiber` is in ``linkelf.blocks.optical``.

What it models
--------------

A length of an imaging fiber's core for a light-emitting diode's light: its loss, and how its glass and its angles spread a pulse. The light is tens of nanometres wide, in very many modes with no phase between them, so nothing beats: every colour and every angle carries its own share of the power
with its own delay, and the shares add.

Model and equations
-------------------

The core is a :class:`~linkelf.core.signal.optical.imaging_fiber.StepCore`. With :math:`s(\lambda)` the light's spectrum, a Gaussian of full width ``width_m``, and :math:`N(\lambda)` the glass's group index by Sellmeier's law, a power leaves with the response

.. math::

   H(f) = \int s(\lambda)\, e^{-j 2\pi f L (N(\lambda) - N_0)/c}\, d\lambda \cdot \int_0^1 e^{-j 2\pi f L \frac{N_0}{c} \left( \frac{1}{\sqrt{1 - xU}} - 1 \right)} dx .

**The glass.** Silica's dispersion is -900 ps/(nm km) at 430 nm, fifty times its value at 1550 nm. With 20 nm of light the power's bandwidth is 8.2 GHz after 3 m, 2.5 after 10 and 0.8 after 30. The whole curve :math:`N(\lambda)` is kept; what lies beyond a constant dispersion is worth little,
2 % of the rms delay.

**The angles.** A ray at an angle takes longer. Light that fills an aperture evenly spreads by :math:`U = (\mathrm{aperture}/n)^2`: 5 ps a metre at 0.07, 180 at 0.4. ``light_aperture`` is 0 unless given.
:meth:`~linkelf.core.signal.optical.imaging_fiber.StepCore.with_bandwidth` gives the aperture a measured bandwidth leaves room for.

**The launch sets that aperture.** A channel is many cores side by side, and what lands on the cladding between them is lost: a part :math:`F` of its face is core (:func:`~linkelf.core.signal.optical.imaging_fiber.bundle_fill`). No lens makes light brighter: a diode :math:`D_s` wide that shines alike in all directions gives a channel
:math:`D_c` wide at most

.. math::

   F \cdot \min\left(1, (\mathrm{aperture}\, D_c / D_s)^2\right)

of its light (:func:`~linkelf.core.signal.optical.imaging_fiber.most_launched`). So a stated launch loss needs an aperture (:func:`~linkelf.core.signal.optical.imaging_fiber.least_aperture`), the light saved at the launch is paid for in the fiber, and no aperture saves what the cladding takes.
A 5 um diode can give one 4 um core of aperture 0.39 a tenth of its light. The fiber of a published link has some 5,000 cores of 4 um in 0.5 mm, a third of its face: 8.7 dB into a channel of it 20 um wide fills 0.16 of aperture, and into one 35 um wide 0.09. Were the face all core it would be 0.09 and 0.05. Other silica bundles are
a fifth to two fifths core, and one of polymer, which loses 1 dB a metre, nine tenths. The fill has no default: 1 is one core as wide as the channel, and is said.

**The glass follows from the core's own aperture.** :meth:`~linkelf.core.signal.optical.imaging_fiber.StepCore.for_aperture` gives the germania it takes over a silica cladding: 0.3 to 0.38 ask for a fifth to a third, and its dispersion is then a fifth to a third above silica's.

**The output is a power, written as a field** with no phase, as a :doc:`MultimodeFiber <multimode_fiber>`'s is, and a block that acts on the field is refused after it. A second span's length goes into this block: each colour is as late in the second span as in the first. A laser's light is refused: it disperses as a field.

*Reference:* The glass: silica by I. H. Malitson, J. Opt. Soc. Am. 55, 1205 (1965), germania and the mixture by J. W. Fleming, Appl. Opt. 23, 4486 (1984). The core's 4 um and some 5,000 of them in 0.5 mm: B. Pezeshki et al., paper F3A.1, OFC 2021. The loss, 0.2 dB/m: B. Pezeshki, CS MANTECH 2022. Other bundles' fill and aperture: S. N. Richards et al., arXiv:1701.03760, and G. Weinberg et al., arXiv:2402.00148. Assumed: silica's own core glass, which no source prints for that fiber, and light that fills its aperture evenly.

Knobs
-----

.. block-knobs: ImagingFiber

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
   * - ``width_m``
     - m
     - ``2e-08``
     - 0 to 100 nm
     - The light's spectrum's full width, in wavelength; its middle is the carrier's.
   * - ``core``
     - —
     - ``None``
     - :class:`~linkelf.core.signal.optical.imaging_fiber.StepCore`
     - The core and how the light fills it; ``None``: 4 um of silica, no spread of angles.
   * - ``attenuation_db_per_m``
     - dB/m
     - ``0.2``
     - 0 or more
     - Loss (power). A knob.

Noise
-----

None. Light of so many modes and colours has none worth the name (:doc:`micro_led`).

Engine views
------------

**Time-domain engine (process view).** A ``"field"`` chunk in and out: the power, summed over an FIR of taps that are 0 or more, its root handed on. The taps' last inputs stay in its state, so the result is the same to the bit whatever the chunk size.

**Statistical engine.** It acts on the light's power, which the statistical engine does not follow; a link with it runs in the time domain.

**Linear view.** None; :meth:`~linkelf.blocks.optical.ImagingFiber.intensity_response` gives the detected response.

Loop and modes
--------------

No loop drives it. ``bypass=True`` hands the light on untouched.

Relation to the standard
------------------------

None: no 802.3 PMD uses such a fiber.

Validation
----------

- Tests: the dispersion against Sellmeier's law differentiated apart, the response against the integral on another grid and against rays drawn over the solid angle, the first order's limit for a narrow spectrum, a bandwidth's aperture and back, the taps against the response,
  the block against its taps, its chunks, its refusals, and what may stand beside it in a link.
- Published figures: at 10 Gb/s the dispersion's penalty after 1, 2 and 3 m is 0.4, 1.0 and 1.8 dB where 1.0, 2.0 and 2.7 were measured. All three are low; a core of aperture 0.38 by its germania gives 0.6, 1.5 and 3.2, and one of 0.3 gives 0.5, 1.2 and 2.5. The source prints neither the glass nor the aperture.
- A published prototype's bit error ratios over 10, 20 and 30 m at 1.3 to 2 Gb/s, whose diode and receiver are not printed: with one number fitted, two of the five blind bars lie within a decade or a decibel. The diode taken decides most: over the five the light is 5.5 dB rms off with a display diode, 1.7 with the 2021 wafer's and 1.4 with the 2025 one's; the model falls faster with the length than the prototype.

Not modelled
------------

Light that crosses from core to core (crosstalk) or from angle to angle, the steep angles' higher loss, the loss's colour, cores of different sizes, and the coupling at either end, which an :doc:`OpticalAttenuator <coupler>` holds.

Example
-------

>>> from linkelf.blocks import ImagingFiber
>>> from linkelf.core.types import TimeBase
>>> tb = TimeBase(ui_s=1 / 4e9, samples_per_ui=32)
>>> f = ImagingFiber("fiber", tb, length_m=10.0)
>>> round(f.loss_db, 1), round(f.core.bandwidth_hz(10.0, 430e-9, f.width_m) / 1e9, 2)                  # dB, GHz
(2.0, 2.46)
