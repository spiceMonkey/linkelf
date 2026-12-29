MultimodeFiber
==============

:class:`~linkelf.blocks.optical.MultimodeFiber` is in ``linkelf.blocks.optical``.

What it models
--------------

A length of graded-index multimode fiber, as short VCSEL links use: its loss, the chromatic dispersion on the light's field, and its mode
groups, each with its own delay, whose powers add at the detector. The groups' delays come from the fiber's profile and glass at the
light's wavelength, so a fiber made for 850 nm is slow at 1060 nm without being told so.

Model and equations
-------------------

The fiber is a :class:`~linkelf.core.signal.optical.multimode.GradedIndexFiber`: a core whose index falls as
:math:`n^2(r) = n_1^2 (1 - 2\Delta (r/a)^g)` in silica, its centre doped with germania to the numerical aperture. Its modes fall into groups
:math:`\mu = 1 \dots M` of one propagation constant (Gloge and Marcatili 1973; Olshansky and Keck 1976):

.. math::

   \beta_\mu = n_1 k \sqrt{1 - 2\Delta\, (\mu/M)^{2g/(g+2)}}, \quad M = a n_1 k \sqrt{\frac{\Delta g}{g+2}}, \quad
   \tau_\mu = \frac{L}{c} \frac{d\beta_\mu}{dk},

the glasses' dispersion in the derivative. The delays lie closest at one exponent g, which moves with the wavelength
(:func:`~linkelf.core.signal.optical.multimode.optimum_exponent`). A made fiber misses its profile in two ways, both fitted. Its exponent is
the best at some other wavelength than the one asked for: measured fibers sold for 850 nm peak anywhere from about 800 to 930 nm. And its
index strays from any power law by parts in a million, which scatters the groups' delays by an rms :math:`\sigma`
(``delay_scatter_s_per_m``). A bandwidth at one wavelength fixes the scatter
(:meth:`~linkelf.core.signal.optical.multimode.GradedIndexFiber.with_bandwidth`) and tells nothing of other wavelengths; bandwidths at two fix both
(:meth:`~linkelf.core.signal.optical.multimode.GradedIndexFiber.with_bandwidths`).

The scatter's response is the **average over fibers** with that scatter. A single fiber has some 14 groups with delays of its own: 2,000 drawn with
the scatter that averages to 4,000 MHz km have from 3,000 to 7,900 themselves (5th to 95th percentile). The launch shares the light among
the groups: a centred Gaussian spot, an assumption, its diameter stated with each fiber.

In a run the field E passes the chromatic dispersion first, with the laser's chirp on it, as in a
:doc:`single-mode fiber <single_mode_fiber>`: every mode carries it. Then the powers:

.. math::

   P(t) = \sum_\mu p_\mu\, |E(t - \tau_\mu)|^2, \qquad
   \frac{P(f)}{|E|^2(f)} = e^{-(2\pi f \sigma L)^2/2} \sum_\mu p_\mu\, e^{-j 2\pi f (\tau_\mu - \bar\tau)},

since the modes are orthogonal over the detector's face and their beats cancel there.

**A light-emitting diode's light** (:doc:`MicroLed <micro_led>`) has no field to disperse: it is tens of nanometres wide, in every mode, a power from the start. Given its width, ``light_width_m``, the block carries every colour of a Gaussian spectrum in its own mode groups, each with its own delay, and adds the powers
(:meth:`~linkelf.core.signal.optical.multimode.GradedIndexFiber.wide_response`). At 430 nm the colours decide: 20 nm of them spread by 82 ps rms over 10 m, where all the modes of a fiber made for 850 nm, whose profile is wrong there, spread by 9. The bandwidth is 2.3 GHz over 10 m and falls as the length. No optics make such
light brighter, so a graded core takes at most :math:`\frac{g}{g+2} (2 a\,\mathrm{NA} / D)^2` of a diode's :math:`D` wide (:meth:`~linkelf.core.signal.optical.multimode.GradedIndexFiber.most_launched`), half a step index's, and one lens somewhat less
(:meth:`~linkelf.core.signal.optical.multimode.GradedIndexFiber.launched_by_lens`). A fiber so told takes such light alone, and one not told refuses it.

**The output is a power, written as a field.** No single field leaves a multimode fiber. The block hands on :math:`\sqrt{P(t)}` with no phase,
from which a photodiode, an attenuator or a coupler's plain loss gives the right power. Anything that acts on the field would be wrong
after it: a second fiber would disperse light with no chirp and too narrow a spectrum, a ring would filter that spectrum, a reflection
would add in amplitude what adds in power. A link with such a block after this one is refused when it is built. Give a second span's
length to this block.

:mod:`linkelf.profiles.multimode_fiber` holds three fibers, each value marked by where it comes from:

.. list-table::
   :header-rows: 1
   :widths: 26 20 27 27

   * - Fiber
     - Fitted to
     - Modal bandwidth at 1060 nm
     - 50 m at 32 Gb/s, 1060 nm
   * - ``made_for_1060nm``, 30 um spot
     - 4,000 MHz km at 1060 nm
     - 4,000 MHz km
     - -0.24 dB at 16 GHz
   * - ``om4``, a worst case, 40 um spot
     - 4,700 MHz km at 850 nm, 1,460 at 953 nm
     - 930 MHz km
     - -4.4 dB at 16 GHz
   * - ``om5``, a worst case, 40 um spot
     - 4,700 MHz km at 850 nm, 2,470 at 953 nm
     - 1,280 MHz km
     - -2.3 dB at 16 GHz

The decibels are the detected signal's, 20 log. The two grades are fibers as slow away from 850 nm as their grade's guidance allows, best at 796
and 857 nm; a typical one is faster. With a 30 um spot no profile falls to the guidance's 1,460 MHz km at 953 nm, so theirs is 40 um, still
inside the limits of the 10 Gb/s launch.

*Reference:* the mode groups, D. Gloge and E. A. J. Marcatili, Bell Syst. Tech. J. 52, 1973, and R. Olshansky and D. B. Keck, Appl. Opt. 15, 1976; the glasses, I. H. Malitson, J. Opt. Soc. Am. 55, 1965, and J. W. Fleming, Appl. Opt. 23, 1984; the fibers of the catalogue, each value with its own source, :mod:`linkelf.profiles.multimode_fiber`.

Knobs
-----

.. block-knobs: MultimodeFiber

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
     - Length; 0 is a through, the field untouched. A knob.
   * - ``fiber``
     - —
     - ``None``
     - :class:`~linkelf.core.signal.optical.multimode.GradedIndexFiber`
     - The profile, its error and the launch; ``None``: made for 1060 nm, 4,000 MHz km there.
   * - ``attenuation_db_per_km``
     - dB/km
     - ``0.0``
     - 0 or more
     - Loss (power). A knob.
   * - ``wavelength_nm``
     - nm
     - ``None``
     - above 0
     - The carrier, for ``intensity_response``; a run then refuses another. ``None``: the first chunk's.
   * - ``n_taps``
     - —
     - ``None``
     - 1 or more
     - Taps of the chromatic dispersion's FIR; ``None``: a power of 2, four times its response and at least 256.
   * - ``light_width_m``
     - m
     - ``0.0``
     - 0 to 100 nm
     - The full width, in wavelength, of a light-emitting diode's spectrum; 0: a laser's line, a field.

Noise
-----

None. Modal noise and mode partition noise are not modelled (below).

Engine views
------------

**Time-domain engine (process view).** A ``"field"`` chunk in and out. The last inputs of both FIRs stay in its state, and every
sample's sum is made in one order, so the result is the same to the bit whatever the chunk size. The delays are shared between the
samples about them, which costs a tone at f at most :math:`(\pi f \Delta t)^2/2` of its size. 100,000 UI at 32 samples take about 4 s.

**Statistical engine.** Refused, as every optical link is: its curves are not linear (:doc:`/guide/time_domain`).

**Linear view.** None on the field. :meth:`~linkelf.blocks.optical.MultimodeFiber.intensity_response` gives the detected response to a small
modulation, the chromatic dispersion's with a chirp factor times the groups'.

Loop and modes
--------------

No loop drives it. A bypassed fiber passes the field unchanged.

Relation to the standard
------------------------

A grade (OM3, OM4, OM5) states a least effective modal bandwidth over a set of laser launches at 850 nm, OM5 at 953 nm too, and IEC 60793-2-10 gives
guidance for OM4 between them, read here off a published drawing of it, not its text. The model fits those numbers with one launch: a
fiber that meets them, not the standard's test.

Validation
----------

- Tests: the closed form against every mode solved on a radial grid, the lower groups' delays within 1
  ps/km; its limits, a step of index and the best exponent; the glass; the launch's encircled flux; the bandwidth and its fitted scatter;
  the block in time against exact delays and against its declared response, with chirp; energy; chunks to the bit; what a link refuses
  after it. For a diode's light: at 430 nm the closed form against the solved modes, the wide response against a sum over finer colours, the
  launch against rays drawn from the source, the block in time against its taps.
- against published figures:

  - chromatic dispersion -92 and -33 ps/(nm km) at 850 and 1060 nm (published -90 to -96, -31 to -34); the group index 1.480 (1.482);
  - OM4 between its two fitted points: 2,195 and 1,751 MHz km at 900 and 930 nm against the guidance's 2,200 and 1,700;
  - bandwidth against the exponent about its best: within 20 % of a published curve at five of six distances from it;
  - **missed:** OM4 beyond them, at 1000 nm: 1.16 GHz km against 0.73 on a published curve of a minimum fiber. A minimum OM4 fiber at 1060 nm may be slower than
    the 930 above;
  - **missed:** OM5 at 930 nm, 3,180 MHz km against 2,550: its specification is straight lines between points, below any one fiber;
  - **missed:** the best exponent itself, 2.027 and 1.972 at 850 and 1060 nm for a contrast of 1 % where the review gives 2.100 and 2.055. It
    rests on a small difference of two glasses' dispersions, and the review may use the formula without its term in the contrast squared. An exponent is
    therefore said here by the wavelength it is best at, and what a link feels is the shift between two: -0.055, there -0.045;
  - **missed:** the zero of the dispersion, 1295 nm against a data sheet's 1297 to 1315.

Not modelled
------------

Modal noise (a connector, a lens or a detector that takes some modes and not others), mode partition (a laser's modes at different
wavelengths, sharing its power by turns), modes changing into one another along the fiber or at a connector, the higher groups' extra
loss, the last groups' early arrival where a real core stops, an offset launch but by ``powers``, crosstalk between the cores of a
multicore fiber, and nonlinearity.

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import TimeBase
>>> from linkelf.blocks import MultimodeFiber
>>> from linkelf.profiles.multimode_fiber import multimode_fiber
>>> tb = TimeBase(ui_s=1 / 32e9, samples_per_ui=32)
>>> mmf = MultimodeFiber("mmf", tb, 50.0, multimode_fiber("made_for_1060nm"), attenuation_db_per_km=1.0, wavelength_nm=1060.0)
>>> round(float(20 * np.log10(abs(mmf.intensity_response(16e9)))), 2)
-0.24
>>> om4 = MultimodeFiber("mmf", tb, 50.0, multimode_fiber("om4"), wavelength_nm=1060.0)
>>> round(float(20 * np.log10(abs(om4.intensity_response(16e9)))), 2)
-4.37
