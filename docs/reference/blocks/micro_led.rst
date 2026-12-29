MicroLed
========

:class:`~linkelf.blocks.optical.MicroLed` is in ``linkelf.blocks.optical``.

What it models
--------------

A micro light-emitting diode modulated directly, as links of hundreds of slow channels side by side use: a drive current, or the voltage of a driver with its own impedance, in; light out, a power with no phase. The diode is a device model: its
carriers, its junction and its series resistance are solved together in time with what drives them, so its speed, its uneven edges, its voltage and its light follow from its size, its layers and its current. No bandwidth is typed in.

Model and equations
-------------------

The physics is :class:`~linkelf.core.signal.optical.micro_led.MicroLedLaw`'s. A drive puts carriers of density :math:`n` into the wells, a volume :math:`V_w`. They give light in proportion to :math:`n^2` and, through :math:`N_0`, to :math:`n`:

.. math::

   I = \frac{V - V_j(n)}{R_s} = C_{dep} \frac{dV_j}{dt} + q V_w \Big( \frac{dn}{dt} + A n + B n (n + N_0) + C n^3 \Big), \qquad P = \eta\, h\nu\, V_w B n (n + N_0) .

:math:`A n` is what is lost without light in proportion to the carriers and :math:`C n^3` Auger's process with whatever grows as fast. :math:`V_j(n)` is the filling of one two-dimensional band for the electrons and one for the holes above the photon's energy. There is no threshold and no resonance, and the light falls behind
the current where :math:`C n^3` takes over (the droop). **The dynamics see only the sum** :math:`A + B N_0`; the light curve tells the two apart. With :math:`N_0 = 0` such a diode would give light as the current squared, and with a large one it gives light as the current. :math:`N_0` **is a fitted term, not a measured density**: it is written as holes that are in the wells before the drive, the simplest law with a linear light, and nothing published says what it is. If it were such holes,
:math:`C n^3` could not be Auger's process alone, which would act on them too: the fitted :math:`C N_0^2` is four times the whole linear rate.

**What sets the speed.** About a bias the junction is one pole. At a high current density it is the carriers' lifetime, :math:`1/\tau = A + B N_0 + 2 B n + 3 C n^2`, shorter the denser they are. At a low one the junction's own resistance is large, the driver holds the voltage, and the
pole is that of the resistances on the depletion layer. Between the two the bandwidth has a **least** value: a diode driven from 50 ohm speeds up again as its current falls. So the driver's impedance is part of the diode, as it is of a :doc:`Vcsel <vcsel>`, and goes into its equations:
``drive_port``, ``package`` and ``peaking_h`` are that block's. A :doc:`LaserDriver <laser_driver>`, in voltage mode or steering a current, takes the diode as its load.

**From a response.** :meth:`~linkelf.core.signal.optical.micro_led.MicroLedLaw.with_bandwidth` gives the largest diode of a wafer that has a bandwidth at a current, or refuses with the most any size gives.

**A slow roll-off.** A diode of 2025 rolls off more slowly than one pole. ``prompt_share`` is the share of the light that follows the current at once, which puts a zero at :math:`1/(2\pi s \tau)` into the response and leaves the steady light alone. It describes such a response and does not explain it.

**Published devices.** :mod:`linkelf.profiles.micro_led` holds five entries, every value marked given, read, derived, fitted or assumed:

.. list-table::
   :header-rows: 1
   :widths: 26 36 38

   * - Name
     - Device
     - What rests on a fit or an assumption
   * - ``blue_420nm_10um``
     - 420 nm, 10 um, a wafer made for speed (B. Pezeshki et al., 2021)
     - A, B, :math:`N_0`, C, the series resistance and the capacitance: six values fitted to the bandwidths of its 4 and 8 um neighbours, 5.0 and 4.7 % rms, and to its light curve, 2 %, with the analyzer's 50 ohm in the measurement
   * - ``blue_420nm_10um_source_out``
     - the same diode
     - the same with the 50 ohm read as already taken out, B held at the first's, as nothing here holds it
   * - ``blue_430nm_15um``
     - 430 nm, 15 um, on a silicon driver (B. Pezeshki, 2022)
     - its layers, taken as the first's
   * - ``blue_2025_slides``
     - a 2025-class diode, from one slide's picture of its response. The slide: 3 dB down at about 2.9, 2.6, 2.9 and 4.9 GHz at 1, 5, 7 and 10 kA/cm\ :sup:`2` as read, "about 5 GHz" in its words
     - everything: this entry gives 2.4, 2.9, 3.3 and 3.9 GHz there, 0.3 dB rms over the picture's curves, from three fitted values (the linear rate, C, the prompt share). It is fitted at 1, 5, 7 and 10 kA/cm\ :sup:`2`, not at the picture's 300 A/cm\ :sup:`2`. Its resistance, capacitance and share of light are the 2021 wafer's; its size, light and temperature are not on the slide
   * - ``blue_standard_32um``
     - 32 um, a standard display wafer, the slow comparison of the first measurement
     - its A, B and C, fitted to its own curve; its light curve is not published and it is given no :math:`N_0`

**The two readings.** The source does not say whether the 50 ohm its bandwidths were measured from is in them, and the question stays open. On the 4 and 8 um sizes the two fit alike. Over all four sizes the first misses by 35 % rms and the second by 15, but fitted to all four both come to 15.

**How well the values are known.** With the misfit within a tenth of its least and the rest fitted again:

.. list-table::
   :header-rows: 1
   :widths: 34 33 33

   * - Value
     - 50 ohm in
     - 50 ohm out
   * - :math:`N_0`, 1e19 per cm\ :sup:`3`
     - 4.2; 1.9 to 11
     - 2.6; 1.5 to 6.7
   * - B, 1e-11 cm\ :sup:`3`/s
     - 5.1; 0.55 to 9.0
     - 5.1, held; 0.55 to 9.0
   * - A, 1e9 per second
     - 1.2; 0 to 3.4
     - 0.9; 0 to 1.7
   * - extraction
     - 0.08; 0.05 to 0.86
     - 0.09; 0.05 to 0.93

What the fits do agree on is what a link sees: the bandwidth and the light against the current, with the printed 5 % for its size. The linear rate :math:`A + B N_0` is 3.3e9 per second in the first reading, where a commercial blue diode's whole linear rate is fitted as about 1e6 (L. Wang et al., arXiv:1611.07972). What takes the part that gives no light is not known.

*Reference:* The 2021 diodes: B. Pezeshki et al., paper F3A.1, OFC 2021, and B. Pezeshki, CS MANTECH 2022. ``blue_2025_slides``: fitted to one published slide, of a workshop at Hot Interconnects, August 2025; what the slide does not give is the 2021 wafer's or assumed. The carriers' law with its three rates is the textbook one; the linear light :math:`N_0` and the prompt share are LinkElf's additions, fitted.

Knobs
-----

.. block-knobs: MicroLed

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
   * - ``law``
     - —
     - ``None``
     - a :class:`~linkelf.core.signal.optical.micro_led.MicroLedLaw`; required
     - The diode's physics; a published device's from :func:`~linkelf.profiles.micro_led.micro_led_law`.
   * - ``bias_a``
     - A
     - ``0.0``
     - above 0; required
     - The bias current. A knob.
   * - ``ambient_c``
     - C
     - ``None``
     - where the law has a table of it
     - Ambient temperature, on which the light alone follows; ``None``: the law's. A knob.
   * - ``polarizations``
     - —
     - ``None``
     - 1, 2 or ``None``
     - Components it gives, half the power in each of two; ``None``: as :func:`~linkelf.system.config.configure` chooses.
   * - ``drive_port``
     - —
     - ``None``
     - a :class:`~linkelf.blocks.network.TxPort` with ``r_ohm`` above 0 and ``c_f``; keyword only
     - The driver's output. A Thevenin port takes V, half its open-circuit voltage; a Norton port its source current in A. ``None``: an ideal current source, in A.
   * - ``package``
     - —
     - ``None``
     - a :class:`~linkelf.core.signal.analog.laser_driver_contract.LaserPackage`; keyword only
     - What joins the driver to the diode; ``None``: nothing.
   * - ``peaking_h``
     - H
     - ``0.0``
     - 0 or more; keyword only
     - A shunt-peaking coil in series with ``drive_port``'s resistance.
   * - ``substeps``
     - —
     - ``None``
     - even, 2 or more; keyword only
     - Substeps per sample; ``None``: from the fastest rate up to four times the bias.

Noise
-----

None is drawn. The light is thermal light of very many modes, its own noise far below the photodiode's shot noise: 20 nm of light in one mode has -134 dB/Hz, and all that a 10 um diode gives has -168 (:meth:`~linkelf.core.signal.optical.micro_led.MicroLedLaw.excess_rin`), where the
shot noise of 1 uA is -125. Were all the light one 4 um core's it would be -152, still under a hundredth of the shot noise. The drive's noise is the driver's, and the shot noise of detection the :doc:`Photodetector <photodetector>`'s.

Engine views
------------

**Time-domain engine (process view).** A ``"waveform"`` chunk of the drive in, a ``"field"`` chunk out whose square is the power and whose phase says nothing. The drive is held over each sample and the light read at its middle; the port, its package and the pad are stepped
exactly, the junction's charge by the trapezoidal rule, solved to rounding. The result does not depend on the chunks, to the last bit. 100,000 symbols at 32 samples take about 10 s.

What follows may use the power alone: an :doc:`ImagingFiber <imaging_fiber>`, an attenuator, a coupler's plain loss, a photodetector. A link with a block after it that acts on the field, a :doc:`SingleModeFiber <single_mode_fiber>`, a ring or a reflection, is refused.

**Statistical engine.** The diode is not linear, so the statistical engine refuses a link with it and names it (:doc:`/guide/time_domain`).

**Linear view.** None; :meth:`~linkelf.blocks.optical.MicroLed.small_signal_response` and :meth:`~linkelf.blocks.optical.MicroLed.bandwidth_hz` give the response about the bias.

Loop and modes
--------------

No loop drives it. It cannot be bypassed: it turns a drive into light.

Relation to the standard
------------------------

None: no 802.3 PMD uses such a source.

Validation
----------

- Tests: the steady state and each process's lifetime against closed forms, the junction's voltage against the bands' occupation integrated, the response against the ladder's impedances, the stream against a stiff solver of the same circuit behind six ports, a hard
  turn-on from dark, a record cut anywhere the same to the bit, the light's noise against its spectrum and against drawn fields.
- Tests: the block alone, its settings and refusals, a minimal link in both engines, a voltage-mode driver on it, and the published devices' marks.
- Tests: against the published devices, by criteria written first.

What agrees:

- the 4 and 8 um diodes' bandwidth from 10 A/cm\ :sup:`2` to 9 kA/cm\ :sup:`2`, and the light from 2.5 to 20 mA, 44 to 177 uW where 43 to 173 were read (both fitted, together);
- the 16 um diode's bandwidth above 1 kA/cm\ :sup:`2`, 10 or 6 % by the reading (not fitted);
- the 10 um diode's voltage, 3.07 or 3.01 V at 1 kA/cm\ :sup:`2` where 3 V is published: the photon's energy, the bands' filling and the series resistance;
- how a published 4 Gb/s link's Q goes with its diode's current, to the power 0.66: this light goes to the power 0.87 or 0.82 in a 4 um diode, where a light of :math:`B n^2` alone would go to 1.4 or more.

What does not:

- the 16 and 32 um diodes below 1 kA/cm\ :sup:`2`: 44 and 54 % rms over the whole range in the first reading, 21 and 21 in the second;
- the 2025 slides' voltage: their transmitter's energy over its current is 3.3 V at 0.7 mA and 3.6 at 1 mA, where a 10 um diode here has 3.0 V at 1 mA; and its rise from 0.7 to 3 mA, 0.81 V where the 10 um diode gives 0.36. The slides' size is not said;
- the same slides' response at 300 A/cm\ :sup:`2`, a curve the fit leaves out: 0.5 dB rms off up to 4 GHz, a little slow to 2 GHz and fast beyond. A lane's dark level lies there;
- a published 10 Gb/s eye, 70 % open after 6 dB of equalization, at a bias given as 3 V. At 3 V the model's diode takes 0.4 mA and its eye is 29 % open; at 4.0 mA it is 70 %.

The first record, stands as it was written: its light went as :math:`B n^2` alone and missed the published light curve by a fifth.

Not modelled
------------

Heat and what it does to the light and the speed, carriers that take time to reach the wells, fill several unevenly or leave them again over the barriers, the wells' own field and its screening, current crowding, sidewall recombination, aging, the crosstalk of an
array's diodes, and lenses.

Example
-------

>>> import numpy as np
>>> from linkelf.blocks import MicroLed, TxPort
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.profiles.micro_led import micro_led_law
>>> tb = TimeBase(ui_s=1 / 4e9, samples_per_ui=32)
>>> led = MicroLed("led", tb, micro_led_law(diameter_m=4e-6), bias_a=5e-4, drive_port=TxPort("drv", r_ohm=50.0))
>>> round(led.bias_point().voltage_v, 2), round(led.bias_point().power_w * 1e6), round(led.bandwidth_hz() / 1e9, 2)            # V, uW, GHz
(3.43, 59, 1.53)
