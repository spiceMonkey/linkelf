Surface-illuminated PIN photodiode, from its layers
===================================================

:Key: ``photodiode.surface_pin``
:Family: Photodiode
:Status: built: a class or function of the package implements it, and its equations are checked against it and against an independent solve
:Implemented by: :class:`~linkelf.core.signal.optical.pin_photodiode.SurfacePin`

A PIN diode lit through its face: its absorber's thickness and its diameter give the photocurrent's source, its transit response and its capacitance. A thicker absorber takes more light and adds less capacitance, and its carriers take longer.

Schematic
---------

.. image:: svg/photodiode.surface_pin.svg
   :alt: Surface-illuminated PIN photodiode, from its layers, its schematic

Small-signal model
------------------

A current source R P H_tr(s) across C_j, R_s in series to the terminals; H_tr the current two drifting carriers induce, each photon's electron and hole born where the light is absorbed. Noise: the photocurrent's and the dark current's shot noise 2 q I, inside the diode.

Parameters
----------

The system level
~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`\mathcal{R}`
     - ``R_resp``
     - A/W
     - the responsivity asked for
   * - :math:`D_s`
     - ``D_s``
     - m
     - the spot's 1/e^2 diameter on the diode
   * - :math:`\kappa`
     - ``kappa``
     - 1
     - the share of a Gaussian spot the disc catches
   * - :math:`P_{opt}`
     - ``P_opt``
     - W
     - the mean optical power received
   * - :math:`\lambda`
     - ``wavelength``
     - m
     - the light's wavelength

The circuit
~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`d`
     - ``d_abs``
     - m
     - the absorber's thickness, the depleted layer's (no spacers here; the class takes them; not drawn)
   * - :math:`D`
     - ``D_j``
     - m
     - the junction's diameter (not drawn)
   * - :math:`\alpha`
     - ``alpha``
     - 1/m
     - the absorber's absorption (not drawn)
   * - :math:`\varepsilon`
     - ``eps_i``
     - F/m
     - the absorber's permittivity (not drawn)
   * - :math:`v_e`
     - ``v_e``
     - m/s
     - the electrons' saturated velocity (not drawn)
   * - :math:`v_h`
     - ``v_h``
     - m/s
     - the holes' saturated velocity (not drawn)
   * - :math:`R_{surf}`
     - ``R_surf``
     - 1
     - the lit surface's reflectance (not drawn)
   * - :math:`\eta`
     - ``eta``
     - 1
     - the carriers collected per photon absorbed (not drawn)
   * - :math:`R_s`
     - ``R_ser``
     - ohm
     - the series resistance
   * - :math:`J_{dark}`
     - ``J_dark``
     - A/m^2
     - the dark current per area (not drawn)
   * - :math:`N`
     - ``N_i``
     - 1/m^3
     - the undoped layer's residual doping (not drawn)
   * - :math:`V_R`
     - ``V_r``
     - V
     - the reverse bias and the junction's own voltage (not drawn)

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`\mathcal{R}(d)`
     - ``R_of_d``
     - A/W
     - the responsivity a thickness gives
   * - :math:`C_j`
     - ``C_j``
     - F
     - the junction's capacitance, its edge left out
   * - :math:`H_{tr}(s)`
     - ``H_tr``
     - 1
     - the transit response, the light entering from the n side, one pass
   * - :math:`Z_{out}(s)`
     - ``Z_out``
     - ohm
     - the diode's output impedance at its terminals
   * - :math:`S_{shot}`
     - ``S_shot``
     - A^2/Hz
     - the photocurrent's and the dark current's shot noise

Device figures
--------------

None: the entry's values are its own circuit's.

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`d` (``d_abs``): more light and less capacitance against a longer transit
- :math:`D` (``D_j``): a larger spot and looser alignment against more capacitance and dark current

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   d = \frac{-\ln\left(1 - \frac{\mathcal{R}}{\frac{\eta \left(1 - R_{surf}\right) q \lambda}{h c}}\right)}{\alpha}

the absorber one pass of the light needs (``thickness_from_responsivity``).

| Implemented by ``SurfacePin.responsivity_a_per_w``.

.. math::

   D = D_s \sqrt{\frac{-\ln\left(1 - \kappa\right)}{2}}

the disc that catches the spot (``diameter_from_spot``).

| Implemented by ``SurfacePin.from_response``.

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   \mathcal{R}(d) = \frac{\eta \left(1 - R_{surf}\right) q \lambda}{h c} \left(1 - e^{-\alpha d}\right)

one pass through the absorber (``responsivity``).

| Implemented by ``SurfacePin.responsivity_a_per_w``.

.. math::

   H_{tr}(s) = \frac{1 - \frac{\frac{\alpha d}{1 - e^{-\alpha d}} \left(1 - e^{-\alpha d - \frac{s d}{v_e}}\right)}{\alpha d + \frac{s d}{v_e}}}{\frac{s d}{v_e}} + \frac{1 - \frac{\frac{e^{-\frac{s d}{v_h}} \alpha d}{1 - e^{-\alpha d}} \left(1 - e^{\frac{s d}{v_h} - \alpha d}\right)}{\alpha d - \frac{s d}{v_h}}}{\frac{s d}{v_h}}

electrons cross the depth they were born at, holes the rest (``transit``).

*Each term is (v / (s d)) times 1 less the transform of its carriers' arrival times; it loses digits to cancellation at low frequency, where the class takes a series.*

| Implemented by ``SurfacePin.transit``.

.. math::

   C_j = \frac{\varepsilon \pi D^{2}}{4 d}

the plate over the depleted layer (``junction_capacitance``).

*The class adds the disc's edge, a few per cent to a third.*

| Implemented by ``SurfacePin.junction_capacitance_f``.

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   Z_{out}(s) = R_s + \frac{1}{s C_j}

what a load or a TIA's pin sees (``output_impedance``).

| Implemented by ``linkelf.core.signal.optical.photodetector.photodiode_output_impedance``.

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   S_{shot} = 2 q \left(\mathcal{R} P_{opt} + \frac{J_{dark} \pi D^{2}}{4}\right)

the junction's current's shot noise (``shot_noise``).

| Implemented by ``linkelf.core.noise.optical.shot.shot_noise_density_a2_per_hz``.

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   \mathcal{R} \geq \frac{\eta \left(1 - R_{surf}\right) q \lambda}{h c}

no thickness gives more than one carrier per photon that enters (``responsivity_above_every_photon``).

| Refused by ``SurfacePin.responsivity_a_per_w``.

.. math::

   V_R < \frac{q N d^{2}}{2 \varepsilon}

the bias does not deplete the absorber: light absorbed outside the field arrives by diffusion, which has no such response (``not_depleted``).

| Refused by ``SurfacePin.transit``.

Approximations and conventions
------------------------------

- Saturated velocities across the whole layer: a mean field above the one they are quoted from, 54 kV/cm for holes in InGaAs and 100 for GaAs.
- One pass of the light and no spacer in the equations here; the class takes a reflecting far contact and depleted spacers.
- No screening of the field by the photocurrent, no carriers trapped at the layers' interfaces, no resonance.

Sources
-------

- J. E. Bowers, C. A. Burrus, "Ultrawide-band long-wavelength p-i-n photodetectors", J. Lightwave Technol. 5(10), 1339 (1987), the bandwidth and efficiency of a surface-illuminated diode; the abstract alone was read, the equations are derived here
- M. Gokkavas et al., IEEE Photon. Technol. Lett. 13(12), 1349 (2001), a device with its layers printed, against its diameter

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
