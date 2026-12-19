PIN photodiode, equivalent circuit
==================================

:Key: ``photodiode.pin_equivalent_circuit``
:Family: Photodiode
:Status: built: a class or function of the package implements it, and its equations are checked against it and against an independent solve
:Implemented by: :func:`~linkelf.core.signal.optical.photodetector.transit_for_total_bandwidth`

A PIN diode as a current source, its photocurrent R P shaped by the carriers' transit, in parallel with its junction capacitance C_PD and shunt resistance R_sh, with its series resistance R_PD to its terminals. From a data sheet's total bandwidth into its stated load, the transit term follows exactly.

Schematic
---------

.. image:: svg/photodiode.pin_equivalent_circuit.svg
   :alt: PIN photodiode, equivalent circuit, its schematic

Small-signal model
------------------

A current source i_ph H_tr(s) across Y_sh = 1 / R_sh + s C_PD, R_PD in series to the terminals; into a resistive load R_L the share of the photocurrent the load takes is Z_sh / (Z_sh + R_PD + R_L). Noise: the photocurrent's and the dark current's shot noise 2 q I, inside the diode, and R_sh's and R_PD's thermal noise, a current 4 k T Re(1 / Z_out) at the terminals.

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
   * - :math:`BW`
     - ``BW``
     - Hz
     - the whole diode's -3 dB bandwidth into the load it was stated into, RC and transit together
   * - :math:`R_L`
     - ``R_L``
     - ohm
     - the loading: the load the bandwidth was stated into (50 ohm on a data sheet)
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
   * - :math:`C_{PD}`
     - ``C_PD``
     - F
     - the junction's capacitance
   * - :math:`R_{sh}`
     - ``R_sh``
     - ohm
     - the shunt resistance across the junction
   * - :math:`R_{PD}`
     - ``R_PD``
     - ohm
     - the series resistance (contacts, undepleted layers)
   * - :math:`f_t`
     - ``f_t``
     - Hz
     - the transit term's -3 dB frequency, as one pole (not drawn: in H_tr)
   * - :math:`\tau`
     - ``tau``
     - s
     - the carriers' transit time across the intrinsic layer (not drawn: in H_tr)
   * - :math:`\eta`
     - ``eta``
     - 1
     - the quantum efficiency (not drawn)
   * - :math:`\mathcal{R}`
     - ``R_resp``
     - A/W
     - the responsivity (not drawn)
   * - :math:`I_{dark}`
     - ``I_dark``
     - A
     - the dark current (not drawn)

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`|H_{RC}(BW)|`
     - ``g_rc``
     - 1
     - the output circuit's magnitude at the stated bandwidth, 1 at DC
   * - :math:`H_{RC}(s)`
     - ``H_rc``
     - 1
     - the share of the photocurrent the load takes, 1 at DC
   * - :math:`H_{tr}(s)`
     - ``H_tr``
     - 1
     - the transit term as one pole
   * - :math:`H_{tr,u}(s)`
     - ``H_tr_u``
     - 1
     - the transit term for uniform generation and one saturated velocity
   * - :math:`f_{t,\tau}`
     - ``f_t_tau``
     - Hz
     - the pole matched to the uniform form's mean delay tau / 3
   * - :math:`f_{3,u}`
     - ``f3_u``
     - Hz
     - the uniform form's -3 dB frequency
   * - :math:`Z_{out}(s)`
     - ``Z_out``
     - ohm
     - the diode's output impedance at its terminals
   * - :math:`S_{shot}`
     - ``S_shot``
     - A^2/Hz
     - the photocurrent's and the dark current's shot noise
   * - :math:`S_{th}`
     - ``S_th``
     - A^2/Hz
     - R_sh's and R_PD's thermal noise as a current at the terminals

Device figures
--------------

None: the entry's values are its own circuit's.

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`R_L` (``R_L``): the load a bandwidth is stated into: the same diode reads a lower bandwidth into more load, so the transit term is solved for the load the figure was measured with, then used into the TIA's pin

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   |H_{RC}(BW)| = \left|\frac{R_{sh} + R_{PD} + R_L}{R_{sh} + \left(R_{PD} + R_L\right) \left(1 + 2 \pi j BW R_{sh} C_{PD}\right)}\right|

the output circuit's magnitude at the stated bandwidth (``rc_at_bandwidth``).

| Implemented by ``rc_response``.

.. math::

   f_t = \frac{BW}{\sqrt{2 {|H_{RC}(BW)|}^{2} - 1}}

the transit pole that, with the output circuit, puts the whole at -3 dB at BW: \|H_tr(BW)\| = 1 / (sqrt(2) g_rc) (``transit_from_total``).

*The pole form; the uniform form's tau the function solves by bisection, its magnitude monotonic in f tau.*

| Implemented by ``transit_for_total_bandwidth``.

.. math::

   \mathcal{R} = \frac{\eta q \lambda}{h c}

electrons per photon, in A/W (``responsivity``).

| Implemented by ``quantum_responsivity_a_per_w``.

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   H_{RC}(s) = \frac{R_{sh} + R_{PD} + R_L}{R_{sh} + \left(R_{PD} + R_L\right) \left(1 + s R_{sh} C_{PD}\right)}

the share of the photocurrent the load takes, normalized at DC (``rc_share``).

| Implemented by ``rc_response``.

.. math::

   H_{tr}(s) = \frac{1}{1 + \frac{s}{2 \pi f_t}}

the transit term as one pole (``transit_pole``).

| Implemented by ``transit_response``.

.. math::

   H_{tr,u}(s) = \frac{2 \left(s \tau - 1 + e^{-s \tau}\right)}{\left(s \tau\right)^{2}}

uniform generation, both carriers at one velocity: a current falling linearly to 0 over tau (``transit_uniform``).

| Implemented by ``transit_response``.

.. math::

   f_{t,\tau} = \frac{3}{2 \pi \tau}

the pole with the uniform form's mean delay, tau / 3 (``transit_pole_from_time``).

| Implemented by ``transit_response``.

.. math::

   f_{3,u} = \frac{0.553327127275}{\tau}

the uniform form's -3 dB frequency (the number solved once, \|H_tr,u\| = 1 / sqrt(2)) (``uniform_bandwidth``).

| Implemented by ``transit_bandwidth_hz``.

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   Z_{out}(s) = R_{PD} + \frac{1}{\frac{1}{R_{sh}} + s C_{PD}}

what a load or a TIA's pin sees (``output_impedance``).

| Implemented by ``photodiode_output_impedance``.

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   S_{shot} = 2 q \left(\mathcal{R} P_{opt} + I_{dark}\right)

the junction's current's shot noise (``shot_noise``).

*Inside the diode: it passes the transit term and the output circuit as the signal does.*

| Implemented by ``linkelf.core.noise.optical.shot.shot_noise_density_a2_per_hz``.

.. math::

   S_{th} = 4 k_B T \operatorname{Re}\left\{\frac{1}{R_{PD} + \frac{1}{\frac{1}{R_{sh}} + s C_{PD}}}\right\}

R_sh's and R_PD's thermal noise as a current into the terminals' node (Twiss's theorem) (``thermal_noise``).

*Counted at the TIA's pin with the source's temperature (front_end_temperature_k), off by default.*

| Implemented by ``linkelf.core.noise.devices.tia_pin_noise``.

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   2 {|H_{RC}(BW)|}^{2} \leq 1

the output circuit alone is at or below -3 dB at the stated bandwidth: no transit term meets it (``output_circuit_slower_than_the_total``).

| Refused by ``transit_for_total_bandwidth``.

Approximations and conventions
------------------------------

- The transit term as one pole or the uniform form; the photocurrent's spatial profile is not modelled.
- C_PD, R_sh and R_PD constant (bias-independent).
- The uniform form as written loses digits to cancellation where f tau is below about 1e-2 (u - 1 + exp(-u) near u^2 / 2); the function takes a series there.

Sources
-------

- S. Palermo, "Photodetectors", ECEN 689 Optical Interconnects Circuits and Systems, lecture 3, Texas A&M University, slide 11: the equivalent circuit; the transit time and the RC limit (library: ``palermo_l3_689``)
- ECEN 720/721 lecture 3, "Photodetectors", Texas A&M University, the PIN diode's bandwidth and noise (library: ``ecen721_lecture3_ee721_photodetectors``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
