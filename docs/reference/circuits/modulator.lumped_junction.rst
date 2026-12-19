Lumped modulator junction, terminated
=====================================

:Key: ``modulator.lumped_junction``
:Family: Modulator port
:Status: built: a class or function of the package implements it, and its equations are checked against it and against an independent solve
:Implemented by: :func:`~linkelf.core.signal.optical.electrodes.junction_impedance`

A lumped depletion junction, C_j behind its series resistance R_s, at a port with a termination R_T across it, driven by a source of resistance R_drv. The junction's voltage follows the drive with one pole at 1 / (2 pi C_j (R_s + R_drv \|\| R_T)): the termination speeds it and costs swing.

Schematic
---------

.. image:: svg/modulator.lumped_junction.svg
   :alt: Lumped modulator junction, terminated, its schematic

Small-signal model
------------------

Linear: the junction's capacitance at its bias, R_s in series, R_T across the port, the driver a voltage behind R_drv. The junction's voltage v_j is the voltage across C_j.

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
   * - :math:`f_{3dB}`
     - ``f_3dB``
     - Hz
     - the junction voltage's -3 dB bandwidth from the driver
   * - :math:`R_{drv}`
     - ``R_drv``
     - ohm
     - the loading: the driver's source resistance
   * - :math:`V_{pp}`
     - ``V_pp``
     - V
     - the port's peak-to-peak swing

The circuit
~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`R_s`
     - ``R_s``
     - ohm
     - the junction's series resistance
   * - :math:`C_j`
     - ``C_j``
     - F
     - the junction's capacitance at its bias
   * - :math:`R_T`
     - ``R_T``
     - ohm
     - the termination across the port; infinite for none

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`R_{\parallel}`
     - ``R_par``
     - ohm
     - R_drv parallel R_T, what the junction sees beside R_s
   * - :math:`Z_{port}(s)`
     - ``Z_port``
     - ohm
     - the port's impedance
   * - :math:`H_j(s)`
     - ``H_j``
     - V/V
     - the junction's voltage per port voltage
   * - :math:`H_{drv}(s)`
     - ``H_drive``
     - V/V
     - the junction's voltage per source voltage
   * - :math:`k_{DC}`
     - ``k_dc``
     - V/V
     - the drive's DC gain, R_T / (R_T + R_drv)
   * - :math:`f_j`
     - ``f_j``
     - Hz
     - the junction's own corner, 1 / (2 pi R_s C_j)
   * - :math:`S_{v_j}`
     - ``S_vj``
     - V^2/Hz
     - the resistors' thermal noise across the junction
   * - :math:`P_T`
     - ``P_T``
     - W
     - the termination's power for a DC-free two-level drive

Device figures
--------------

None: the entry's values are its own circuit's.

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`R_T` (``R_T``): the bandwidth against the swing: a smaller termination speeds the junction and takes the drive's DC gain to R_T / (R_T + R_drv)

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   R_{\parallel} = \frac{1}{2 \pi f_{3dB} C_j} - R_s

the resistance the junction must see beside R_s for the bandwidth (``parallel_from_bandwidth``).

.. math::

   R_T = \frac{R_{\parallel} R_{drv}}{R_{drv} - R_{\parallel}}

the termination that makes R_drv \|\| R_T that resistance (``termination_from_bandwidth``).

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   H_j(s) = \frac{1}{1 + s R_s C_j}

the junction's voltage per port voltage (``junction_response``).

| Implemented by ``junction_response``.

.. math::

   f_j = \frac{1}{2 \pi R_s C_j}

its corner (``junction_corner``).

| Implemented by ``junction_response``.

.. math::

   H_{drv}(s) = \frac{1}{\left(1 + \frac{R_{drv}}{R_T}\right) \left(1 + s C_j \left(R_s + R_T \parallel R_{drv}\right)\right)}

the junction's voltage per source voltage: one pole (``drive_response``).

.. math::

   k_{DC} = \frac{1}{1 + \frac{R_{drv}}{R_T}}

its DC gain, R_T / (R_T + R_drv) (``drive_gain``).

.. math::

   f_{3dB} = \frac{1}{2 \pi C_j \left(R_s + R_T \parallel R_{drv}\right)}

its bandwidth (``drive_bandwidth``).

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   Z_{port}(s) = R_T \parallel \left(R_s + \frac{1}{s C_j}\right)

what the driver sees (``port_impedance``).

| Implemented by ``junction_impedance``.

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   S_{v_j} = 4 k_B T \operatorname{Re}\left\{\frac{1}{s C_j} \parallel \left(R_s + R_T \parallel R_{drv}\right)\right\}

R_s's, R_T's and R_drv's thermal noise across the junction (Nyquist's theorem at one temperature) (``junction_noise``).

Power and bias
~~~~~~~~~~~~~~

.. math::

   P_T = \frac{{V_{pp}}^{2}}{4 R_T}

the termination's mean power for a port voltage of +-V_pp / 2, equally likely (the bias's own left out) (``termination_power``).

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   R_{\parallel} \leq 0

the junction's own R_s C_j is slower than the response: no termination speeds it past 1 / (2 pi R_s C_j) (``junction_slower_than_the_response``).

.. math::

   R_{\parallel} \geq R_{drv}

the response is slower than the unterminated junction's: a termination only speeds it (slow it with a series resistance instead) (``slower_than_unterminated``).

Approximations and conventions
------------------------------

- Lumped: the electrode much shorter than a wavelength at the bandwidth (a travelling-wave electrode is a line).
- C_j at its bias, constant over the swing (its voltage dependence is the modulator's large-signal law).
- The driver a voltage behind a resistance; its own output capacitance left out.

Findings
--------

Where the implementing code and this entry's derivation part, or what it leaves to a later step.

- No function of the package designs the termination: junction_impedance takes R_T as given. This entry's system-to-circuit relations (R_T from the bandwidth, the junction and the driver's resistance) are what a from-response form would hold, checked here by a round trip and the two refusals.

Sources
-------

- ECEN 720/721 lecture 11, "Ring Resonator Modulator TX", Texas A&M University, the ring's junction as a lumped R C load on its driver (library: ``ecen721_lecture11_ee721_rrm_tx``)
- C. Li et al., ring resonator modulator transceiver circuits, IEEE JSSC 2014, the lumped ring modulator's drive (library: ``ecen721_2014_ring_resonator_xcvr_circuits_li_jssc``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
