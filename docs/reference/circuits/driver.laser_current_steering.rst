Current-steering laser driver
=============================

:Key: ``driver.laser_current_steering``
:Family: Driver
:Status: built: a class or function of the package implements it, and its equations are checked against it and against an independent solve
:Implemented by: :class:`~linkelf.core.signal.analog.laser_driver_circuit.CurrentSteeringLaserDriver`

A pair steers a tail between the laser and a dummy leg; a second source brings the rest of the laser's bias. With no termination the whole tail modulates the laser and the laser's own resistance sets the speed; a termination buys speed with tail.

**When to choose it.** A swing that does not hang on the laser's resistance, and a laser of a low one; for a slow edge where the resistance is high and no termination helps, a dummy leg's current, and a supply above the laser's highest voltage by its devices' headroom.

Schematic
---------

.. image:: svg/driver.laser_current_steering.svg
   :alt: Current-steering laser driver, its schematic

Small-signal model
------------------

A current source with G across it (the termination, the steered leg over the half of the time it conducts, the bias source) and the devices' drains, then the package's r and L, then the laser: R_d with C_2 across. The steered device is a cascode on the tail, so the tail's noise passes whole and its own does not.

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
   * - :math:`I_m`
     - ``I_m``
     - A
     - the laser's modulation current, peak to peak, settled
   * - :math:`I_b`
     - ``I_b``
     - A
     - its bias, the mean
   * - :math:`V_{lo}`
     - ``V_lo``
     - V
     - the laser's voltage at I_b - I_m / 2, from its own V(I)
   * - :math:`V_{hi}`
     - ``V_hi``
     - V
     - and at I_b + I_m / 2
   * - :math:`R_d`
     - ``R_d``
     - ohm
     - the loading: the laser's dV/dI at its bias
   * - :math:`C_2`
     - ``C_2``
     - F
     - the loading: the laser's capacitance and the package's at its end
   * - :math:`C_p`
     - ``C_p``
     - F
     - the loading: the driver's pad
   * - :math:`r_s`
     - ``r_s``
     - ohm
     - the loading: the package's series resistance
   * - :math:`L_s`
     - ``L_s``
     - H
     - the loading: the package's series inductance

The circuit
~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`I_T`
     - ``I_T``
     - A
     - the tail
   * - :math:`I_B`
     - ``I_B``
     - A
     - the bias source
   * - :math:`R_{bt}`
     - ``R_bt``
     - ohm
     - the back termination, returned to the output's mean level
   * - :math:`V_S`
     - ``V_S``
     - V
     - the laser's supply
   * - :math:`V_D`
     - ``V_D``
     - V
     - the dummy leg's supply

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`D`
     - ``D``
     - V
     - the voltage swing the laser and the package ask at the output
   * - :math:`C_o`
     - ``C_o``
     - F
     - the driver's own capacitance at its output
   * - :math:`C_1`
     - ``C_1``
     - F
     - the capacitance at the driver's end
   * - :math:`\tau_1`
     - ``tau_1``
     - s
     - the first moment of the laser's current after a step of the port's source
   * - :math:`t_e`
     - ``t_e``
     - s
     - its 20 to 80 % edge, by one pole of that time constant
   * - :math:`S_n`
     - ``S_n``
     - A^2/Hz
     - the noise as a current at the output, the light bright
   * - :math:`P_o`
     - ``P_o``
     - W
     - the power from the output stage's supplies, the laser's with it
   * - :math:`G`
     - ``G``
     - S
     - the conductance across the output

Device figures
--------------

What the entry needs from a technology, each named by the library's vocabulary (:doc:`index`), with the conditions to extract it at for this topology.

.. list-table::
   :header-rows: 1
   :widths: 8 10 7 30 10 35

   * - Symbol
     - Name
     - Unit
     - Meaning
     - Device
     - Extracted at
   * - :math:`\omega_T`
     - ``omega_T``
     - rad/s
     - the transit frequency g_m / C_gg (f_T = omega_T / 2 pi)
     - the pair and the bias source
     - small-signal, at the pair's V\* and channel length
   * - :math:`\rho_{dd}`
     - ``rho_dd``
     - 1
     - C_dd / C_gg, the drain's own capacitance (its junction and C_gd, gate and source at AC ground) over the gate's: the drain-to-gate capacitance ratio
     - the pair and the bias source
     - at V\*, the drain at the output's mid level
   * - :math:`\gamma_n`
     - ``gamma_n``
     - 1
     - the channel noise coefficient: the drain current noise 4 k T gamma_n g_m
     - the tail and the bias source
     - white drain-current noise in saturation
   * - :math:`A_{v0}`
     - ``a_v0``
     - V/V
     - the intrinsic gain g_m r_o = g_m / g_ds
     - every device
     - g_m r_o at V\*, the drain at the output's mid level
   * - :math:`V^{*}`
     - ``v_star``
     - V
     - 2 I_D / g_m, the inverse of the current efficiency (the overdrive of a square-law device)
     - every device
     - the bias of the sources, and the pair's at balance
   * - :math:`V_{max}`
     - ``v_max``
     - V
     - the most voltage a device's terminals may hold for its rated lifetime
     - the pair, or its cascode
     - the rating of the device whose drain is the output

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`R_{bt}` (``R_bt``): a smaller one discharges the node faster and takes more of the tail, whose drains then load the node more

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   I_T = I_m + D G

the laser's share and what the conductance takes as the output swings by D (``tail``).

*G holds the devices' own share, which follows the tail: the class solves the two together.*

| Implemented by ``CurrentSteeringLaserDriver.from_response``.

.. math::

   I_B = I_b - \frac{I_T}{2}

the tail brings half of itself on average; past I_T = 2 I_b the class lets the termination feed the rest (``bias_source``).

| Implemented by ``CurrentSteeringLaserDriver.bias_source_a``.

.. math::

   V_S = V_{hi} + r_s \left(I_b + \frac{I_m}{2}\right) + \left(1 + \sqrt{2}\right) V^{*}

in the bright level the laser drops the most; the tail's V\* and the steered device's sqrt(2) V\* stand under it, and a cascode's V\* in the class (``supply``).

| Implemented by ``CurrentSteeringLaserDriver.supply_v``.

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   I_m = I_T - D G

the tail less what the conductance takes (``modulation``).

| Implemented by ``CurrentSteeringLaserDriver.response_given``.

.. math::

   \tau_1 = \frac{C_1 \left(r_s + R_d\right) + C_2 R_d \left(1 + G r_s\right) + G L_s}{1 + G \left(r_s + R_d\right)}

each capacitance through the resistance it sees and the inductance over the loop's: with G = 0 the laser's own R_d discharges them all (``first_moment``).

| Implemented by ``CurrentSteeringLaserDriver.tau_s``.

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   D = V_{hi} - V_{lo} + r_s I_m

the laser's own V(I) at its two levels, and the package's drop (``voltage_swing``).

.. math::

   G = \frac{1}{R_{bt}} + \frac{2}{A_{v0} V^{*}} \left(\frac{I_T}{2 \left(1 + A_{v0} + \sqrt{2}\right)} + I_B\right)

a source's r_o is a_v0 V\* / (2 I); the steered device stacks on the tail's (``conductance``).

| Implemented by ``CurrentSteeringLaserDriver.conductance_s``.

.. math::

   C_o = \frac{\frac{\rho_{dd}}{\omega_T} \left(I_T + 2 I_B\right)}{V^{*}}

the pair's device, sized for the tail at balance, and the bias source's (``drains``).

| Implemented by ``CurrentSteeringLaserDriver.c_port_f``.

.. math::

   C_1 = C_o + C_p

the devices and the pad (``driver_node``).

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   S_n = 4 k_B T \left(\frac{\gamma_n \cdot 2 \left(I_T + I_B\right)}{V^{*}} + \frac{1}{R_{bt}}\right)

the tail's and the bias source's channels and the termination, with the tail through the laser (``noise``).

| Implemented by ``CurrentSteeringLaserDriver.noise_a2_per_hz``.

Power and bias
~~~~~~~~~~~~~~

.. math::

   P_o = V_S I_b + \frac{V_D I_T}{2}

the laser's mean current from its supply, half the tail from the dummy's (``power``).

| Implemented by ``CurrentSteeringLaserDriver.power_w``.

Timing
~~~~~~

.. math::

   t_e = \ln\left(4\right) \tau_1

a single pole's edge; the pre-driver's time constant adds to tau_1 in the class (``edge``).

| Implemented by ``LaserDriverCircuit.edge_s``.

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   I_m + D G > 2 I_b

the tail brings more than the laser's bias on average, and with no termination nothing takes the rest (``tail_past_the_bias``).

.. math::

   V_{hi} - V_{lo} + r_s I_m + \left(1 + \sqrt{2}\right) V^{*} > V_{max}

in the dim level the off device holds the floor and the whole swing (``past_rated_voltage``).

Approximations and conventions
------------------------------

- No cascode: the class adds one, or two that share the swing, whichever takes the least power, with their drains, headroom, inner node and share of the output resistance.
- The termination's direct current is 0: it returns to the output's mean level.
- Settled levels are exact from V(I); the speed is that of the laser's slope at its bias.

Findings
--------

Where the implementing code and this entry's derivation part, or what it leaves to a later step.

- The bias source was first given what the laser's curved V(I) adds at the port about its bias; its current is nominal at the output's mean level, and Kirchhoff's law at the output showed it counted twice.

Sources
-------

- J. Proesel, C. Schow, A. Rylyakov, "25Gb/s 3.6pJ/b and 15Gb/s 1.37pJ/b VCSEL-Based Optical Links in 90nm CMOS", ISSCC, 2012, figure 24.5.1: a pair steering 8 mA between the laser and a dummy, a 55 ohm termination with a coil (library: ``ecen721_2012_25gbps_vcsel_link_proesel_isscc``)
- S. Palermo, "VCSEL TX", ECEN 721 Optical Interconnects Circuits and Systems, lecture 8, Texas A&M University, current-mode and voltage-mode VCSEL drivers (library: ``ecen721_lecture8_ee721_vcsel_tx``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
