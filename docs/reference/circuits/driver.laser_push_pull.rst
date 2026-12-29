Push-pull laser driver
======================

:Key: ``driver.laser_push_pull``
:Family: Driver
:Status: built: a class or function of the package implements it, and its equations are checked against it and against an independent solve
:Implemented by: :class:`~linkelf.core.signal.analog.laser_driver_circuit.PushPullLaserDriver`

A CMOS stage drives the laser's cathode between ground and its own rail; a slow loop holds the laser's far supply where the mean current is its bias. The laser's whole current goes through the stage in both levels, so the devices are sized by what they carry at the voltage they are left, not by a resistance.

**When to choose it.** The least power, near half of a terminated steering stage's, for an eye close to its, where the laser's voltage swing fits within what the devices hold; for a rail that must sink current and an output that is a resistance only near its levels.

Schematic
---------

.. image:: svg/driver.laser_push_pull.svg
   :alt: Push-pull laser driver, its schematic

Small-signal model
------------------

A voltage source behind one resistance, the mean of what each half shows at its own level, with the output devices' drains, then the package's r and L, then the laser: R_d with C_2 across. It holds within a few percent of the swing where the pull-down could give twice the bright current as an edge starts.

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
   * - :math:`V_x`
     - ``V_x``
     - V
     - the output in the bright level, over ground (not drawn)
   * - :math:`V_y`
     - ``V_y``
     - V
     - the output in the dim level, over the rail (not drawn)
   * - :math:`V_{sw}`
     - ``V_sw``
     - V
     - the stage's rail
   * - :math:`W_n`
     - ``W_n``
     - m
     - the pull-down's width
   * - :math:`W_p`
     - ``W_p``
     - m
     - the pull-up's width
   * - :math:`V_S`
     - ``V_S``
     - V
     - the laser's lifted supply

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
   * - :math:`E_v`
     - ``E_v``
     - V
     - the overdrive at which velocity saturation halves the mobility, solved from r_sw_w's saturated current
   * - :math:`I_x`
     - ``I_x``
     - A
     - what the pull-down sinks at V_x
   * - :math:`R_x`
     - ``R_x``
     - ohm
     - the pull-down's dV/dI at the bright level
   * - :math:`R_y`
     - ``R_y``
     - ohm
     - the pull-up's dV/dI at the dim level
   * - :math:`R_{out}`
     - ``R_out``
     - ohm
     - the port's resistance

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
   * - :math:`R_{on} W`
     - ``r_on_w``
     - ohm m
     - a switch's on-resistance times its width
     - both devices
     - in triode near V_DS = 0, the gate at v_dd, n and p averaged
   * - :math:`A_{v0}`
     - ``a_v0``
     - V/V
     - the intrinsic gain g_m r_o = g_m / g_ds
     - both devices
     - g_m r_o at V\*
   * - :math:`V^{*}`
     - ``v_star``
     - V
     - 2 I_D / g_m, the inverse of the current efficiency (the overdrive of a square-law device)
     - both devices
     - the bias a_v0 is read at
   * - :math:`C_d/W`
     - ``c_d_per_w``
     - F/m
     - a switch's drain capacitance per width (its junction and overlap)
     - both devices
     - the drain's junction and overlap at mid-swing
   * - :math:`V_{DD}`
     - ``v_dd``
     - V
     - the supply the topology runs from
     - both devices
     - the supply r_on_w is quoted at, and the gate drive
   * - :math:`V_{TH}`
     - ``v_th``
     - V
     - the threshold voltage
     - both devices
     - the threshold magnitude
   * - :math:`V_{max}`
     - ``v_max``
     - V
     - the most voltage a device's terminals may hold for its rated lifetime
     - both devices
     - the rating of the devices

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`V_x` (``V_x``): a lower one saves the laser's supply and asks for a wider pull-down, whose gate then costs more energy than the supply saves
- :math:`V_y` (``V_y``): a higher one means a narrower pull-up and a lower rail; past a diode's drop its body conducts

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   V_S = V_{hi} + r_s \left(I_b + \frac{I_m}{2}\right) + V_x

where the loop settles: the bright level's current through all of it to ground (``supply``).

| Implemented by ``PushPullLaserDriver.supply_v``.

.. math::

   V_{sw} = V_x + D - V_y

the dim level's current flows into the rail, so the output stands above it (``rail``).

| Implemented by ``PushPullLaserDriver.rail_v``.

.. math::

   W_n = \frac{I_b + \frac{I_m}{2}}{\frac{\frac{\left(V_{DD} - V_{TH} - \frac{V_x}{2}\right) V_x}{1 + \frac{V_x}{E_v}} \left(1 + \frac{2 V_x}{A_{v0} V^{*}}\right)}{R_{on} W \left(V_{DD} - V_{TH}\right)}}

the bright level's current at V_x, in triode (``pull_down``).

| Implemented by ``PushPullLaserDriver.from_response``.

.. math::

   W_p = \frac{I_b - \frac{I_m}{2}}{\frac{\frac{\left(V_x + D - V_{TH} - \frac{V_y}{2}\right) V_y}{1 + \frac{V_y}{E_v}} \left(1 + \frac{2 V_y}{A_{v0} V^{*}}\right)}{R_{on} W \left(V_{DD} - V_{TH}\right)}}

the dim level's current into the rail: the output is the device's source, its gate at ground (``pull_up``).

| Implemented by ``PushPullLaserDriver.from_response``.

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   I_x = W_n \frac{\frac{\left(V_{DD} - V_{TH} - \frac{V_x}{2}\right) V_x}{1 + \frac{V_x}{E_v}} \left(1 + \frac{2 V_x}{A_{v0} V^{*}}\right)}{R_{on} W \left(V_{DD} - V_{TH}\right)}

what the width carries: the bright level (``bright_current``).

| Implemented by ``SwitchLaw.density``.

.. math::

   \tau_1 = \frac{C_1 R_{out} \left(r_s + R_d\right) + C_2 R_d \left(r_s + R_{out}\right) + L_s}{R_{out} + r_s + R_d}

each capacitance through the resistance it sees and the inductance over the loop's (``first_moment``).

| Implemented by ``PushPullLaserDriver.tau_s``.

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   D = V_{hi} - V_{lo} + r_s I_m

the laser's own V(I) at its two levels, and the package's drop (``voltage_swing``).

.. math::

   R_x = \frac{1}{\left(I_b + \frac{I_m}{2}\right) \left(\frac{V_{DD} - V_{TH} - V_x}{\left(V_{DD} - V_{TH} - \frac{V_x}{2}\right) V_x} - \frac{1}{E_v + V_x} + \frac{2}{A_{v0} V^{*} + 2 V_x}\right)}

the triode current's slope (``bright_resistance``).

| Implemented by ``PushPullLaserDriver.r_levels_ohm``.

.. math::

   R_y = \frac{1}{\left(I_b - \frac{I_m}{2}\right) \left(\frac{V_x + D - V_{TH}}{\left(V_x + D - V_{TH} - \frac{V_y}{2}\right) V_y} - \frac{1}{E_v + V_y} + \frac{2}{A_{v0} V^{*} + 2 V_y}\right)}

the same, its gate drive moving with the output (``dim_resistance``).

| Implemented by ``PushPullLaserDriver.r_levels_ohm``.

.. math::

   R_{out} = \frac{R_x + R_y}{2}

one resistance for both levels (``port_resistance``).

| Implemented by ``PushPullLaserDriver.r_out_ohm``.

.. math::

   C_o = C_d/W \left(W_n + W_p\right)

both devices' drains (``drains``).

| Implemented by ``PushPullLaserDriver.c_port_f``.

.. math::

   C_1 = C_o + C_p

the devices and the pad (``driver_node``).

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   S_n = \frac{4 k_B T}{R_x}

the pull-down's in the bright level, a resistance (``noise``).

| Implemented by ``PushPullLaserDriver.noise_a2_per_hz``.

Power and bias
~~~~~~~~~~~~~~

.. math::

   P_o = V_S I_b

all of the laser's current comes from the lifted supply; the dim level's goes into the rail, V_sw (I_b / 2 - I_m / 4) of it (``power``).

| Implemented by ``PushPullLaserDriver.power_w``.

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

   V_{hi} - V_{lo} + r_s I_m \geq V_{max}

the laser's own voltage swing reaches the rating: nothing is left for the pull-down (``laser_asks_more_than_the_devices_hold``).

.. math::

   V_x + D > V_{max}

the off pull-down holds the output's dim level (``past_rated_voltage``).

Approximations and conventions
------------------------------

- An inverter; the class goes on to a switch and a cascode a half where the swing is past one device, by the same law.
- Both devices in triode at their levels, one law for n and p.
- The loop that holds the lifted supply is ideal, and the rail sinks what flows into it.

Findings
--------

Where the implementing code and this entry's derivation part, or what it leaves to a later step.

- The stage was first sized by its devices' resistance near no voltage: an 8.6 um pull-down for 6.7 mA, of which a transistor-level transient found 4.5 mA to be the most it sinks there. Its eye, 65 % by the linear port, was all but closed.

Sources
-------

- S. Palermo, "VCSEL TX", ECEN 721 Optical Interconnects Circuits and Systems, lecture 8, Texas A&M University, current-mode and voltage-mode VCSEL drivers (library: ``ecen721_lecture8_ee721_vcsel_tx``)
- J. Proesel, C. Schow, A. Rylyakov, "25Gb/s 3.6pJ/b and 15Gb/s 1.37pJ/b VCSEL-Based Optical Links in 90nm CMOS", ISSCC, 2012, figure 24.5.1: a pair steering 8 mA between the laser and a dummy, a 55 ohm termination with a coil (library: ``ecen721_2012_25gbps_vcsel_link_proesel_isscc``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
