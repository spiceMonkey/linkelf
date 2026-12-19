Passive RC equalizer
====================

:Key: ``ctle.passive_rc``
:Family: CTLE
:Status: built: a class or function of the package implements it, and its equations are checked against it and against an independent solve
:Implemented by: :class:`~linkelf.core.signal.analog.ctle_circuit.PassiveRcCtle`

A passive CTLE: R1 in parallel with C1 in series with the signal, R2 in parallel with C2 to ground, in each leg. It takes the low frequencies down and gains nothing at Nyquist.

Schematic
---------

.. image:: svg/ctle.passive_rc.svg
   :alt: Passive RC equalizer, its schematic

Small-signal model
------------------

A divider of Z1 = R1 \|\| 1 / (s C1) over Z2 = R2 \|\| 1 / (s C2), driven by a voltage source of no impedance and loaded by nothing but C2 (which holds the load's capacitance).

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
   * - :math:`g`
     - ``g``
     - V/V
     - the DC gain R2 / (R1 + R2), between 0 and 1
   * - :math:`f_{zero}`
     - ``f_zero``
     - Hz
     - the zero, 1 / (2 pi R1 C1)
   * - :math:`f_{pole}`
     - ``f_pole``
     - Hz
     - the pole
   * - :math:`C_2`
     - ``C_2``
     - F
     - the loading: the output node's capacitance to ground, the load's own included

The circuit
~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`R_1`
     - ``R_1``
     - ohm
     - the series resistor
   * - :math:`C_1`
     - ``C_1``
     - F
     - the series capacitor
   * - :math:`R_2`
     - ``R_2``
     - ohm
     - the shunt resistor (a shunt across both outputs is 2 R_2)

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`g_{HF}`
     - ``g_hf``
     - V/V
     - the high-frequency gain C1 / (C1 + C2)
   * - :math:`H(s)`
     - ``H``
     - V/V
     - the voltage gain
   * - :math:`Z_{out}`
     - ``Z_out``
     - ohm
     - the output impedance, Z1 \|\| Z2
   * - :math:`Z_{in}`
     - ``Z_in``
     - ohm
     - the input impedance its driver sees, Z1 + Z2
   * - :math:`S_{out}`
     - ``S_out``
     - V^2/Hz
     - the two legs' resistors' noise at the differential output

Device figures
--------------

None: the entry's values are its own circuit's.

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   g_{HF} = \frac{g f_{pole}}{f_{zero}}

the gain the pole leaves: g times the peaking f_pole / f_zero (``hf_gain_from_response``).

.. math::

   C_1 = \frac{g_{HF} C_2}{1 - g_{HF}}

C1 from the high-frequency divider (``c1_from_response``).

.. math::

   R_1 = \frac{1}{2 \pi f_{zero} C_1}

R1 puts the zero (``r1_from_response``).

.. math::

   R_2 = \frac{R_1 g}{1 - g}

R2 from the DC divider (``r2_from_response``).

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   H(s) = \frac{R_2 \left(1 + s R_1 C_1\right)}{R_1 + R_2 + s R_1 R_2 \left(C_1 + C_2\right)}

the divider (``transfer``).

| Implemented by ``PassiveRcCtle.h``.

.. math::

   g = \frac{R_2}{R_1 + R_2}

the DC gain (``dc_gain``).

| Implemented by ``PassiveRcCtle.dc_gain``.

.. math::

   f_{zero} = \frac{1}{2 \pi R_1 C_1}

the zero (``zero``).

| Implemented by ``PassiveRcCtle.zero_hz``.

.. math::

   f_{pole} = \frac{R_1 + R_2}{2 \pi R_1 R_2 \left(C_1 + C_2\right)}

the pole (``pole``).

| Implemented by ``PassiveRcCtle.pole_hz``.

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   Z_{out} = \frac{1}{\frac{1}{R_1} + s C_1 + \frac{1}{R_2} + s C_2}

what the next stage sees (``output_impedance``).

.. math::

   Z_{in} = \frac{R_1}{1 + s R_1 C_1} + \frac{R_2}{1 + s R_2 C_2}

what the driver must drive: it falls to the capacitors' at high frequency (``input_impedance``).

*The class assumes a driver of no impedance; a driver's own resistance adds to R1 and moves the zero and the pole.*

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   S_{out} = 8 k_B T \operatorname{Re}\left\{\frac{1}{\frac{1}{R_1} + s C_1 + \frac{1}{R_2} + s C_2}\right\}

the resistors' thermal noise at the differential output: 4 k T Re(Z_out) a leg, two legs (Nyquist's theorem) (``noise``).

| Implemented by ``linkelf.core.noise.devices.passive_noise_sources``.

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   \left(g \leq 0\right) \quad\mathrm{or}\quad \left(g \geq 1\right)

a passive divider's DC gain lies between 0 and 1 (``gain_out_of_range``).

.. math::

   \frac{g f_{pole}}{f_{zero}} \geq 1

a high-frequency gain C1 / (C1 + C2) of 1 or more: no finite C1 on that C2 gives it (``hf_gain_past_unity``).

Approximations and conventions
------------------------------

- Driven by a voltage source of no impedance; the load is a capacitance held in C2.
- A pole at or below the zero is a circuit too (a flat or falling shelf, no equalization): not refused.

Findings
--------

Where the implementing code and this entry's derivation part, or what it leaves to a later step.

- PassiveRcCtle has no from_response: the closed forms here, R1, C1 and R2 from g, the zero, the pole and the load C2, are checked by a round trip and the three refusals; the class could take them.

Sources
-------

- S. Palermo, "RX FIR & CTLE Equalization", ECEN 689 High-Speed Links Circuits and Systems, lecture 18, Texas A&M University, 2010, slides 11 to 15: the passive RC CTLE and the source-degenerated pair (library: ``palermo_l18_689_2010``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
