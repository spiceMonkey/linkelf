Bridged T-coil
==============

:Key: ``esd.bridged_t_coil``
:Family: ESD network
:Status: built: a class or function of the package implements it, and its equations are checked against it and against an independent solve
:Implemented by: :class:`~linkelf.core.signal.analog.esd_circuit.BridgedTCoilEsd`

Two coupled coils L1 and L2 from the pad (A) to the core's terminal (B), the clamp at their centre tap (X), a bridging capacitance C_B from A to B. With C_L = C_ESD + C_core at X and R at B, the input impedance at A is R at every frequency when L1 = L2 = (C_L R^2 / 4)(1 + 1 / (4 zeta^2)), k = (4 zeta^2 - 1) / (4 zeta^2 + 1) and C_B = C_L / (16 zeta^2). Its bandwidth is 4 zeta x(zeta) times the clamp's own: 2.72 at zeta = sqrt(3) / 2 (k = 1/2, a uniform group delay).

**When to choose it.** The usual choice where the clamp is most of the capacitance: 2.7 times its bandwidth at the clamp, and a match at every frequency with ideal coils and nothing at the pad or the core. Capacitance there takes from both; it needs a coupled coil.

Schematic
---------

.. image:: svg/esd.bridged_t_coil.svg
   :alt: Bridged T-coil, its schematic

Small-signal model
------------------

The coupled coils as their equivalent T: L1 + M from A, L2 + M from B and -M in the centre branch with C_X to ground (M = k sqrt(L1 L2), the coils aiding from A to B), each coil's loss R_s in series with it; C_B from A to B; C_pad at A. The centre tap's voltage over the current into A is R / ((R C_L)^2 s^2 / (16 zeta^2) + R C_L s / 2 + 1).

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
   * - :math:`C_{ESD}`
     - ``C_esd``
     - F
     - the loading: the clamp's capacitance its protection needs
   * - :math:`C_{pad}`
     - ``C_pad``
     - F
     - the loading: the pad's own capacitance, at port 1
   * - :math:`C_{core}`
     - ``C_core``
     - F
     - the loading: the core's own capacitance at port 2, held by the core
   * - :math:`R`
     - ``R``
     - ohm
     - the resistance the network is designed against, at port 2
   * - :math:`\zeta`
     - ``zeta``
     - 1
     - the response's damping, the second-order response's from the pad to the termination

The circuit
~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`L_1`
     - ``L_1``
     - H
     - the coil from the pad to the centre tap
   * - :math:`L_2`
     - ``L_2``
     - H
     - the coil from the centre tap to the core's terminal
   * - :math:`k`
     - ``k_m``
     - 1
     - the coils' coupling
   * - :math:`C_B`
     - ``C_B``
     - F
     - the bridging capacitance from A to B
   * - :math:`f_Q`
     - ``f_Q``
     - Hz
     - the frequency the coils' Q is stated at (not drawn)
   * - :math:`R_s`
     - ``R_s``
     - ohm
     - each coil's loss resistance, in series with it (not drawn)

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`C_L`
     - ``C_L``
     - F
     - the capacitance the closed form compensates, at the centre tap
   * - :math:`M`
     - ``M``
     - H
     - the mutual inductance
   * - :math:`L_{tot}`
     - ``L_tot``
     - H
     - the whole inductance from A to B, L1 + L2 + 2 M
   * - :math:`x(\zeta)`
     - ``x_z``
     - 1
     - a second-order low pass's -3 dB frequency over its natural frequency
   * - :math:`BWX`
     - ``BWX``
     - 1
     - the bandwidth over the clamp's own, 1 / (2 pi R C_L)
   * - :math:`f_{3dB}`
     - ``f_3dB``
     - Hz
     - the -3 dB bandwidth of the centre tap's voltage
   * - :math:`Z_X(s)`
     - ``Z_X``
     - ohm
     - the centre tap's voltage over the current into the pad
   * - :math:`Z_{in}(s)`
     - ``Z_in``
     - ohm
     - the pad's input impedance, with C_L at the centre tap and R at B
   * - :math:`S_{coil}`
     - ``S_coil``
     - V^2/Hz
     - each coil's loss's noise, a voltage in series with it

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
   * - :math:`Q_{ind}`
     - ``q_ind``
     - 1
     - an on-chip inductor's quality factor omega L / R_s: its series loss resistance R_s at that frequency
     - the coils
     - the coil as drawn (its width, turns and metal), at the frequency f_Q (inf: lossless)

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`\zeta` (``zeta``): the damping sets k and C_B: k from 0.18 to 0.6 by default (Galal and Razavi's range); 1/2 at a uniform group delay
- :math:`C_L` (``C_L``): the capacitance it compensates, the clamp alone up to the clamp with the core's: a design against an amplifier's input picks it with R for the least noise
- :math:`R` (``R``): the resistance it is designed against, a quarter to four times the termination

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C_L = C_{ESD} + C_{core}

the capacitance at the centre tap the design holds (``compensated``).

| Implemented by ``BridgedTCoilEsd.c_design_f``.

.. math::

   L_1 = \frac{C_L R^{2}}{4} \left(1 + \frac{1}{4 \zeta^{2}}\right)

each coil (``coil_one``).

| Implemented by ``BridgedTCoilEsd.from_response``.

.. math::

   L_2 = L_1

the coils equal: a symmetric T-coil (``coil_two``).

| Implemented by ``BridgedTCoilEsd.from_response``.

.. math::

   k = \frac{4 \zeta^{2} - 1}{4 \zeta^{2} + 1}

the coupling (``coupling``).

| Implemented by ``BridgedTCoilEsd.from_response``.

.. math::

   C_B = \frac{C_L}{16 \zeta^{2}}

the bridge (``bridge``).

| Implemented by ``BridgedTCoilEsd.from_response``.

.. math::

   R_s = \frac{2 \pi f_Q L_1}{Q_{ind}}

each coil's loss from its Q at f_Q (``coil_loss``).

| Implemented by ``_coil_r``.

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   M = k \sqrt{L_1 L_2}

the mutual inductance (``mutual``).

| Implemented by ``BridgedTCoilEsd.m_h``.

.. math::

   L_{tot} = L_1 + L_2 + 2 M

the whole inductance: R^2 C_L at the design (``total``).

.. math::

   Z_X(s) = \frac{R}{\frac{\left(R C_L\right)^{2} s^{2}}{16 \zeta^{2}} + \frac{R C_L s}{2} + 1}

the design's response at the centre tap (``centre_tap``).

| Implemented by ``BridgedTCoilEsd.centre_tap_transfer``.

.. math::

   x(\zeta) = \sqrt{1 - 2 \zeta^{2} + \sqrt{\left(1 - 2 \zeta^{2}\right)^{2} + 1}}

the second-order low pass's -3 dB point over its natural frequency (``shape``).

| Implemented by ``low_pass_bandwidth_ratio``.

.. math::

   BWX = 4 \zeta x(\zeta)

its natural frequency 4 zeta times the clamp's own pole (``extension``).

| Implemented by ``BridgedTCoilEsd.bandwidth_extension``.

.. math::

   f_{3dB} = \frac{BWX}{2 \pi R C_L}

the -3 dB bandwidth at the centre tap (``bandwidth``).

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   Z_{in}(s) = R

R at every frequency, lossless, with the whole C_L at the centre tap (``input_impedance``).

*With the core's capacitance at B beside R instead of at the centre tap, Z_in departs from R (the class's notes).*

| Implemented by ``BridgedTCoilEsd.input_impedance``.

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   S_{coil} = 4 k_B T R_s

each coil's loss, a thermal voltage in series with it: at port 2 with port 1 open, 4 k T Re Z_22 (Twiss) (``noise_coil``).

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   \zeta \leq \frac{1}{2}

the coupling (4 zeta^2 - 1) / (4 zeta^2 + 1) is above 0 only for a damping above 1/2: coupled coils that oppose give no constant resistance (``coupling_not_positive``).

.. math::

   C_L \leq 0

a T-coil compensates the capacitance at its centre tap: it is above 0 (``nothing_to_compensate``).

.. math::

   R \leq 0

the network is designed against a termination above 0 (``no_termination``).

Approximations and conventions
------------------------------

- The clamp a linear capacitance, off (the networks are small-signal); its series resistance, its nonlinearity and its conduction not modelled.
- The coils' loss a constant resistance each, its value at f_Q; equal resistances leave the midband signal at the centre tap unchanged with a source of R (Galal and Razavi). The coils' capacitance between turns taken in C_B.
- The pad's capacitance at A not compensated (an asymmetric T-coil that absorbs it has no closed form).

Findings
--------

Where the implementing code and this entry's derivation part, or what it leaves to a later step.

- The closed form puts the whole C_L at the centre tap; the class's network holds the clamp alone at X and leaves the core its own capacitance, which a link places at port 2, where Z_in departs from R (the class's notes).

Sources
-------

- S. Galal and B. Razavi, "Broadband ESD protection circuits in CMOS technology", IEEE JSSC 38(12), 2003, Section III, Equations (2) to (4) and (8): the T-coil's design and its centre tap's response
- B. Razavi, "The bridged T-coil", IEEE Solid-State Circuits Magazine, Fall 2015, the T-coil's constant input resistance, its coupling and bridge from the damping

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
