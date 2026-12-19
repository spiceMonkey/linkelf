Cascode stage
=============

:Key: ``amplifier.cascode``
:Family: Amplifier stage
:Status: reference: documented and checked against an independent solve; no class implements it yet
:Implemented by: none (a reference entry)

A common-source device M1 under a common-gate device M2: M2 holds M1's drain nearly still, so M1's C_gd is multiplied by about 1 + g_m1 / g_m2 rather than by the stage's gain, and the output resistance rises by about g_m2 r_o2. Its cost is a second V\* of headroom and a non-dominant pole at the middle node.

Schematic
---------

.. image:: svg/amplifier.cascode.svg
   :alt: Cascode stage, its schematic

Small-signal model
------------------

Nodes: the input (an ideal source), the middle node X (M1's drain, M2's source), the output (R_D, C_out). M1 as g_m1 v_in and g_o1 from X to ground, C_gd1 between the input and X; M2 as g_m2 (1 + eta_b) v_X and g_o2 from the output to X, its gate at AC ground; C_X = M1's drain junction and M2's C_ss at X; C_out = C_L and M2's C_dd at the output.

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
   * - :math:`A_0`
     - ``A0``
     - V/V
     - the DC gain's magnitude (r_o infinite in the design)
   * - :math:`f_p`
     - ``f_p``
     - Hz
     - the output (dominant) pole
   * - :math:`C_L`
     - ``C_L``
     - F
     - the loading: the output node's capacitance without M2's own drain

The circuit
~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`g_{m1}`
     - ``g_m1``
     - S
     - M1's transconductance
   * - :math:`g_{m2}`
     - ``g_m2``
     - S
     - M2's transconductance
   * - :math:`R_D`
     - ``R_D``
     - ohm
     - the load resistor
   * - :math:`I_D`
     - ``I_D``
     - A
     - the stage's current, the same in both devices (not drawn)
   * - :math:`V^{*}_2`
     - ``V_ov2``
     - V
     - M2's V\* (not drawn)
   * - :math:`C_X`
     - ``C_X``
     - F
     - the middle node's capacitance to ground (not drawn: the devices')
   * - :math:`C_{out}`
     - ``C_out``
     - F
     - the output node's whole capacitance (not drawn: C_L is)
   * - :math:`C_{gd1}`
     - ``C_gd1``
     - F
     - M1's gate-drain capacitance, from the input to X (not drawn: M1's)

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`g_{m2}'`
     - ``g_m2p``
     - S
     - the transconductance X sees, g_m2 (1 + eta_b)
   * - :math:`g_{o1}`
     - ``g_o1``
     - S
     - M1's output conductance
   * - :math:`g_{o2}`
     - ``g_o2``
     - S
     - M2's output conductance
   * - :math:`R_{up}`
     - ``R_up``
     - ohm
     - the resistance looking into M2's drain at DC
   * - :math:`R_{out}`
     - ``R_out``
     - ohm
     - the output resistance at DC
   * - :math:`A_{dc}`
     - ``A_dc``
     - V/V
     - the DC gain's magnitude with both r_o
   * - :math:`H(s)`
     - ``H``
     - V/V
     - the voltage gain v_out / v_in
   * - :math:`f_X`
     - ``f_X``
     - Hz
     - the middle node's (non-dominant) pole
   * - :math:`C_{in}`
     - ``C_in``
     - F
     - the input capacitance at low frequency
   * - :math:`P`
     - ``P``
     - W
     - the power from the supply
   * - :math:`S_{M1}`
     - ``S_M1``
     - V^2/Hz
     - M1's channel noise referred to the input
   * - :math:`S_{M2}`
     - ``S_M2``
     - V^2/Hz
     - M2's channel noise referred to the input
   * - :math:`S_{R_D}`
     - ``S_RD``
     - V^2/Hz
     - R_D's noise referred to the input
   * - :math:`S_{in}`
     - ``S_in``
     - V^2/Hz
     - the whole input-referred noise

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
     - M1, M2
     - small-signal, at the devices' V\* and channel length (one figure for M1 and M2)
   * - :math:`\rho_{gd}`
     - ``rho_gd``
     - 1
     - C_gd / C_gg, the gate-drain (Miller) part of the gate capacitance
     - M1
     - at M1's V\*, its drain at the middle node's DC voltage
   * - :math:`\rho_{dd}`
     - ``rho_dd``
     - 1
     - C_dd / C_gg, the drain's own capacitance (its junction and C_gd, gate and source at AC ground) over the gate's: the drain-to-gate capacitance ratio
     - M1, M2
     - at each device's V\*, its drain at its DC voltage
   * - :math:`\rho_{ss}`
     - ``rho_ss``
     - 1
     - C_ss / C_gg, the source's own capacitance (C_gs and its junction, gate and drain at AC ground) over the gate's
     - M2
     - at M2's V\*, its source at the middle node's DC voltage
   * - :math:`\eta_b`
     - ``eta_b``
     - 1
     - g_mb / g_m, the body effect's share of the transconductance
     - M2
     - at M2's V\*, its source-body voltage the middle node's
   * - :math:`A_{v0}`
     - ``a_v0``
     - V/V
     - the intrinsic gain g_m r_o = g_m / g_ds
     - M1, M2
     - at each device's V\*, channel length and drain-source voltage
   * - :math:`\gamma_n`
     - ``gamma_n``
     - 1
     - the channel noise coefficient: the drain current noise 4 k T gamma_n g_m
     - M1, M2
     - the white drain-current noise in saturation at each device's V\*
   * - :math:`V^{*}`
     - ``v_star``
     - V
     - 2 I_D / g_m, the inverse of the current efficiency (the overdrive of a square-law device)
     - M1
     - M1's bias, 2 I_D / g_m1
   * - :math:`V_{DD}`
     - ``v_dd``
     - V
     - the supply the topology runs from
     -  
     - the stage's supply

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`V^{*}_2` (``V_ov2``): M2's V\*: smaller raises g_m2 (a faster middle node, less Miller multiplication of C_gd1, less M2 noise) and saves headroom, for a wider M2 and more C_X
- :math:`V^{*}` (``v_star``): M1's V\*: sets I_D for the g_m1 the gain and pole fixed

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   g_{m1} = \frac{2 \pi f_p A_0 C_L}{1 - \frac{2 \pi f_p \rho_{dd} A_0 V^{*}}{V^{*}_2 \omega_T}}

g_m1 from the gain and the output pole, M2's own drain on the output node: g_m1 R_D = A0, R_D = 1 / (w_p (C_L + rho_dd g_m2 / w_T)), g_m2 = g_m1 V\* / V\*_2 (``g_m1_from_response``).

.. math::

   R_D = \frac{A_0}{g_{m1}}

the load from the gain (``r_d_from_response``).

.. math::

   g_{m2} = \frac{2 I_D}{V^{*}_2}

M2 carries the same current at its own V\* (``g_m2_from_current``).

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   g_{m2}' = g_{m2} \left(1 + \eta_b\right)

the body effect adds to what X sees (``g_m_seen``).

.. math::

   g_{o1} = \frac{g_{m1}}{A_{v0}}

M1's g_ds (``output_conductance_1``).

.. math::

   g_{o2} = \frac{g_{m2}}{A_{v0}}

M2's g_ds (``output_conductance_2``).

.. math::

   H(s) = \frac{-\left(g_{m1} - s C_{gd1}\right) \left(g_{m2}' + g_{o2}\right)}{\left(\frac{1}{R_D} + s C_{out} + g_{o2}\right) \left(g_{m2}' + g_{o1} + g_{o2} + s \left(C_X + C_{gd1}\right)\right) - g_{o2} \left(g_{m2}' + g_{o2}\right)}

the voltage gain, exact with both r_o for an ideal source at the input (``transfer``).

.. math::

   A_{dc} = \frac{g_{m1} \left(g_{m2}' + g_{o2}\right)}{g_{m2}' + g_{o1} + g_{o2}} R_{out}

the DC gain's magnitude: M1's current, a little of it lost to r_o1, into R_out (``dc_gain``).

.. math::

   A_0 = g_{m1} R_D

the DC gain with r_o infinite (``gain_design``).

.. math::

   f_p = \frac{1}{2 \pi R_D C_{out}}

the output pole (r_o infinite) (``output_pole``).

.. math::

   f_X = \frac{g_{m2}'}{2 \pi \left(C_X + C_{gd1}\right)}

the middle node's pole: M2's source looks like 1 / g_m2', C_gd1 to the (ideal) input counted to ground (``middle_pole``).

*Exact with r_o infinite: the middle node then decouples from the output, whose current it sets.*

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C_{out} = C_L + \frac{\rho_{dd} g_{m2}}{\omega_T}

the output node's capacitance: M2's gate at AC ground puts its C_gd in C_dd (``output_node``).

.. math::

   C_X = \frac{\left(\rho_{dd} - \rho_{gd}\right) g_{m1}}{\omega_T} + \frac{\rho_{ss} g_{m2}}{\omega_T}

the middle node's capacitance to ground: M1's drain junction and M2's source (C_gs2 to the AC-ground gate, C_sb2) (``middle_node``).

.. math::

   C_{gd1} = \frac{\rho_{gd} g_{m1}}{\omega_T}

M1's C_gd from the input to X (``bridging``).

.. math::

   R_{up} = \frac{1}{g_{o2}} + \frac{1 + \frac{g_{m2}'}{g_{o2}}}{g_{o1}}

looking into M2's drain at DC: r_o2 + r_o1 (1 + g_m2' r_o2) (``resistance_up``).

.. math::

   R_{out} = R_D \parallel R_{up}

the output resistance at DC (``output_resistance``).

.. math::

   C_{in} = \frac{\left(1 - \rho_{gd}\right) g_{m1}}{\omega_T} + C_{gd1} \left(1 + \frac{g_{m1}}{g_{m2}'}\right)

the load on the driver at low frequency: C_gs1 and C_gd1 multiplied by the input-to-X gain, about g_m1 / g_m2' (``input_capacitance``).

*r_o infinite.*

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   S_{M1} = \frac{4 k_B T \gamma_n g_{m1}}{\left|g_{m1} - s C_{gd1}\right|^{2}}

M1's channel noise at the input (``noise_m1``).

*r_o infinite.*

.. math::

   S_{M2} = \frac{4 k_B T \gamma_n g_{m2} \left|s \left(C_X + C_{gd1}\right)\right|^{2}}{\left|g_{m2}' \left(g_{m1} - s C_{gd1}\right)\right|^{2}}

M2's channel noise: none at DC (it circulates in M2), rising through the middle node's capacitance (``noise_m2``).

*r_o infinite.*

.. math::

   S_{R_D} = \frac{\frac{4 k_B T}{R_D} \left|g_{m2}' + s \left(C_X + C_{gd1}\right)\right|^{2}}{\left|g_{m2}' \left(g_{m1} - s C_{gd1}\right)\right|^{2}}

R_D's noise at the input: 4 k T / (g_m1^2 R_D) at low frequency (``noise_load``).

*r_o infinite.*

.. math::

   S_{in} = S_{M1} + S_{M2} + S_{R_D}

the sources are independent (``noise_total``).

Power and bias
~~~~~~~~~~~~~~

.. math::

   I_D = \frac{g_{m1} V^{*}}{2}

the stage's current (``bias_current``).

.. math::

   P = I_D V_{DD}

the stage's current from the supply (``power``).

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   \frac{2 \pi f_p \rho_{dd} A_0 V^{*}}{V^{*}_2 \omega_T} \geq 1

the gain-bandwidth A0 f_p at or past f_T V\*_2 / (rho_dd V\*): M2's own drain alone sets a lower output pole at that gain (``gain_bandwidth_past_f_t``).

.. math::

   V_{DD} - I_D R_D < V^{*} + V^{*}_2

the drop on R_D leaves less than V\* for M1 and V\*_2 for M2: one of them leaves saturation (``no_headroom``).

Approximations and conventions
------------------------------

- The design and the poles take r_o infinite; the transfer, R_out and the DC gain are exact with both r_o.
- An ideal source at the input (C_gs1 then draws current but does not shape H).
- One omega_T and rho figures for M1 and M2, read at one V\*; with V\*_2 apart from V\* they differ.
- Square-law saturation edges in the headroom limit.

Sources
-------

- B. Razavi, "The Design of a Transimpedance Amplifier", IEEE Solid-State Circuits Magazine (The Analog Mind), 2023, the follower and cascode stages around a TIA (library: ``razavi2023_sscm_tia``)
- S. Palermo, "Transimpedance Amplifiers (TIAs)", ECEN 689 High-Speed Links Circuits and Systems, lecture 5, Texas A&M University, the gain stages after a TIA input (library: ``palermo_l5_689``)
- Equalization circuits' compact models built from the last stage backwards, UC Berkeley technical report UCB/EECS-2016-178, chapter 4: a stage's g_m from its gain, its pole and its self-loading (library: ``ucb_eecs_2016_178``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
