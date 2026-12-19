Common-gate TIA input
=====================

:Key: ``tia.common_gate_input``
:Family: Transimpedance amplifier
:Status: reference: documented and checked against an independent solve; no class implements it yet
:Implemented by: none (a reference entry)

An open-loop TIA input: the photodiode's current enters M1's source, whose low input resistance 1 / g_m isolates the photodiode's capacitance; the current flows on to R_D, which sets the transimpedance. Its noise at low frequencies is R_D's own, 4 k T / R_T, so the gain and the noise cannot be traded apart as in a feedback TIA.

Schematic
---------

.. image:: svg/tia.common_gate_input.svg
   :alt: Common-gate TIA input, its schematic

Small-signal model
------------------

M1 with its gate at AC ground: the channel g_m (v_g - v_s) + g_mb (v_b - v_s) + g_ds (v_d - v_s) from drain to source, its source node loaded by C_S (C_PD and M1's own C_ss = rho_ss C_gg), its drain by 1 / R_D + s C_D (C_L and M1's own C_dd = rho_dd C_gg). The bias source an ideal current source with its device's channel noise. The input a current into the source node.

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
   * - :math:`R_T`
     - ``R_T``
     - ohm
     - the transimpedance at DC
   * - :math:`f_{in}`
     - ``f_in``
     - Hz
     - the input node's pole
   * - :math:`C_{PD}`
     - ``C_PD``
     - F
     - the loading at the input: the input node's capacitance without M1's own source (the photodiode, its pad and ESD, the bias device's drain)
   * - :math:`C_L`
     - ``C_L``
     - F
     - the loading at the output: what the stage drives

The circuit
~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`g_m`
     - ``g_m``
     - S
     - M1's transconductance
   * - :math:`R_D`
     - ``R_D``
     - ohm
     - the load resistor
   * - :math:`I_D`
     - ``I_D``
     - A
     - M1's bias current, the bias source's
   * - :math:`V^{*}_B`
     - ``V_ovB``
     - V
     - the bias device's V\* (not drawn)
   * - :math:`g_{mB}`
     - ``g_mB``
     - S
     - the bias device's transconductance, 2 I_D / V\*_B (not drawn)
   * - :math:`C_S`
     - ``C_S``
     - F
     - the input node's whole capacitance (not drawn: C_PD is, M1's source with the device)
   * - :math:`C_D`
     - ``C_D``
     - F
     - the output node's whole capacitance (not drawn: C_L is, M1's drain with the device)

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`g_m'`
     - ``g_mp``
     - S
     - the transconductance the source node sees, g_m (1 + eta_b)
   * - :math:`g_o`
     - ``g_o``
     - S
     - M1's output conductance g_m / A_v0
   * - :math:`Z_T(s)`
     - ``Z_T``
     - ohm
     - the transimpedance v_out / i_in
   * - :math:`R_{in}`
     - ``R_in``
     - ohm
     - the input resistance at DC the photodiode sees
   * - :math:`R_{out}`
     - ``R_out``
     - ohm
     - the output resistance at DC the next stage sees
   * - :math:`f_{out}`
     - ``f_out``
     - Hz
     - the output node's pole
   * - :math:`f_{3dB}`
     - ``f_3dB``
     - Hz
     - the -3 dB bandwidth of the two real poles
   * - :math:`P`
     - ``P``
     - W
     - the power from the supply
   * - :math:`S_{R_D}`
     - ``S_RD``
     - A^2/Hz
     - R_D's thermal noise referred to the input current
   * - :math:`S_{M1}`
     - ``S_M1``
     - A^2/Hz
     - M1's channel noise referred to the input current
   * - :math:`S_{B}`
     - ``S_B``
     - A^2/Hz
     - the bias device's channel noise referred to the input current
   * - :math:`S_{in}`
     - ``S_in``
     - A^2/Hz
     - the whole input-referred current noise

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
     - M1
     - small-signal, at M1's V\* and channel length
   * - :math:`\rho_{ss}`
     - ``rho_ss``
     - 1
     - C_ss / C_gg, the source's own capacitance (C_gs and its junction, gate and drain at AC ground) over the gate's
     - M1
     - at M1's V\* and channel length, its source at the input node's DC voltage
   * - :math:`\rho_{dd}`
     - ``rho_dd``
     - 1
     - C_dd / C_gg, the drain's own capacitance (its junction and C_gd, gate and source at AC ground) over the gate's: the drain-to-gate capacitance ratio
     - M1
     - at M1's V\* and channel length, its drain at the output's mid-swing voltage
   * - :math:`\eta_b`
     - ``eta_b``
     - 1
     - g_mb / g_m, the body effect's share of the transconductance
     - M1
     - at M1's V\*, its source-body voltage the input node's DC voltage
   * - :math:`A_{v0}`
     - ``a_v0``
     - V/V
     - the intrinsic gain g_m r_o = g_m / g_ds
     - M1
     - at M1's V\*, channel length and drain-source voltage
   * - :math:`\gamma_n`
     - ``gamma_n``
     - 1
     - the channel noise coefficient: the drain current noise 4 k T gamma_n g_m
     - M1, the bias device
     - the white drain-current noise in saturation at each device's V\*
   * - :math:`V^{*}`
     - ``v_star``
     - V
     - 2 I_D / g_m, the inverse of the current efficiency (the overdrive of a square-law device)
     - M1
     - M1's bias, 2 I_D / g_m
   * - :math:`V_{DD}`
     - ``v_dd``
     - V
     - the supply the topology runs from
     -  
     - the TIA's supply

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`V^{*}` (``v_star``): sets I_D = g_m V\* / 2 for the g_m the input pole fixed: smaller for less power and less drop on R_D
- :math:`V^{*}_B` (``V_ovB``): the bias device's V\*: larger lowers its noise 4 k T gamma_n 2 I_D / V\*_B but takes headroom
- :math:`\omega_T` (``omega_T``): M1's channel length and V\* choose it: a higher f_T leaves less of the input node to M1's own source

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   R_D = R_T

every input current flows through M1 at DC (the bias source is ideal), so the DC transimpedance is R_D (``r_d_from_response``).

.. math::

   g_m = \frac{2 \pi f_{in} C_{PD}}{1 + \eta_b - \frac{2 \pi f_{in} \rho_{ss}}{\omega_T}}

g_m from the input pole on C_PD and M1's own source: g_m (1 + eta_b) = w_in (C_PD + rho_ss g_m / w_T) (``g_m_from_response``).

.. math::

   g_{mB} = \frac{2 I_D}{V^{*}_B}

the bias device's transconductance at its V\* (``bias_device_g_m``).

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   g_m' = g_m \left(1 + \eta_b\right)

the body effect adds to what the source node sees (``g_m_seen``).

.. math::

   g_o = \frac{g_m}{A_{v0}}

M1's g_ds (``output_conductance``).

.. math::

   Z_T(s) = \frac{g_m' + g_o}{\left(\frac{1}{R_D} + s C_D\right) \left(g_m' + g_o\right) + s C_S \left(\frac{1}{R_D} + s C_D + g_o\right)}

the transimpedance, exact with M1's r_o (``transimpedance``).

.. math::

   R_T = R_D

the DC transimpedance (``transimpedance_dc``).

.. math::

   f_{in} = \frac{g_m'}{2 \pi C_S}

the input node's pole (``input_pole``).

*r_o infinite: the poles of Z_T with g_o = 0 are exactly g_m' / C_S and 1 / (R_D C_D).*

.. math::

   f_{out} = \frac{1}{2 \pi R_D C_D}

the output node's pole (``output_pole``).

*r_o infinite.*

.. math::

   f_{3dB} = \sqrt{\frac{\sqrt{\left({f_{in}}^{2} + {f_{out}}^{2}\right)^{2} + 4 {f_{in}}^{2} {f_{out}}^{2}} - {f_{in}}^{2} - {f_{out}}^{2}}{2}}

the -3 dB frequency of two real poles: the root of (1 + f^2 / f_in^2)(1 + f^2 / f_out^2) = 2 (``bandwidth``).

*r_o infinite.*

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C_S = C_{PD} + \frac{\rho_{ss} g_m}{\omega_T}

the input node's whole capacitance (``input_node``).

.. math::

   C_D = C_L + \frac{\rho_{dd} g_m}{\omega_T}

the output node's whole capacitance (C_gd to the grounded gate is in C_dd) (``output_node``).

.. math::

   R_{in} = \frac{1 + g_o R_D}{g_m' + g_o}

the input resistance at DC: 1 / g_m' raised by the drain's load through r_o (``input_resistance``).

.. math::

   R_{out} = R_D

the output resistance at DC: the source node has no DC path but the ideal bias, so M1's drain looks infinite (``output_resistance``).

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   S_{R_D} = \frac{4 k_B T}{R_D} \left|1 + \frac{s C_S}{g_m'}\right|^{2}

R_D's 4 k T / R_D at the input: flat at 4 k T / R_T, rising past the input pole (``noise_load``).

*r_o infinite.*

.. math::

   S_{M1} = 4 k_B T \gamma_n g_m \left|\frac{s C_S}{g_m'}\right|^{2}

M1's channel noise at the input: none at DC (it circulates in M1), rising as f^2 through C_S (``noise_m1``).

*r_o infinite.*

.. math::

   S_{B} = 4 k_B T \gamma_n g_{mB}

the bias device's noise, in parallel with the input (``noise_bias``).

.. math::

   S_{in} = S_{R_D} + S_{M1} + S_{B}

the sources are independent (``noise_total``).

Power and bias
~~~~~~~~~~~~~~

.. math::

   I_D = \frac{g_m V^{*}}{2}

M1's current at its V\* (``bias_current``).

.. math::

   P = I_D V_{DD}

the bias current from the supply (``power``).

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   \frac{2 \pi f_{in} \rho_{ss}}{\omega_T} \geq 1 + \eta_b

the input pole at or past f_T (1 + eta_b) / rho_ss: M1's own source capacitance alone sets a lower pole at any g_m (``input_pole_past_f_t``).

.. math::

   V_{DD} - I_D R_D < V^{*} + V^{*}_B

the drop on R_D leaves less than V\* for M1 and V\*_B for the bias device: one of them leaves saturation (``no_headroom``).

Approximations and conventions
------------------------------

- The transimpedance and the input resistance are exact with M1's r_o; the poles, the bandwidth and the noise take r_o infinite.
- The bias source is ideal (no output conductance); its drain capacitance belongs to C_PD.
- The gate is at AC ground, so M1's C_gs and C_sb load the source (C_ss) and its C_gd and C_db the drain (C_dd) exactly.
- Saturation at V_DS = V\* (a square-law edge) in the headroom limit.

Sources
-------

- S. Palermo, "Transimpedance Amplifiers (TIAs)", ECEN 689 High-Speed Links Circuits and Systems, lecture 5, Texas A&M University, the common-gate and regulated-cascode input stages (library: ``palermo_l5_689``)
- S. Palermo, "Transimpedance Amplifiers", ECEN 721 Optical Interconnects Circuits and Systems, lecture 5, Texas A&M University, the common-gate TIA's input resistance, bandwidth and noise (library: ``ecen721_lecture5_ee721_tias``)
- C. Kromer, G. Sialm, T. Morf, M. L. Schmatz, F. Ellinger, D. Erni and H. Jaeckel, "A Low-Power 20-GHz 52-dB-ohm Transimpedance Amplifier in 80-nm CMOS", IEEE J. Solid-State Circuits, vol. 39, no. 6, 2004, the common-gate input with gain boosting (library: ``ecen721_2004_tia_20ghz_kromer_jssc``)
- B. Razavi, "The Design of a Transimpedance Amplifier", IEEE Solid-State Circuits Magazine (The Analog Mind), 2023, the TIA's noise-bandwidth trade and its input stage (library: ``razavi2023_sscm_tia``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
