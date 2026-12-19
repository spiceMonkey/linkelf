Regulated-cascode (RGC) TIA input
=================================

:Key: ``tia.regulated_cascode_input``
:Family: Transimpedance amplifier
:Status: reference: documented and checked against an independent solve; no class implements it yet
:Implemented by: none (a reference entry)

A common-gate input whose gate a local booster M_B drives from the input node: the input resistance falls by 1 + g_mB R_B for the same M1, so a small M1 isolates a large photodiode capacitance. The booster's own node makes the input section second order; its Q is set by the booster's time constant.

Schematic
---------

.. image:: svg/tia.regulated_cascode_input.svg
   :alt: Regulated-cascode (RGC) TIA input, its schematic

Small-signal model
------------------

Nodes: the input S (C_S to ground), M1's gate G (R_B and C_G to ground, M_B's drain), the output D (R_D and C_D). M1 as g_m1 (v_G - v_S) - eta_b g_m1 v_S from D to S, M_B as g_mB v_S from G to ground, r_o infinite. With v_G = -A_B(s) v_S, A_B(s) = g_mB R_B / (1 + s R_B C_G), the source node sees G_eff = g_m1 (1 + eta_b + A_B(s)) and Z_T = R_D G_eff / ((G_eff + s C_S)(1 + s R_D C_D)). The devices' bridging capacitances (C_gs1 and C_gd,B between S and G, C_gd1 between G and D) are lumped into C_S and C_G by their low-frequency Miller factors.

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
   * - :math:`R_{in}`
     - ``R_in``
     - ohm
     - the input resistance at DC the response needs (the input pole on C_S)
   * - :math:`Q`
     - ``Q``
     - 1
     - the input section's quality factor (1 / sqrt(2) for a maximally flat input section)
   * - :math:`C_S`
     - ``C_S``
     - F
     - the loading at the input: the input node's whole capacitance, the photodiode's and the devices' own (not drawn: C_PD is)
   * - :math:`C_G`
     - ``C_G``
     - F
     - the booster node's whole capacitance (not drawn)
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
   * - :math:`g_{m1}`
     - ``g_m1``
     - S
     - M1's transconductance
   * - :math:`g_{mB}`
     - ``g_mB``
     - S
     - the booster's transconductance
   * - :math:`R_B`
     - ``R_B``
     - ohm
     - the booster's load resistor
   * - :math:`A_B`
     - ``A_B``
     - V/V
     - the booster's DC gain g_mB R_B (not drawn)
   * - :math:`R_D`
     - ``R_D``
     - ohm
     - M1's load resistor
   * - :math:`I_{D1}`
     - ``I_D1``
     - A
     - M1's bias current, the bias source's
   * - :math:`I_{DB}`
     - ``I_DB``
     - A
     - the booster's current, through R_B (not drawn)
   * - :math:`V^{*}_B`
     - ``V_ovB``
     - V
     - the input bias device's V\* (not drawn)
   * - :math:`g_{mI}`
     - ``g_mI``
     - S
     - the input bias device's transconductance, 2 I_D1 / V\*_B (not drawn)
   * - :math:`C_D`
     - ``C_D``
     - F
     - the output node's whole capacitance (not drawn: C_L is)
   * - :math:`C_{PD}`
     - ``C_PD``
     - F
     - the photodiode's share of C_S, with its pad (C_S less the devices' share)

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`\tau_G`
     - ``tau_G``
     - s
     - the booster node's time constant R_B C_G
   * - :math:`G_{eff}(s)`
     - ``G_eff``
     - S
     - the transconductance the input node sees
   * - :math:`Z_T(s)`
     - ``Z_T``
     - ohm
     - the transimpedance v_out / i_in
   * - :math:`\omega_n`
     - ``omega_n``
     - rad/s
     - the input section's natural frequency
   * - :math:`C_{S,dev}`
     - ``C_Sdev``
     - F
     - the devices' share of C_S at low frequency
   * - :math:`C_{G,dev}`
     - ``C_Gdev``
     - F
     - the devices' share of C_G at low frequency
   * - :math:`A_{B,dc}`
     - ``A_Bdc``
     - V/V
     - the booster gain the DC bias chain allows with every device at V\*
   * - :math:`R_{out}`
     - ``R_out``
     - ohm
     - the output resistance at DC
   * - :math:`P`
     - ``P``
     - W
     - the power from the supply
   * - :math:`S_{R_D}`
     - ``S_RD``
     - A^2/Hz
     - R_D's noise referred to the input current
   * - :math:`S_{M1}`
     - ``S_M1``
     - A^2/Hz
     - M1's channel noise referred to the input current
   * - :math:`S_{MB}`
     - ``S_MB``
     - A^2/Hz
     - the booster's channel noise referred to the input current
   * - :math:`S_{R_B}`
     - ``S_RB``
     - A^2/Hz
     - R_B's noise referred to the input current
   * - :math:`S_{I}`
     - ``S_I``
     - A^2/Hz
     - the input bias device's noise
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
     - M1, M_B
     - small-signal, at each device's V\* and channel length (one figure for M1 and M_B)
   * - :math:`\rho_{gd}`
     - ``rho_gd``
     - 1
     - C_gd / C_gg, the gate-drain (Miller) part of the gate capacitance
     - M1, M_B
     - at each device's V\*, its drain at its DC voltage
   * - :math:`\rho_{ss}`
     - ``rho_ss``
     - 1
     - C_ss / C_gg, the source's own capacitance (C_gs and its junction, gate and drain at AC ground) over the gate's
     - M1
     - at M1's V\*, its source at the input node's DC voltage
   * - :math:`\rho_{dd}`
     - ``rho_dd``
     - 1
     - C_dd / C_gg, the drain's own capacitance (its junction and C_gd, gate and source at AC ground) over the gate's: the drain-to-gate capacitance ratio
     - M1, M_B
     - at each device's V\*, its drain at its DC voltage
   * - :math:`\eta_b`
     - ``eta_b``
     - 1
     - g_mb / g_m, the body effect's share of the transconductance
     - M1
     - at M1's V\*, its source-body voltage the input node's DC voltage
   * - :math:`\gamma_n`
     - ``gamma_n``
     - 1
     - the channel noise coefficient: the drain current noise 4 k T gamma_n g_m
     - M1, M_B, the bias device
     - the white drain-current noise in saturation at each device's V\*
   * - :math:`V^{*}`
     - ``v_star``
     - V
     - 2 I_D / g_m, the inverse of the current efficiency (the overdrive of a square-law device)
     - M1, M_B
     - M1's and M_B's bias, 2 I_D / g_m
   * - :math:`V_{TH}`
     - ``v_th``
     - V
     - the threshold voltage
     - M1, M_B
     - M1's and M_B's threshold at their source-body voltages
   * - :math:`V_{DD}`
     - ``v_dd``
     - V
     - the supply the topology runs from
     -  
     - the TIA's supply

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`A_B` (``A_B``): the booster's gain: larger divides the input resistance further for a smaller M1, but the DC bias chain caps it (A_B,dc) and the booster's node must be faster to hold Q
- :math:`V^{*}` (``v_star``): sets both devices' currents for their g_m and, through the DC chain, the booster gain the supply allows
- :math:`V^{*}_B` (``V_ovB``): the input bias device's V\*: larger lowers its noise but takes the input node's headroom

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   R_D = R_T

the DC transimpedance is R_D, as in the common gate (``r_d_from_response``).

.. math::

   g_{m1} = \frac{1}{R_{in} \left(1 + \eta_b + A_B\right)}

M1 from the input resistance and the booster's gain (``g_m1_from_response``).

.. math::

   \tau_G = \operatorname{root}_{+}\left[Q^{2} {g_{m1}}^{2} \left(1 + \eta_b\right)^{2} x^{2} + \left(2 Q^{2} \left(1 + \eta_b\right) - \left(1 + \eta_b + A_B\right)\right) g_{m1} C_S x + Q^{2} {C_S}^{2}\right]

the booster node's time constant giving the input section its Q: Q^2 (C_S + g_m1 (1 + eta_b) tau)^2 = g_m1 (1 + eta_b + A_B) C_S tau, its smaller root (the faster booster, the higher natural frequency) (``tau_from_response``).

.. math::

   R_B = \frac{\tau_G}{C_G}

R_B from the booster node's time constant (``r_b_from_response``).

.. math::

   g_{mB} = \frac{A_B}{R_B}

the booster's g_m for its gain (``g_mb_from_response``).

.. math::

   g_{mI} = \frac{2 I_{D1}}{V^{*}_B}

the input bias device's transconductance (``bias_device_g_m``).

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   G_{eff}(s) = g_{m1} \left(1 + \eta_b + \frac{g_{mB} R_B}{1 + s R_B C_G}\right)

the transconductance the input node sees, the booster's gain rolling off with its node (``g_eff``).

.. math::

   Z_T(s) = \frac{R_D G_{eff}(s)}{\left(G_{eff}(s) + s C_S\right) \left(1 + s R_D C_D\right)}

the transimpedance of the lumped model (``transimpedance``).

.. math::

   R_T = R_D

the DC transimpedance, exact for the device-level circuit (``transimpedance_dc``).

.. math::

   R_{in} = \frac{1}{g_{m1} \left(1 + \eta_b + g_{mB} R_B\right)}

the input resistance at DC, divided by 1 + eta_b + A_B; exact for the device-level circuit (r_o infinite) (``input_resistance``).

.. math::

   \omega_n = \sqrt{\frac{g_{m1} \left(1 + \eta_b + g_{mB} R_B\right)}{C_S R_B C_G}}

the input section's natural frequency (``natural_frequency``).

.. math::

   Q = \frac{\sqrt{g_{m1} \left(1 + \eta_b + g_{mB} R_B\right) C_S R_B C_G}}{C_S + g_{m1} \left(1 + \eta_b\right) R_B C_G}

the input section's Q (``quality_factor``).

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C_D = C_L + \frac{\rho_{dd} g_{m1}}{\omega_T}

the output node's capacitance, M1's C_gd counted to ground (``output_node``).

.. math::

   C_{S,dev} = \frac{\left(\rho_{ss} + \left(1 - \rho_{gd}\right) A_B\right) g_{m1}}{\omega_T} + \frac{\left(1 + \rho_{gd} A_B\right) g_{mB}}{\omega_T}

the devices' share of C_S: M1's C_ss with its C_gs multiplied by A_B (its gate moves against its source), the booster's C_gs and its C_gd multiplied by 1 + A_B (Miller) (``input_node_devices``).

*Low-frequency Miller factors: the gain G/S is A_B at DC.*

.. math::

   C_{PD} = C_S - C_{S,dev}

what of C_S is left for the photodiode and its pad (``photodiode_share``).

.. math::

   C_{G,dev} = \frac{\left(1 - \rho_{gd}\right) \left(1 + \frac{1}{A_B}\right) g_{m1}}{\omega_T} + \frac{\rho_{gd} \left(1 + \frac{R_D g_{m1} \left(1 + \eta_b + A_B\right)}{A_B}\right) g_{m1}}{\omega_T} + \frac{\left(\rho_{dd} - \rho_{gd} + \rho_{gd} \left(1 + \frac{1}{A_B}\right)\right) g_{mB}}{\omega_T}

the devices' share of C_G: M1's C_gs by 1 + 1 / A_B, its C_gd by the gain from G to the output, R_T / (A_B R_in), the booster's drain junction and its C_gd by 1 + 1 / A_B (``gate_node_devices``).

*Low-frequency Miller factors. M1's C_gd is the largest term: G and the output move in phase opposition by g_m1 R_D (1 + eta_b + A_B) / A_B.*

.. math::

   R_{out} = R_D

the output resistance at DC (r_o infinite) (``output_resistance``).

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   S_{R_D} = \frac{4 k_B T}{R_D} \left|1 + \frac{s C_S}{G_{eff}(s)}\right|^{2}

R_D's noise at the input (``noise_load``).

.. math::

   S_{M1} = 4 k_B T \gamma_n g_{m1} \left|\frac{s C_S}{G_{eff}(s)}\right|^{2}

M1's channel noise, divided by G_eff in place of the common gate's g_m (``noise_m1``).

.. math::

   S_{MB} = 4 k_B T \gamma_n g_{mB} \left|\frac{s C_S g_{m1} R_B}{\left(1 + s R_B C_G\right) G_{eff}(s)}\right|^{2}

the booster's channel noise moves M1's gate: about 4 k T gamma_n (w C_S)^2 / g_mB for a large A_B (``noise_booster``).

.. math::

   S_{R_B} = \frac{4 k_B T}{R_B} \left|\frac{s C_S g_{m1} R_B}{\left(1 + s R_B C_G\right) G_{eff}(s)}\right|^{2}

R_B's noise, on the same path as the booster's (``noise_booster_load``).

.. math::

   S_{I} = 4 k_B T \gamma_n g_{mI}

the input bias device's noise, in parallel with the input (``noise_bias``).

.. math::

   S_{in} = S_{R_D} + S_{M1} + S_{MB} + S_{R_B} + S_{I}

the sources are independent (``noise_total``).

Power and bias
~~~~~~~~~~~~~~

.. math::

   I_{D1} = \frac{g_{m1} V^{*}}{2}

M1's current (``bias_m1``).

.. math::

   I_{DB} = \frac{g_{mB} V^{*}}{2}

the booster's current (``bias_booster``).

.. math::

   P = \left(I_{D1} + I_{DB}\right) V_{DD}

both branches from the supply (``power``).

Large-signal law
~~~~~~~~~~~~~~~~

.. math::

   A_{B,dc} = \frac{2 \left(V_{DD} - 2 V_{TH} - 2 V^{*}\right)}{V^{*}}

the booster gain the DC chain allows with both devices at V\*: its gate on the input node, V_S = V_TH + V\*, M1's gate V_S + V_TH + V\*, so the booster drops V_DD - 2 V_TH - 2 V\* on R_B at I_DB = g_mB V\* / 2 (``booster_gain_dc``).

*Square-law devices; another A_B moves the devices off that V\*.*

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   4 Q^{2} \left(1 + \eta_b\right) > 1 + \eta_b + A_B

the Q asked for is above the most any booster node gives at this gain, sqrt((1 + eta_b + A_B) / (4 (1 + eta_b))): no tau_G is real (``q_out_of_reach``).

.. math::

   C_{S,dev} \geq C_S

the devices' own share of the input node already fills the C_S the response allows: nothing is left for the photodiode (``devices_exceed_input_node``).

.. math::

   C_{G,dev} \geq C_G

the devices' own share of the booster node (M1's gate with its Miller-multiplied C_gd, the booster's drain) already fills the C_G the design took: no R_B gives the booster node that time constant (``devices_exceed_gate_node``).

.. math::

   V_{DD} - I_{D1} R_D < V_{TH} + 2 V^{*}

the drop on R_D brings M1's drain below its gate less V_TH (V_S + V\*): M1 leaves saturation (``no_headroom``).

Approximations and conventions
------------------------------

- r_o infinite throughout.
- The closed forms are the lumped model: every capacitance to ground at its node, the bridging ones by their low-frequency Miller factors (C_Sdev, C_Gdev). Against the device-level solve the lumped model's -3 dB bandwidth reads 3.5 to 10.3 % high at the three design points of the tests (asserted within 12 %), the more so the larger the devices' share of C_S (15, 29 and 49 % at the 3.5, 6.2 and 10.3 % points; their share of C_G, 67, 86 and 62 %, does not order them): near the band edge the bridging capacitances at the input node load it by other than their DC Miller factors. C_Sdev and C_Gdev themselves are exact at low frequency, checked against the device-level solve's capacitor currents.
- The design takes C_S and C_G as given, the devices' shares in them; C_Sdev and C_Gdev give those shares from the designed devices, so a design is checked (or iterated) rather than solved in one pass.
- One omega_T and rho figures for M1 and M_B (both read at one V\*).
- The input section has a zero at -G_eff(0) / (g_m1 (1 + eta_b) tau_G) besides its two poles: Q alone does not fix its peaking.

Sources
-------

- S. M. Park and H.-J. Yoo, "1.25-Gb/s Regulated Cascode CMOS Transimpedance Amplifier for Gigabit Ethernet Applications", IEEE J. Solid-State Circuits, vol. 39, no. 1, 2004, section II, Eq. (1): the input resistance divided by one plus the local feedback's gain; Eq. (5): the noise, its high-frequency term divided by the booster's g_m (library: ``ecen721_2004_rgc_tia_park_jssc``)
- S. Palermo, "Transimpedance Amplifiers (TIAs)", ECEN 689 High-Speed Links Circuits and Systems, lecture 5, Texas A&M University, the common-gate and regulated-cascode input stages (library: ``palermo_l5_689``)
- S. Palermo, "Transimpedance Amplifiers", ECEN 721 Optical Interconnects Circuits and Systems, lecture 5, Texas A&M University, the common-gate TIA's input resistance, bandwidth and noise (library: ``ecen721_lecture5_ee721_tias``)
- B. Razavi, "The Design of a Transimpedance Amplifier", IEEE Solid-State Circuits Magazine (The Analog Mind), 2023, the TIA's noise-bandwidth trade and its input stage (library: ``razavi2023_sscm_tia``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
