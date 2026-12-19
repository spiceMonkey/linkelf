Source follower
===============

:Key: ``amplifier.source_follower``
:Family: Amplifier stage
:Status: reference: documented and checked against an independent solve; no class implements it yet
:Implemented by: none (a reference entry)

A level shifter and buffer: the output follows the gate at a gain just below 1 (the body effect and r_o take it down), with an output resistance about 1 / g_m and an input capacitance mostly bootstrapped away. Used to drive a heavy load or to shift a TIA's level.

Schematic
---------

.. image:: svg/amplifier.source_follower.svg
   :alt: Source follower, its schematic

Small-signal model
------------------

M1 with its drain at AC ground and its gate driven by an ideal source: the channel g_m (v_g - v_s) - eta_b g_m v_s - g_ds v_s into the source node, C_gs between gate and source, C_gd from the gate to the AC-ground drain, C_sb and C_L at the source. H = (g_m + s C_gs) / (g_m (1 + eta_b) + g_ds + s (C_L + C_ss)), C_ss = C_gs + C_sb = rho_ss C_gg. The bias source ideal, with its device's channel noise.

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
   * - :math:`f_p`
     - ``f_p``
     - Hz
     - the output pole
   * - :math:`C_L`
     - ``C_L``
     - F
     - the loading: the output node's capacitance without M1's own source (what it drives, the bias device's drain)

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
   * - :math:`I_D`
     - ``I_D``
     - A
     - the bias current
   * - :math:`V^{*}_B`
     - ``V_ovB``
     - V
     - the bias device's V\* (not drawn)
   * - :math:`g_{mB}`
     - ``g_mB``
     - S
     - the bias device's transconductance, 2 I_D / V\*_B (not drawn)

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`A_v`
     - ``A_v``
     - V/V
     - the DC gain
   * - :math:`H(s)`
     - ``H``
     - V/V
     - the voltage gain v_out / v_in
   * - :math:`R_{out}`
     - ``R_out``
     - ohm
     - the output resistance at DC
   * - :math:`C_{in}`
     - ``C_in``
     - F
     - the input capacitance at low frequency
   * - :math:`P`
     - ``P``
     - W
     - the power from the supply
   * - :math:`SR`
     - ``SR``
     - V/s
     - the falling slew rate, the bias current on the output node
   * - :math:`V_{range}`
     - ``V_range``
     - V
     - the output's DC range with both devices in saturation
   * - :math:`S_{M1}`
     - ``S_M1``
     - V^2/Hz
     - M1's channel noise referred to the input
   * - :math:`S_B`
     - ``S_B``
     - V^2/Hz
     - the bias device's channel noise referred to the input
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
     - M1
     - small-signal, at M1's V\* and channel length
   * - :math:`\rho_{gd}`
     - ``rho_gd``
     - 1
     - C_gd / C_gg, the gate-drain (Miller) part of the gate capacitance
     - M1
     - at M1's V\*, its drain at the supply
   * - :math:`\rho_{ss}`
     - ``rho_ss``
     - 1
     - C_ss / C_gg, the source's own capacitance (C_gs and its junction, gate and drain at AC ground) over the gate's
     - M1
     - at M1's V\*, its source at the output's DC voltage
   * - :math:`\eta_b`
     - ``eta_b``
     - 1
     - g_mb / g_m, the body effect's share of the transconductance
     - M1
     - at M1's V\*, its source-body voltage the output's DC voltage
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
     - the stage's supply

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`V^{*}` (``v_star``): sets I_D for the g_m the pole fixed: smaller for less power, larger for more slew rate per g_m
- :math:`V^{*}_B` (``V_ovB``): the bias device's V\*: larger lowers its noise but shrinks the output's range

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   g_m = \frac{2 \pi f_p C_L}{1 + \eta_b + \frac{1}{A_{v0}} - \frac{2 \pi f_p \rho_{ss}}{\omega_T}}

g_m from the output pole on C_L and M1's own source: g_m (1 + eta_b + 1 / A_v0) = w_p (C_L + rho_ss g_m / w_T) (``g_m_from_response``).

.. math::

   g_{mB} = \frac{2 I_D}{V^{*}_B}

the bias device's transconductance at its V\* (``bias_device_g_m``).

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   A_v = \frac{1}{1 + \eta_b + \frac{1}{A_{v0}}}

the DC gain: the body effect and r_o hold it below 1 (``dc_gain``).

.. math::

   H(s) = \frac{g_m + \frac{s \left(1 - \rho_{gd}\right) g_m}{\omega_T}}{g_m \left(1 + \eta_b + \frac{1}{A_{v0}}\right) + s \left(C_L + \frac{\rho_{ss} g_m}{\omega_T}\right)}

the voltage gain, exact for an ideal source at the gate: a zero at -g_m / C_gs (C_gs feeds the input forward) and the output pole (``transfer``).

.. math::

   f_p = \frac{g_m \left(1 + \eta_b + \frac{1}{A_{v0}}\right)}{2 \pi \left(C_L + \frac{\rho_{ss} g_m}{\omega_T}\right)}

the output pole (``pole``).

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   R_{out} = \frac{1}{g_m \left(1 + \eta_b + \frac{1}{A_{v0}}\right)}

the output resistance at DC (``output_resistance``).

.. math::

   C_{in} = \frac{\rho_{gd} g_m}{\omega_T} + \frac{\left(1 - \rho_{gd}\right) g_m \left(1 - A_v\right)}{\omega_T}

the load on the driver at low frequency: C_gd whole, C_gs bootstrapped by the following (``input_capacitance``).

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   S_{M1} = \frac{4 k_B T \gamma_n g_m}{\left|g_m + \frac{s \left(1 - \rho_{gd}\right) g_m}{\omega_T}\right|^{2}}

M1's channel noise at the input: 4 k T gamma_n / g_m, falling where C_gs feeds the input forward (``noise_m1``).

.. math::

   S_B = \frac{4 k_B T \gamma_n g_{mB}}{\left|g_m + \frac{s \left(1 - \rho_{gd}\right) g_m}{\omega_T}\right|^{2}}

the bias device's noise at the input: it adds at the source node as M1's does (``noise_bias``).

.. math::

   S_{in} = S_{M1} + S_B

the sources are independent (``noise_total``).

Power and bias
~~~~~~~~~~~~~~

.. math::

   I_D = \frac{g_m V^{*}}{2}

M1's current at its V\* (``bias_current``).

.. math::

   P = I_D V_{DD}

the bias current from the supply (``power``).

Large-signal law
~~~~~~~~~~~~~~~~

.. math::

   SR = \frac{I_D}{C_L + \frac{\rho_{ss} g_m}{\omega_T}}

a falling input cuts M1 off: the bias current alone discharges the output node (``slew_rate``).

.. math::

   V_{range} = V_{DD} - V^{*} - V^{*}_B

the output's DC range: above V\*_B (the bias device saturated), below V_DD - V\* (M1 saturated, its drain at V_DD) (``output_range``).

*Square-law saturation edges.*

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   \frac{2 \pi f_p \rho_{ss}}{\omega_T} \geq 1 + \eta_b + \frac{1}{A_{v0}}

the pole at or past f_T (1 + eta_b + 1 / A_v0) / rho_ss: M1's own source capacitance alone sets a lower pole (``pole_past_f_t``).

Approximations and conventions
------------------------------

- An ideal source at the gate; a driver's own resistance R_s adds a second pole with C_gd and C_gs (and, for a large R_s and C_L, the follower's familiar inductive output and peaking).
- The bias source ideal (no output conductance), its drain capacitance in C_L.
- Square-law saturation edges in the output range; the slew rate takes M1 fully off.

Sources
-------

- B. Razavi, "The Design of a Transimpedance Amplifier", IEEE Solid-State Circuits Magazine (The Analog Mind), 2023, the follower and cascode stages around a TIA (library: ``razavi2023_sscm_tia``)
- S. M. Park and H.-J. Yoo, "1.25-Gb/s Regulated Cascode CMOS Transimpedance Amplifier for Gigabit Ethernet Applications", IEEE J. Solid-State Circuits, vol. 39, no. 1, 2004, section III: the common-drain (follower) stages after the RGC input, their low-frequency gains (library: ``ecen721_2004_rgc_tia_park_jssc``)
- Equalization circuits' compact models built from the last stage backwards, UC Berkeley technical report UCB/EECS-2016-178, chapter 4: a stage's g_m from its gain, its pole and its self-loading (library: ``ucb_eecs_2016_178``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
