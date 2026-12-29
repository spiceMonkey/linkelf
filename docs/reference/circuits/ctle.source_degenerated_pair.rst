Source-degenerated differential pair
====================================

:Key: ``ctle.source_degenerated_pair``
:Family: CTLE
:Status: built: a class or function of the package implements it, and its equations are checked against it and against an independent solve
:Implemented by: :class:`~linkelf.core.signal.analog.ctle_circuit.SourceDegeneratedCtle`

The active CTLE: a differential pair whose sources are joined by R_S in parallel with C_S. Its zero is the degeneration's corner, its first pole that corner raised by the degeneration's loop gain, its second the output node's. Tuned per setting by R_S and C_S; g_m and R_D are shared by every setting.

**When to choose it.** The usual continuous-time equalizer: it gives gain and drives its load.

Schematic
---------

.. image:: svg/ctle.source_degenerated_pair.svg
   :alt: Source-degenerated differential pair, its schematic

Small-signal model
------------------

Each half circuit: the input device as g_m from drain to source (r_o infinite), its source node loaded by Y_S = (2 / R_S)(1 + s R_S C_S) (half the degeneration to the virtual ground), its drain by Y_L = 1 / R_D + s C_node. With v_id / 2 on the gate, H = g_m Y_S / ((g_m + Y_S) Y_L). Device level for the loading and the noise: C_gs, C_gd, C_dd and the channel noise 4 k T gamma_n g_m from drain to source; each tail a current source of g_m,t.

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
   * - :math:`f_z`
     - ``f_z``
     - Hz
     - the CTLE family's zero parameter: the response's zero lies at g f_z (IEEE 802.3 Eq. 93A-22's form)
   * - :math:`f_{p1}`
     - ``f_p1``
     - Hz
     - the first pole
   * - :math:`f_{p2}`
     - ``f_p2``
     - Hz
     - the second pole, the output node's
   * - :math:`g`
     - ``g``
     - V/V
     - the DC gain, 10^(g_DC / 20)
   * - :math:`C_L`
     - ``C_L``
     - F
     - the loading: each output node's capacitance without the pair's own devices (what it drives, its wiring)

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
     - each input device's transconductance
   * - :math:`R_S`
     - ``R_S``
     - ohm
     - the total resistance between the two sources
   * - :math:`C_S`
     - ``C_S``
     - F
     - the total capacitance between the two sources
   * - :math:`R_D`
     - ``R_D``
     - ohm
     - each side's load resistor
   * - :math:`C_{node}`
     - ``C_node``
     - F
     - each output node's whole capacitance: C_L and the devices' own drains (not drawn: C_L is, the drains with the devices)
   * - :math:`I_T`
     - ``I_T``
     - A
     - the whole tail current, I_T / 2 in each source
   * - :math:`g_{m,t}`
     - ``g_mt``
     - S
     - each tail source's transconductance (its channel noise); 0 for an ideal tail (not drawn)

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`A`
     - ``A``
     - V/V
     - the ideal peak gain g_m R_D, f_p1 / f_z
   * - :math:`B`
     - ``B``
     - 1
     - the ideal peaking 1 + g_m R_S / 2, f_p1 / (g f_z): the degeneration's loop gain plus one
   * - :math:`H(s)`
     - ``H``
     - V/V
     - the differential voltage gain v_od / v_id
   * - :math:`C_{in}`
     - ``C_in``
     - F
     - each gate's capacitance as a load on what drives it, below the zero
   * - :math:`P`
     - ``P``
     - W
     - the pair's power from its supply
   * - :math:`V_{swing}`
     - ``V_swing``
     - V
     - the differential output's limit at DC, +-I_T R_D
   * - :math:`V_{in,max}`
     - ``V_in_max``
     - V
     - the differential input at DC that steers the whole tail current into one side
   * - :math:`S_{pair}`
     - ``S_pair``
     - V^2/Hz
     - the input pair's channel noise, referred to the differential input
   * - :math:`S_{R_S}`
     - ``S_degeneration``
     - V^2/Hz
     - R_S's thermal noise, referred to the differential input
   * - :math:`S_{R_D}`
     - ``S_load``
     - V^2/Hz
     - the two R_D's thermal noise, referred to the differential input
   * - :math:`S_{tail}`
     - ``S_tail``
     - V^2/Hz
     - the two tail sources' channel noise, referred to the differential input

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
     - small-signal, at the input devices' V\* and channel length
   * - :math:`\rho_{dd}`
     - ``rho_dd``
     - 1
     - C_dd / C_gg, the drain's own capacitance (its junction and C_gd, gate and source at AC ground) over the gate's: the drain-to-gate capacitance ratio
     - M1, M2
     - at the input devices' V\* and channel length, the drain at its mid-swing voltage
   * - :math:`\rho_{gd}`
     - ``rho_gd``
     - 1
     - C_gd / C_gg, the gate-drain (Miller) part of the gate capacitance
     - M1, M2
     - at the input devices' V\* and channel length, the drain at its mid-swing voltage
   * - :math:`\gamma_n`
     - ``gamma_n``
     - 1
     - the channel noise coefficient: the drain current noise 4 k T gamma_n g_m
     - M1, M2
     - the white drain-current noise of the input devices in saturation at their V\*
   * - :math:`f_{1/f}`
     - ``f_flicker``
     - Hz
     - the 1/f corner of the drain-current noise: 4 k T gamma_n g_m (1 + f_flicker / f)
     - M1, M2
     - the input devices' 1/f corner at their bias and size
   * - :math:`V^{*}`
     - ``v_star``
     - V
     - 2 I_D / g_m, the inverse of the current efficiency (the overdrive of a square-law device)
     - M1, M2
     - the input devices' bias, 2 I_D / g_m = I_T / g_m
   * - :math:`V_{DD}`
     - ``v_dd``
     - V
     - the supply the topology runs from
     -  
     - the CTLE's supply

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`V^{*}` (``v_star``): sets I_T = g_m V\* for the g_m the response fixed: smaller for less power, larger for a wider linear range and a higher f_T
- :math:`\omega_T` (``omega_T``): the input devices' channel length and V\* choose it: a higher f_T leaves less of the output node to the devices' own drains, so a smaller g_m and less power

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   A = \frac{f_{p1}}{f_z}

the ideal peak gain g_m R_D the poles and zero ask for (``peak_gain``).

.. math::

   B = \frac{f_{p1}}{g f_z}

the ideal peaking 1 + g_m R_S / 2 (``peaking``).

.. math::

   g_m = \frac{2 \pi f_{p2} A C_L}{1 - \frac{2 \pi f_{p2} \rho_{dd} A}{\omega_T}}

g_m from the second pole on the load and the devices' own drains: g_m R_D = A with R_D = 1 / (w_p2 (C_L + rho_dd g_m / w_T)), solved for g_m (``g_m_from_response``).

*With omega_T infinite (no device capacitance) g_m = A w_p2 C_L. The class takes rho_dd = 1 (finding 1).*

| Implemented by ``SourceDegeneratedCtle.from_response``.

.. math::

   R_D = \frac{1}{2 \pi f_{p2} C_{node}}

the load resistor from the second pole (``r_d_from_response``).

| Implemented by ``SourceDegeneratedCtle.from_response``.

.. math::

   R_S = \frac{2 \left(B - 1\right)}{g_m}

the degeneration resistor from the peaking (``r_s_from_response``).

| Implemented by ``SourceDegeneratedCtle.from_response``.

.. math::

   C_S = \frac{1}{2 \pi g f_z R_S}

the degeneration capacitor puts the zero at g f_z (``c_s_from_response``).

*R_S = 0 (B = 1) has no degeneration: C_S is then 0 in the class.*

| Implemented by ``SourceDegeneratedCtle.from_response``.

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   H(s) = \frac{g_m R_D \left(1 + s R_S C_S\right)}{\left(1 + \frac{g_m R_S}{2} + s R_S C_S\right) \left(1 + s R_D C_{node}\right)}

the differential gain, exact with r_o infinite (``transfer``).

*A finite r_o adds terms of order R_D / r_o and R_S / r_o (the class's h takes it; this form does not).*

| Implemented by ``SourceDegeneratedCtle.h``.

.. math::

   g = \frac{g_m R_D}{1 + \frac{g_m R_S}{2}}

the DC gain (``dc_gain``).

| Implemented by ``SourceDegeneratedCtle.textbook``.

.. math::

   f_z = \frac{1}{2 \pi g R_S C_S}

the family's f_z: the circuit's zero 1 / (2 pi R_S C_S) is g f_z (``zero_parameter``).

| Implemented by ``SourceDegeneratedCtle.textbook``.

.. math::

   f_{p1} = \frac{1 + \frac{g_m R_S}{2}}{2 \pi R_S C_S}

the first pole: the zero raised by the degeneration's loop gain (``first_pole``).

| Implemented by ``SourceDegeneratedCtle.textbook``.

.. math::

   f_{p2} = \frac{1}{2 \pi R_D C_{node}}

the output node's pole (``second_pole``).

| Implemented by ``SourceDegeneratedCtle.textbook``.

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C_{node} = C_L + \frac{\rho_{dd} g_m}{\omega_T}

the output node's capacitance: the load and each device's own drain, C_dd = rho_dd C_gg = rho_dd g_m / w_T (``node_capacitance``).

| Implemented by ``SourceDegeneratedCtle.from_response``.

.. math::

   C_{in} = \frac{\left(1 - \rho_{gd}\right) g_m}{\omega_T \left(1 + \frac{g_m R_S}{2}\right)} + \frac{\rho_{gd} g_m \left(1 + \frac{g_m R_D}{1 + \frac{g_m R_S}{2}}\right)}{\omega_T}

each gate's load below the zero: C_gs bootstrapped by the source's following, C_gd multiplied by the gain (Miller) (``input_capacitance``).

*Below the zero only: where C_S bypasses R_S the source stops following and C_gs loads fully, and the Miller term follows \|H\|. The class takes C_in as given (finding 2).*

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   S_{pair} = \frac{8 k_B T \gamma_n}{g_m} \left(1 + \frac{f_{1/f}}{f}\right)

the two input devices' channel noise at the input: flat (each device's 4 k T gamma_n / g_m, two of them) (``noise_pair``).

| Implemented by ``linkelf.core.noise.devices.pair_noise_sources``.

.. math::

   S_{R_S} = \frac{4 k_B T R_S}{\left|1 + s R_S C_S\right|^{2}}

R_S's 4 k T / R_S at the input: R_S's own voltage noise, shorted by C_S above the zero (``noise_degeneration``).

| Implemented by ``linkelf.core.noise.devices.pair_noise_sources``.

.. math::

   S_{R_D} = \frac{8 k_B T}{R_D {g_m}^{2}} \left|1 + \frac{g_m R_S}{2 \left(1 + s R_S C_S\right)}\right|^{2}

the two R_D's 4 k T / R_D at the input, divided by the degenerated transconductance (``noise_load``).

| Implemented by ``linkelf.core.noise.devices.pair_noise_sources``.

.. math::

   S_{tail} = \frac{2 k_B T \gamma_n g_{m,t} {R_S}^{2}}{\left|1 + s R_S C_S\right|^{2}}

the two tails' channel noise at the input: their differential half through the source admittance (``noise_tail``).

*An ideal, symmetric tail (g_m,t = 0) adds none; a common-mode part is rejected by the symmetric circuit.*

| Implemented by ``linkelf.core.noise.devices.pair_noise_sources``.

Power and bias
~~~~~~~~~~~~~~

.. math::

   I_T = g_m V^{*}

the tail current from the devices' V\*: I_D = I_T / 2 = g_m V\* / 2 (``tail_current``).

| Implemented by ``SourceDegeneratedCtle.from_response``.

.. math::

   P = I_T V_{DD}

the two tail sources from the supply (``power``).

| Implemented by ``SourceDegeneratedCtle.power_w``.

Large-signal law
~~~~~~~~~~~~~~~~

.. math::

   V_{swing} = I_T R_D

the differential output's limit at DC: the whole tail in one R_D (``swing``).

| Implemented by ``SourceDegeneratedCtle.output_swing_v``.

.. math::

   V_{in,max} = \sqrt{2} V^{*} + \frac{I_T R_S}{2}

the input that steers the whole tail into one device at DC (square-law devices): the bare pair's sqrt(2) V\* and the drop of I_T / 2 across R_S (``input_range``).

*Square-law devices; where C_S bypasses R_S the high-frequency path steers fully at sqrt(2) V\* alone.*

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   f_{p1} < g f_z

the zero g f_z above the first pole: the peaking 1 + g_m R_S / 2 below 1 needs R_S below 0 (``zero_above_first_pole``).

| Refused by ``SourceDegeneratedCtle.from_response``.

.. math::

   \frac{2 \pi f_{p2} \rho_{dd} A}{\omega_T} \geq 1

the gain-bandwidth A f_p2 at or past f_T / rho_dd: the devices' own drains alone set a pole below f_p2 at that gain (``gain_bandwidth_past_f_t``).

| Refused by ``SourceDegeneratedCtle.from_response``.

Approximations and conventions
------------------------------

- r_o infinite in the closed forms; the class's transfer takes a finite r_o exactly.
- C_S, R_S total between the sources (the half circuit sees R_S / 2 and 2 C_S); the compact model in UCB/EECS-2016-178 writes the half circuit's values, its 1 + g_m R_S being 1 + g_m R_S / 2 here.
- The device capacitances other than the drains' are left out of the transfer; C_node holds the output node's.
- The noise is differential and white (with the input devices' 1/f corner); the halves are independent.

Findings
--------

Where the implementing code and this entry's derivation part, or what it leaves to a later step.

- from_response's transit-frequency form takes each device's drain capacitance as g_m / omega_T, that is rho_dd = 1. The general form has rho_dd (the self-loading ratio, gamma in UCB/EECS-2016-178 Eq. 4.3): with rho_dd below 1 the class over-estimates C_node and g_m, on the safe side. The class could take rho_dd as a device figure.
- The class takes the input capacitance c_in_f as given; this entry gives its form from the devices (C_gs bootstrapped by the degeneration, C_gd by the Miller gain), checked against a device-level solve. Deriving c_in_f in from_response would count the cascade's input loads from the devices.

Sources
-------

- S. Palermo, "RX FIR & CTLE Equalization", ECEN 689 High-Speed Links Circuits and Systems, lecture 18, Texas A&M University, 2010, slides 11 to 15: the passive RC CTLE and the source-degenerated pair (library: ``palermo_l18_689_2010``)
- K. Jung, Y. Lu and E. Alon, "Power Analysis and Optimization for High-Speed I/O Transceivers", 54th IEEE International Midwest Symposium on Circuits and Systems (MWSCAS), 2011, doi 10.1109/MWSCAS.2011.6026623, section III: the degenerated CTLE's power from V\*, its integrated thermal noise (library: ``jung_lu_alon_2011``)
- Equalization circuits' compact models built from the last stage backwards, UC Berkeley technical report UCB/EECS-2016-178, chapter 4, Eqs. 4.1 to 4.15: g_m from the gain, the pole and the self-loading ratio (library: ``ucb_eecs_2016_178``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
