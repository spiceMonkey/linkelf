Series inductive peaking
========================

:Key: ``peaking.series_inductive``
:Family: Peaking network
:Status: reference: documented and checked against an independent solve; no class implements it yet
:Implemented by: none (a reference entry)

An inductor in series between a stage's drain node (its load resistor R and the drain's own capacitance C_1) and the load's capacitance C_2: it splits the node's capacitance so each charges in turn. Designed maximally flat (L = R^2 C^2 / (2 C_2)), the bandwidth extension grows with the drain's share k = C_1 / C, to 2 at k = 1 / 4 (a third-order Butterworth).

Schematic
---------

.. image:: svg/peaking.series_inductive.svg
   :alt: Series inductive peaking, its schematic

Small-signal model
------------------

The transconductor as g_m v_in from the drain node to ground with its own C_dd there (C_gd of it feeding the input forward), r_o infinite; R and C_1 at the drain node, L from it to the output, C_2 at the output. The transimpedance to the output is R / (1 + a_1 s + a_2 s^2 + a_3 s^3), a_1 = R C, a_2 = L C_2, a_3 = R L C_1 C_2.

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
     - the DC gain's magnitude
   * - :math:`f_{3dB}`
     - ``f_3dB``
     - Hz
     - the -3 dB bandwidth to the output
   * - :math:`C_1`
     - ``C_1``
     - F
     - the loading at the drain node: its whole capacitance, the transconductor's own drain and the pad
   * - :math:`C_2`
     - ``C_2``
     - F
     - the loading at the output: the load's capacitance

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
     - the transconductor's g_m
   * - :math:`R`
     - ``R``
     - ohm
     - the load resistor at the drain node
   * - :math:`L`
     - ``L``
     - H
     - the series inductor
   * - :math:`I_D`
     - ``I_D``
     - A
     - the transconductor's current (not drawn)

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`k`
     - ``k``
     - 1
     - the drain node's share of the capacitance, C_1 / (C_1 + C_2)
   * - :math:`x(k)`
     - ``x_k``
     - 1
     - the maximally flat design's bandwidth over 1 / (2 pi R (C_1 + C_2))
   * - :math:`a_1`
     - ``a_1``
     - s
     - the denominator's first coefficient
   * - :math:`a_2`
     - ``a_2``
     - s^2
     - the denominator's second coefficient
   * - :math:`a_3`
     - ``a_3``
     - s^3
     - the denominator's third coefficient
   * - :math:`Z(s)`
     - ``Z``
     - ohm
     - the transimpedance from the drain current to the output
   * - :math:`C_{dev}`
     - ``C_dev``
     - F
     - the transconductor's own drain capacitance, part of C_1
   * - :math:`C_{1,ext}`
     - ``C_1ext``
     - F
     - what of C_1 is left for the pad and the wiring
   * - :math:`C_{gd}`
     - ``C_gd``
     - F
     - the transconductor's gate-drain capacitance, part of C_dev
   * - :math:`P`
     - ``P``
     - W
     - the power from the supply
   * - :math:`S_{M1}`
     - ``S_M1``
     - V^2/Hz
     - the transconductor's channel noise referred to the input
   * - :math:`S_R`
     - ``S_R``
     - V^2/Hz
     - R's noise referred to the input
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
     - small-signal, at the transconductor's V\* and channel length
   * - :math:`\rho_{dd}`
     - ``rho_dd``
     - 1
     - C_dd / C_gg, the drain's own capacitance (its junction and C_gd, gate and source at AC ground) over the gate's: the drain-to-gate capacitance ratio
     - M1
     - at the transconductor's V\*, its drain at the drain node's DC voltage
   * - :math:`\rho_{gd}`
     - ``rho_gd``
     - 1
     - C_gd / C_gg, the gate-drain (Miller) part of the gate capacitance
     - M1
     - at the transconductor's V\*, its drain at the drain node's DC voltage
   * - :math:`\gamma_n`
     - ``gamma_n``
     - 1
     - the channel noise coefficient: the drain current noise 4 k T gamma_n g_m
     - M1
     - the white drain-current noise in saturation at the transconductor's V\*
   * - :math:`V^{*}`
     - ``v_star``
     - V
     - 2 I_D / g_m, the inverse of the current efficiency (the overdrive of a square-law device)
     - M1
     - the transconductor's bias, 2 I_D / g_m
   * - :math:`V_{DD}`
     - ``v_dd``
     - V
     - the supply the topology runs from
     -  
     - the stage's supply

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`L` (``L``): the maximally flat choice R^2 C^2 / (2 C_2) here; a larger L trades passband peaking for more bandwidth (Shekhar et al., Table I)
- :math:`V^{*}` (``v_star``): sets I_D for the g_m the gain fixed

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   k = \frac{C_1}{C_1 + C_2}

the drain node's share of the capacitance (``share``).

.. math::

   x(k) = \sqrt{\operatorname{root}_{+}\left[\frac{k^{2}}{4} x^{3} + \left(\frac{1}{4} - k\right) x^{2} + 0 x + \left(-1\right)\right]}

the maximally flat design's -3 dB point: \|D\|^2 = 1 + (1/4 - k) x^4 + (k^2 / 4) x^6 = 2, x = w R C (``extension``).

.. math::

   R = \frac{x(k)}{2 \pi f_{3dB} \left(C_1 + C_2\right)}

R from the bandwidth (``r_from_response``).

.. math::

   L = \frac{R^{2} \left(C_1 + C_2\right)^{2}}{2 C_2}

the maximally flat L: a_2 = a_1^2 / 2 takes the w^2 term out of \|D\|^2 (``inductor_from_response``).

.. math::

   g_m = \frac{A_0}{R}

the transconductor from the gain (``g_m_from_response``).

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   a_1 = R \left(C_1 + C_2\right)

the denominator's s term (``coefficient_1``).

.. math::

   a_2 = L C_2

the denominator's s^2 term (``coefficient_2``).

.. math::

   a_3 = R L C_1 C_2

the denominator's s^3 term (``coefficient_3``).

.. math::

   Z(s) = \frac{R}{1 + a_1 s + a_2 s^{2} + a_3 s^{3}}

the drain current to the output (``transimpedance``).

.. math::

   A_0 = g_m R

the DC gain (``dc_gain``).

.. math::

   f_{3dB} = \frac{\sqrt{\operatorname{root}_{+}\left[{a_3}^{2} x^{3} + \left({a_2}^{2} - 2 a_1 a_3\right) x^{2} + \left({a_1}^{2} - 2 a_2\right) x + \left(-1\right)\right]}}{2 \pi}

the -3 dB bandwidth of any L: the first w^2 where \|D(j w)\|^2 = 2 (``bandwidth``).

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C_{dev} = \frac{\rho_{dd} g_m}{\omega_T}

the transconductor's own share of C_1 (``device_drain``).

.. math::

   C_{1,ext} = C_1 - C_{dev}

what of C_1 is left for the pad (``pad_share``).

.. math::

   C_{gd} = \frac{\rho_{gd} g_m}{\omega_T}

the part of C_dev that feeds the input forward (``bridging``).

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   S_{M1} = \frac{4 k_B T \gamma_n g_m}{\left|g_m - s C_{gd}\right|^{2}}

the transconductor's noise at the input (``noise_m1``).

.. math::

   S_R = \frac{4 k_B T}{R \left|g_m - s C_{gd}\right|^{2}}

R's current noise enters where the signal current does (``noise_r``).

.. math::

   S_{in} = S_{M1} + S_R

the sources are independent (``noise_total``).

Power and bias
~~~~~~~~~~~~~~

.. math::

   I_D = \frac{g_m V^{*}}{2}

the transconductor's current (``bias_current``).

.. math::

   P = I_D V_{DD}

the transconductor's current from the supply (``power``).

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   C_{dev} \geq C_1

the transconductor's own drain already fills the C_1 the design took: nothing is left for the pad, and the drain node is slower than the response needs (``device_exceeds_drain_node``).

Approximations and conventions
------------------------------

- The transconductor's r_o infinite; an ideal source at its gate.
- The inductor lossless and without its own capacitance; the drain node's C_1 given whole (the transconductor's own drain in it), so a design is checked by C_1,ext rather than solved with the device.
- The maximally flat design is flat for k at most 1 / 4; above, its x^4 term turns negative and the passband peaks.

Sources
-------

- S. Shekhar, J. S. Walling and D. J. Allstot, "Bandwidth Extension Techniques for CMOS Amplifiers", IEEE J. Solid-State Circuits, vol. 41, no. 11, 2006, sections II and III: shunt peaking's bandwidth extension (1.84 at most, with 1.5 dB of peaking; 1.72 maximally flat) and series peaking, which splits the drain's capacitance from the load's (Table I) (library: ``ecen721_2006_passive_bw_extension_techniques_shekhar_jssc``)
- S. S. Mohan, M. del Mar Hershenson, S. P. Boyd and T. H. Lee, "Bandwidth Extension in CMOS with Optimized On-Chip Inductors", IEEE J. Solid-State Circuits, vol. 35, no. 3, 2000, section II: shunt peaking's m = R^2 C / L, its maximally flat amplitude, its best group delay and its bandwidth extension; the spiral's series resistance (library: ``ecen721_2000_tia_bw_ext_inductors_mohan_jssc``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
