Shunt inductive peaking
=======================

:Key: ``peaking.shunt_inductive``
:Family: Peaking network
:Status: reference: documented and checked against an independent solve; no class implements it yet
:Implemented by: none (a reference entry)

An inductor in series with a stage's load resistor: its rising impedance makes up for the falling impedance of the output node's capacitance, so the bandwidth for the same R and C grows by x(m), m = R^2 C / L, at the price of peaking for a small m. m = 1 + sqrt(2) gives a maximally flat amplitude (x = 1.72), m about 3.1 the flattest group delay.

Schematic
---------

.. image:: svg/peaking.shunt_inductive.svg
   :alt: Shunt inductive peaking, its schematic

Small-signal model
------------------

The transconductor as g_m v_in from the output to ground with its own C_dd at the output (C_gd of it feeding the input forward), r_o infinite; the load Z = (R + s L) \|\| 1 / (s C), C = C_L + C_dd. The gain is -(g_m - s C_gd) Z.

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
     - the -3 dB bandwidth of the output node's impedance
   * - :math:`m`
     - ``m``
     - 1
     - the response's shape, R^2 C / L: 1 + sqrt(2) maximally flat amplitude, about 3.1 flattest delay
   * - :math:`C_L`
     - ``C_L``
     - F
     - the loading: the output node's capacitance without the transconductor's own drain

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
     - the branch's whole resistance: the resistor and the inductor's loss R_s
   * - :math:`L`
     - ``L``
     - H
     - the peaking inductor
   * - :math:`R_{drawn}`
     - ``R_drawn``
     - ohm
     - the resistor itself, R less the inductor's loss (not drawn: R stands for both)
   * - :math:`I_D`
     - ``I_D``
     - A
     - the transconductor's current (not drawn)
   * - :math:`C`
     - ``C``
     - F
     - the output node's whole capacitance (not drawn: C_L is, the drain with the device)

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`x(m)`
     - ``x_m``
     - 1
     - the bandwidth over the RC bandwidth 1 / (2 pi R C)
   * - :math:`R_s`
     - ``R_s``
     - ohm
     - the inductor's series loss at the band edge
   * - :math:`C_{gd}`
     - ``C_gd``
     - F
     - the transconductor's gate-drain capacitance, part of C
   * - :math:`Z(s)`
     - ``Z``
     - ohm
     - the output node's impedance
   * - :math:`H(s)`
     - ``H``
     - V/V
     - the voltage gain
   * - :math:`\tau_{g}(0)`
     - ``tau_g0``
     - s
     - the group delay at DC
   * - :math:`m_{flat}`
     - ``m_flat``
     - 1
     - the m of a maximally flat amplitude
   * - :math:`m_{delay}`
     - ``m_delay``
     - 1
     - the m of a maximally flat group delay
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
     - the branch resistance's noise (the resistor and the inductor's loss) referred to the input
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
     - at the transconductor's V\*, its drain at the output's DC voltage
   * - :math:`\rho_{gd}`
     - ``rho_gd``
     - 1
     - C_gd / C_gg, the gate-drain (Miller) part of the gate capacitance
     - M1
     - at the transconductor's V\*, its drain at the output's DC voltage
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
   * - :math:`Q_{ind}`
     - ``q_ind``
     - 1
     - an on-chip inductor's quality factor omega L / R_s: its series loss resistance R_s at that frequency
     - L
     - the peaking inductor as drawn, read at f_3dB
   * - :math:`V_{DD}`
     - ``v_dd``
     - V
     - the supply the topology runs from
     -  
     - the stage's supply

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`m` (``m``): smaller extends the bandwidth further, to 1.85 at m = sqrt(2) with 1.5 dB of peaking; 1 + sqrt(2) is the widest flat amplitude (1.72), about 3.1 the flattest delay (1.57); larger tends to the plain RC stage
- :math:`V^{*}` (``v_star``): sets I_D for the g_m the gain fixed

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   x(m) = \sqrt{\frac{m^{2}}{2} \left(\sqrt{\left(1 - \frac{2}{m} - \frac{2}{m^{2}}\right)^{2} + \frac{4}{m^{2}}} - \left(1 - \frac{2}{m} - \frac{2}{m^{2}}\right)\right)}

the bandwidth extension: the positive root x^2 of (1 + x^2 / m^2) / ((1 - x^2 / m)^2 + x^2) = 1 / 2, x = w R C (``extension``).

.. math::

   R = \frac{x(m) - \frac{2 \pi f_{3dB} \rho_{dd} A_0}{\omega_T}}{2 \pi f_{3dB} C_L}

R from the bandwidth on C_L and the transconductor's own drain: w R (C_L + rho_dd g_m / w_T) = x(m) with g_m = A0 / R (``r_from_response``).

.. math::

   g_m = \frac{A_0}{R}

the transconductor from the gain (``g_m_from_response``).

.. math::

   L = \frac{R^{2} C}{m}

L from the shape (``inductor_from_response``).

.. math::

   R_{drawn} = R - R_s

the resistor, the inductor's loss taken out of R (``resistor_to_draw``).

.. math::

   m_{flat} = 1 + \sqrt{2}

\|Z / R\|^2's x^2 term is 1 / m^2 - 1 + 2 / m: zero at m = 1 + sqrt(2) (``flat_amplitude``).

.. math::

   m_{delay} = \frac{1}{\operatorname{root}_{+}\left[1 x^{3} + 0 x^{2} + 3 x + \left(-1\right)\right]}

the group delay's w^2 term is a^3 + 3 a - 1 (a = 1 / m, in units of R C): zero at m = 3.10 (``flat_delay``).

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   m = \frac{R^{2} C}{L}

the shape of a circuit (``shape``).

.. math::

   Z(s) = \frac{R + s L}{1 + s R C + s^{2} L C}

the output node's impedance (``impedance``).

.. math::

   H(s) = -\left(g_m - s C_{gd}\right) Z(s)

the voltage gain, C_gd's feed-forward zero included (``gain``).

.. math::

   A_0 = g_m R

the DC gain (``dc_gain``).

.. math::

   f_{3dB} = \frac{x(m)}{2 \pi R C}

Z's -3 dB bandwidth (``bandwidth``).

*Z's: the gain's own is a little higher, C_gd's zero lifting it.*

.. math::

   \tau_{g}(0) = R C \left(1 - \frac{1}{m}\right)

the group delay at DC: R C less L / R (``group_delay``).

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C = C_L + \frac{\rho_{dd} g_m}{\omega_T}

the output node's whole capacitance (``node_capacitance``).

.. math::

   C_{gd} = \frac{\rho_{gd} g_m}{\omega_T}

the part of C that feeds the input forward (``bridging``).

.. math::

   R_s = \frac{2 \pi f_{3dB} L}{Q_{ind}}

the inductor's loss at the band edge, in the branch (``inductor_loss``).

*Held constant at its band-edge value; a spiral's loss rises with frequency (skin and proximity).*

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   S_{M1} = \frac{4 k_B T \gamma_n g_m}{\left|g_m - s C_{gd}\right|^{2}}

the transconductor's noise at the input (``noise_m1``).

.. math::

   S_R = \frac{4 k_B T R}{\left|g_m - s C_{gd}\right|^{2} \left|R + s L\right|^{2}}

the branch's resistance at the input: its voltage noise divided by the gain through the branch (``noise_r``).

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

   \frac{2 \pi f_{3dB} \rho_{dd} A_0}{\omega_T} \geq x(m)

the gain-bandwidth A0 f_3dB at or past x(m) f_T / rho_dd: the transconductor's own drain alone sets a lower bandwidth (``gain_bandwidth_past_f_t``).

.. math::

   Q_{ind} \leq \frac{x(m)}{m}

the inductor's loss at the band edge, R x(m) / (m Q), takes all of R: no resistor is left to draw (``inductor_too_lossy``).

Approximations and conventions
------------------------------

- The transconductor's r_o infinite; an ideal source at its gate.
- The inductor's loss a constant resistance at its band-edge value; its own capacitance (its self-resonance) left out: Mohan et al. and Shekhar et al. treat it, and a bridging capacitor across L is a topology of its own.
- f_3dB is the output node's impedance's; the gain's bandwidth is a little higher by C_gd's feed-forward zero at g_m / C_gd.

Sources
-------

- S. S. Mohan, M. del Mar Hershenson, S. P. Boyd and T. H. Lee, "Bandwidth Extension in CMOS with Optimized On-Chip Inductors", IEEE J. Solid-State Circuits, vol. 35, no. 3, 2000, section II: shunt peaking's m = R^2 C / L, its maximally flat amplitude, its best group delay and its bandwidth extension; the spiral's series resistance (library: ``ecen721_2000_tia_bw_ext_inductors_mohan_jssc``)
- S. Shekhar, J. S. Walling and D. J. Allstot, "Bandwidth Extension Techniques for CMOS Amplifiers", IEEE J. Solid-State Circuits, vol. 41, no. 11, 2006, sections II and III: shunt peaking's bandwidth extension (1.84 at most, with 1.5 dB of peaking; 1.72 maximally flat) and series peaking, which splits the drain's capacitance from the load's (Table I) (library: ``ecen721_2006_passive_bw_extension_techniques_shekhar_jssc``)
- Equalization circuits' compact models built from the last stage backwards, UC Berkeley technical report UCB/EECS-2016-178, chapter 4: a stage's g_m from its gain, its bandwidth and its self-loading (library: ``ucb_eecs_2016_178``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
