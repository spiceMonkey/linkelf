Unterminated CMOS inverter driver
=================================

:Key: ``driver.cmos_inverter``
:Family: Driver
:Status: reference: documented and checked against an independent solve; no class implements it yet
:Implemented by: none (a reference entry)

A rail-to-rail inverter driving a capacitive load with no termination, as a ring modulator's junction or a short on-die line: its swing is its supply, its speed its on-resistance into the load and its own drains, its power the load's charge once per rising edge. A pre-driver's pole makes up the stated bandwidth.

Schematic
---------

.. image:: svg/driver.cmos_inverter.svg
   :alt: Unterminated CMOS inverter driver, its schematic

Small-signal model
------------------

Switch level, the n and p devices each of width W: the conducting device is R_on = (R_sw W) / W from its rail to the output, the switching figure (the mean of V/I over the edge), the output node C_L + C_d with C_d = 2 (C_d / W) W, the conducting device's drain and the off one's; one pole, f_out = 1 / (2 pi R_on (C_L + C_d)). The pre-driver is one more pole, f_pre, loaded by both gates. The on-resistance's noise is 4 k T / R_on, its integral k T / (C_L + C_d) whatever R_on (a held rail is a triode channel, whose resistance the switching figure overstates; the integral does not read it).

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
   * - :math:`B`
     - ``B``
     - Hz
     - the driver's -3 dB bandwidth, pre-driver and output together
   * - :math:`C_L`
     - ``C_L``
     - F
     - the loading: the load capacitance at the output (a ring's junction and the pad)
   * - :math:`f_b`
     - ``f_b``
     - Hz
     - the bit rate (its power)

The circuit
~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`W`
     - ``W``
     - m
     - each output device's width, the n and the p alike
   * - :math:`R_{on}`
     - ``R_on``
     - ohm
     - the conducting device's on-resistance
   * - :math:`C_d`
     - ``C_d``
     - F
     - the output devices' own drain capacitance at the output, both drains
   * - :math:`f_{pre}`
     - ``f_pre``
     - Hz
     - the pre-driver's pole

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`f_{out}`
     - ``f_out``
     - Hz
     - the output node's pole, chosen above B
   * - :math:`\tau_d`
     - ``tau_d``
     - s
     - the device's own time constant (R_on W)(C_d / W): the output node alone, no load, is 2 tau_d
   * - :math:`C_{in}`
     - ``C_in``
     - F
     - the output inverter's gates as the pre-driver's load
   * - :math:`S_{out}`
     - ``S_out``
     - V^2/Hz
     - the output's noise density from the conducting device
   * - :math:`\sigma^2_{out}`
     - ``sigma2_out``
     - V^2
     - the output's integrated noise
   * - :math:`P`
     - ``P``
     - W
     - the power of the output node and the output inverter's gates, random NRZ
   * - :math:`V_{swing}`
     - ``V_swing``
     - V
     - the output's swing
   * - :math:`\sigma_{dcd}`
     - ``sigma_dcd``
     - s
     - the rms difference of the rising and falling edges' 50 % delays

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
   * - :math:`R_{sw} W`
     - ``r_sw_w``
     - ohm m
     - a switch's effective switching resistance times its width: the mean of V/I while it pulls its node from the rail to mid-swing, (3/4) V_DD / I_dsat to first order
     - output inverter
     - the output devices' switching resistance, the mean of V/I while each pulls the output from its rail to mid-swing, their gates at the supply, n and p averaged for a symmetric edge (not the triode r_on_w)
   * - :math:`C_d/W`
     - ``c_d_per_w``
     - F/m
     - a switch's drain capacitance per width (its junction and overlap)
     - output inverter
     - the output devices' drain junction and overlap at the output's mid-swing voltage
   * - :math:`C_g/W`
     - ``c_g_per_w``
     - F/m
     - a logic gate's input capacitance per width
     - output inverter
     - each output device's gate at the supply
   * - :math:`V_{DD}`
     - ``v_dd``
     - V
     - the supply the topology runs from
     -  
     - the driver's supply, the output's whole swing
   * - :math:`V_{max}`
     - ``v_max``
     - V
     - the most voltage a device's terminals may hold for its rated lifetime
     - output inverter
     - the rated voltage of the output devices' type
   * - :math:`V_{TH}`
     - ``v_th``
     - V
     - the threshold voltage
     - output inverter
     - the output devices' threshold magnitude (one figure for n and p)
   * - :math:`A_{VT}`
     - ``a_vt``
     - V m
     - the threshold mismatch coefficient: sigma(V_TH) = A_VT / sqrt(W L) for one device
     - output inverter
     - the threshold mismatch coefficient of the output devices' type
   * - :math:`L`
     - ``l_ch``
     - m
     - the channel length a device is drawn at (its gate area W L sets its mismatch)
     - output inverter
     - the output devices' drawn length

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`f_{out}` (``f_out``): the output node's share of the bandwidth: a higher f_out needs a wider (more power) output inverter and leaves a slower, cheaper pre-driver

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   W = \frac{2 \pi f_{out} R_{sw} W C_L}{1 - 4 \pi f_{out} \tau_d}

the width that puts the output pole at f_out on C_L and its own two drains: R_on (C_L + C_d) = 1 / (2 pi f_out) solved for W (``width``).

.. math::

   R_{on} = \frac{R_{sw} W}{W}

the on-resistance at that width (``on_resistance``).

.. math::

   f_{pre} = \frac{B}{\sqrt{\frac{2}{1 + \left(\frac{B}{f_{out}}\right)^{2}} - 1}}

the pre-driver's pole that makes the two poles' -3 dB B: (1 + (B / f_out)^2)(1 + (B / f_pre)^2) = 2 (``pre_driver_pole``).

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   f_{out} = \frac{1}{2 \pi R_{on} \left(C_L + C_d\right)}

the output node's pole (``output_pole``).

.. math::

   B = \sqrt{\operatorname{root}_{+}\left[\frac{1}{{f_{out}}^{2} {f_{pre}}^{2}} x^{2} + \left(\frac{1}{{f_{out}}^{2}} + \frac{1}{{f_{pre}}^{2}}\right) x + \left(-1\right)\right]}

the two poles' -3 dB frequency: B^2 the positive root of x^2 / (f_out^2 f_pre^2) + x (1 / f_out^2 + 1 / f_pre^2) = 1 (``bandwidth``).

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C_d = 2 C_d/W W

its own drains at the output, the n's and the p's (``drain_capacitance``).

.. math::

   C_{in} = 2 C_g/W W

the output inverter's two gates, the pre-driver's load (``input_capacitance``).

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   S_{out} = \frac{4 k_B T R_{on}}{\left|1 + s R_{on} \left(C_L + C_d\right)\right|^{2}}

the conducting channel's 4 k T R_on through the output pole (``noise_density``).

.. math::

   \sigma^2_{out} = \frac{k_B T}{C_L + C_d}

kT/C at the output, whatever R_on (``noise_integrated``).

Power and bias
~~~~~~~~~~~~~~

.. math::

   P = \frac{f_b \left(C_L + C_d + C_{in}\right) {V_{DD}}^{2}}{4}

random NRZ rises on a quarter of the bits, each drawing (C_L + C_d) V_DD^2 from the supply, and the pre-driver charges C_in likewise (``power``).

*The output's crowbar current while both devices conduct is left out; the pre-driver's own drains are its own entry.*

Large-signal law
~~~~~~~~~~~~~~~~

.. math::

   V_{swing} = V_{DD}

rail to rail: the output swings the supply (``swing``).

Timing
~~~~~~

.. math::

   \tau_d = R_{sw} W C_d/W

the device's own time constant, independent of its width (``intrinsic``).

Mismatch
~~~~~~~~

.. math::

   \sigma_{dcd} = \frac{\ln\left(2\right) \left(C_L + C_d\right) R_{on} \sqrt{2} A_{VT}}{\sqrt{W L} \left(V_{DD} - V_{TH}\right)}

each edge's 50 % delay is ln 2 R_on (C_L + C_d); a triode device's R_on = 1 / (beta (V_DD - V_TH)) moves by sigma(V_TH) / (V_DD - V_TH) of itself, the n and p devices independently (``duty_cycle``).

*The pull-up and pull-down are taken as equal at their nominal sizes; a systematic n-p imbalance adds to this.*

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   4 \pi f_{out} \tau_d \geq 1

the output node alone, its own drains on its own on-resistance, is slower than f_out: no width reaches it (``output_node_too_slow``).

.. math::

   f_{out} \leq B

the output pole at or below the bandwidth: no pre-driver pole makes the two poles' -3 dB reach B (``output_pole_below_bandwidth``).

.. math::

   V_{DD} > V_{max}

a swing past the devices' rated voltage: a stacked driver is needed (``past_rated_voltage``).

Approximations and conventions
------------------------------

- Switch level: a conducting device is its on-resistance (R_on W) / W, the n and p devices of one width W with their figures averaged so the edges are symmetric; the transition through both devices conducting is left out.
- Two real poles, the pre-driver's and the output's; the pre-driver's own load is the next entry up the chain.
- Random NRZ: a quarter of the bits rise, each rising edge drawing C V_DD^2 from the supply (half stored, half lost in R_on).

Sources
-------

- S. Palermo, "Ring Resonator Modulator TX", ECEN 721 Optical Interconnects Circuits and Systems, lecture 11, Texas A&M University, slide 29: a CMOS driver into the ring's junction and pads (40 fF), co-simulated (library: ``ecen721_lecture11_ee721_rrm_tx``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
