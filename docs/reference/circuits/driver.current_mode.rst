Current-mode (CML) driver
=========================

:Key: ``driver.current_mode``
:Family: Driver
:Status: built: a class or function of the package implements it, and its equations are checked against it and against an independent solve
:Implemented by: :class:`~linkelf.core.signal.analog.driver_ffe_circuit.CurrentModeFfeDriver`

A differential pair steering its tail current I_T between two back-termination resistors R_D into the line: swing and impedance set apart (the current and the resistors), at four times a matched voltage-mode driver's static power.

**When to choose it.** A supply current that does not move with the data or the taps; for the most signalling power of the three and a swing that a low supply limits. What drives its pairs' gates is not in its power figures; their load is given.

Schematic
---------

.. image:: svg/driver.current_mode.svg
   :alt: Current-mode (CML) driver, its schematic

Small-signal model
------------------

Steered: the conducting device is a cascode on the ideal tail, so the tail's whole current, and its noise, reach its side; each output is R_D in parallel with the line's R_t, on C_L and the pair's own drain C_dd = rho_dd g_m / w_T. Around balance each device's g_m = I_T / V\*.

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
   * - :math:`V_{sig}`
     - ``V_sig``
     - V
     - the differential amplitude at the receiver (+-V_sig)
   * - :math:`R_t`
     - ``R_t``
     - ohm
     - the loading: each half's line impedance and far-end termination
   * - :math:`C_L`
     - ``C_L``
     - F
     - the loading: each pad's capacitance
   * - :math:`B`
     - ``B``
     - Hz
     - the output's bandwidth required

The circuit
~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`R_D`
     - ``R_D``
     - ohm
     - each back-termination resistor
   * - :math:`I_T`
     - ``I_T``
     - A
     - the tail current
   * - :math:`g_m`
     - ``g_m``
     - S
     - each device's transconductance at balance
   * - :math:`g_{m,t}`
     - ``g_mt``
     - S
     - the tail source's transconductance (its channel noise); 0 for an ideal tail (not drawn)

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`C_{dd}`
     - ``C_dd``
     - F
     - each output's own drain capacitance
   * - :math:`f_{out}`
     - ``f_out``
     - Hz
     - the output's pole
   * - :math:`P`
     - ``P``
     - W
     - the static power
   * - :math:`V_{in,min}`
     - ``V_in_min``
     - V
     - the differential input that steers the whole tail (square-law devices)
   * - :math:`C_{in}`
     - ``C_in``
     - F
     - each gate's load on the pre-driver, at balance
   * - :math:`S_{rx}`
     - ``S_rx``
     - V^2/Hz
     - the driver's own noise at the receiver's differential input, steered, below the pole
   * - :math:`W`
     - ``W``
     - m
     - each device's width
   * - :math:`\sigma_{os}`
     - ``sigma_os``
     - V
     - the pair's input-referred rms offset: the input at which the tail splits evenly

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
     - the pair
     - small-signal, at the pair's V\* and channel length
   * - :math:`\rho_{dd}`
     - ``rho_dd``
     - 1
     - C_dd / C_gg, the drain's own capacitance (its junction and C_gd, gate and source at AC ground) over the gate's: the drain-to-gate capacitance ratio
     - the pair
     - at the pair's V\*, its drain at the output's mid level
   * - :math:`\rho_{gd}`
     - ``rho_gd``
     - 1
     - C_gd / C_gg, the gate-drain (Miller) part of the gate capacitance
     - the pair
     - at the pair's V\*, its drain at the output's mid level
   * - :math:`\gamma_n`
     - ``gamma_n``
     - 1
     - the channel noise coefficient: the drain current noise 4 k T gamma_n g_m
     - the tail
     - the tail device's white drain-current noise in saturation
   * - :math:`V^{*}`
     - ``v_star``
     - V
     - 2 I_D / g_m, the inverse of the current efficiency (the overdrive of a square-law device)
     - the pair
     - the pair's bias at balance, I_T / g_m
   * - :math:`V_{DD}`
     - ``v_dd``
     - V
     - the supply the topology runs from
     -  
     - the driver's supply
   * - :math:`g_m/W`
     - ``g_m_per_w``
     - S/m
     - the transconductance per width
     - the pair
     - at the pair's V\* and channel length
   * - :math:`A_{VT}`
     - ``a_vt``
     - V m
     - the threshold mismatch coefficient: sigma(V_TH) = A_VT / sqrt(W L) for one device
     - the pair
     - the threshold mismatch coefficient of the pair's device type
   * - :math:`L`
     - ``l_ch``
     - m
     - the channel length a device is drawn at (its gate area W L sets its mismatch)
     - the pair
     - the pair's drawn length

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`V^{*}` (``v_star``): a larger V\* means smaller devices (less drain capacitance, a faster output) and a larger input swing from the pre-driver to steer the tail

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   R_D = R_t

each R_D matches the line (``back_termination``).

.. math::

   I_T = \frac{V_{sig} \left(R_D + R_t\right)}{R_D R_t}

the tail into R_D \|\| R_t gives V_sig (``tail_current``).

.. math::

   g_m = \frac{I_T}{V^{*}}

each device at balance, I_T / 2 each (``transconductance``).

.. math::

   W = \frac{g_m}{g_m/W}

each device's width (``width``).

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   V_{sig} = I_T R_D \parallel R_t

the steered tail in R_D \|\| R_t (``swing``).

.. math::

   f_{out} = \frac{1}{2 \pi R_D \parallel R_t \left(C_L + C_{dd}\right)}

the output node's pole (``output_pole``).

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C_{dd} = \frac{\rho_{dd} g_m}{\omega_T}

each output's own drain (``drain_capacitance``).

.. math::

   C_{in} = \frac{\left(1 - \rho_{gd} + \rho_{gd} \left(1 + g_m R_D \parallel R_t\right)\right) g_m}{\omega_T}

C_gs and the Miller-multiplied C_gd at balance (``input_capacitance``).

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   S_{rx} = \left(\frac{8 k_B T}{R_D} + 4 k_B T \gamma_n g_{m,t}\right) R_D \parallel R_t^{2}

the two R_D's 4 k T / R_D and the tail's channel noise, steered into one side, through R_D \|\| R_t (``noise``).

Power and bias
~~~~~~~~~~~~~~

.. math::

   P = I_T V_{DD}

the tail from the supply: matched, 2 V_DD V_sig / R_t (``power``).

Large-signal law
~~~~~~~~~~~~~~~~

.. math::

   V_{in,min} = \sqrt{2} V^{*}

the input that steers the whole tail into one device (``input_swing``).

Mismatch
~~~~~~~~

.. math::

   \sigma_{os} = \frac{\sqrt{2} A_{VT}}{\sqrt{W L}}

the pair's two thresholds, independent: the input that splits the tail evenly moves by their difference (``offset``).

*Near full steering an offset moves the crossing time of the output, a duty-cycle error of about sigma_os over the input's slew rate.*

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   \pi B R_t \left(C_L + \frac{2 \rho_{dd} V_{sig}}{R_t V^{*} \omega_T}\right) \geq 1

matched, the output's R_t / 2 on C_L and the pair's own drains is slower than B (``output_too_slow``).

Approximations and conventions
------------------------------

- Back-terminated (R_D = R_t) and fully steered: the conducting device a cascode on an ideal tail, r_o infinite.
- The pair's drain capacitance at its bias; the steered device's moves a little with its current.

Findings
--------

Where the implementing code and this entry's derivation part, or what it leaves to a later step.

- The driver notes this entry started from gave the noise as 4 k T / R_D + 4 k T gamma_n g_m: that is the pair at balance. Steered, as the data holds it nearly all the time, the conducting device's own channel noise does not reach its drain (it is a cascode on the tail's infinite impedance); the tail's noise 4 k T gamma_n g_m,t does, checked against the nodal solve.

Sources
-------

- Energy-efficient equalization circuits for high-speed wireline links, UC Berkeley technical report UCB/EECS-2016-178, chapter 2, Eqs. 2.1 to 2.5: the signalling power of current-mode and voltage-mode drivers (library: ``ucb_eecs_2016_178``)
- S. Palermo, "Electrical Links" (serial links chapter), 2011, Fig. 9.3 and its text: current-mode and voltage-mode output stages, the voltage-mode driver's quarter of the current for the same swing (library: ``ecen721_serial_links_chapter_palermo_2011``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
