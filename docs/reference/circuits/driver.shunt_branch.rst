Shunt-branch segmented driver
=============================

:Key: ``driver.shunt_branch``
:Family: Driver
:Status: built: a class or function of the package implements it, and its equations are checked against it and against an independent solve
:Implemented by: :class:`~linkelf.core.signal.analog.driver_ffe_circuit.ShuntBranchDriver`

A voltage-mode driver for an FFE: the segments whose taps cancel leave both rails and shunt the two outputs instead, so the output resistance still matches the line and the current falls with the output, where the conventional segmented driver's rises. A third switch a segment loads the output and the pre-drivers.

**When to choose it.** The least signalling power at any de-emphasis, by more the stronger it is, since its current falls with the output; for a third switch per segment to drive and an output matched in differential mode only.

Schematic
---------

.. image:: svg/driver.shunt_branch.svg
   :alt: Shunt-branch segmented driver, its schematic

Small-signal model
------------------

Each half: a share abs(s) of the N_seg segments from its rail, the rest from the shunt's middle, which is a virtual ground; every segment R_on and R_s in series whichever switch conducts, so R_out is R_t at every output. Three switches' drains, 3 N_seg (C_d / W) W, between R_on and R_s; the pad's C_L, the line and the far end as the segmented driver's.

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
     - the differential amplitude at the receiver (+-V_sig, half the peak-to-peak)
   * - :math:`R_t`
     - ``R_t``
     - ohm
     - the loading: each half's line impedance and termination
   * - :math:`C_L`
     - ``C_L``
     - F
     - the loading: each pad's capacitance
   * - :math:`N_{seg}`
     - ``N_seg``
     - 1
     - the segments in each half (an FFE's resolution)
   * - :math:`B`
     - ``B``
     - Hz
     - the bandwidth required, read as 1 / (2 pi tau_E)

The circuit
~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`V_{drv}`
     - ``V_drv``
     - V
     - the segments' regulated supply
   * - :math:`R_{on}`
     - ``R_on``
     - ohm
     - each segment's switch on-resistance
   * - :math:`R_s`
     - ``R_s``
     - ohm
     - each segment's series resistor
   * - :math:`W`
     - ``W``
     - m
     - each segment's switch width

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`x_s`
     - ``x_s``
     - 1
     - the series resistor's share of a segment's resistance, R_s / (R_on + R_s)
   * - :math:`R_{out}`
     - ``R_out``
     - ohm
     - each half's output resistance
   * - :math:`\tau_E`
     - ``tau_E``
     - s
     - the Elmore time constant from the supply to the pad
   * - :math:`f_{out}`
     - ``f_out``
     - Hz
     - the bandwidth read from tau_E
   * - :math:`s`
     - ``s_o``
     - 1
     - the output over its swing with an FFE's weights, sum_k c_k a_(n-k), from -1 to 1
   * - :math:`I(s)`
     - ``I_s``
     - A
     - the supply's current at that output
   * - :math:`P`
     - ``P``
     - W
     - the static power from the supply the regulator runs from
   * - :math:`S_{rx}`
     - ``S_rx``
     - V^2/Hz
     - the driver's resistances' noise at the receiver's differential input, below the pole
   * - :math:`C_{in}`
     - ``C_in``
     - F
     - all the segments' gates, the pre-drivers' load
   * - :math:`\sigma_{R_{out}}`
     - ``sigma_rout``
     - ohm
     - the rms spread of each half's output resistance from its switches' threshold mismatch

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
   * - :math:`R_{on} W`
     - ``r_on_w``
     - ohm m
     - a switch's on-resistance times its width
     - segment switches
     - the segment's switches in triode near V_DS = 0, gates driven to the core supply v_dd, n and p averaged
   * - :math:`C_d/W`
     - ``c_d_per_w``
     - F/m
     - a switch's drain capacitance per width (its junction and overlap)
     - segment switches
     - the switches' drain junction and overlap at mid-swing
   * - :math:`C_g/W`
     - ``c_g_per_w``
     - F/m
     - a logic gate's input capacitance per width
     - segment switches
     - the switches' gates at the regulated supply
   * - :math:`V_{DD}`
     - ``v_dd``
     - V
     - the supply the topology runs from
     -  
     - the supply the regulator for V_drv runs from
   * - :math:`V_{max}`
     - ``v_max``
     - V
     - the most voltage a device's terminals may hold for its rated lifetime
     - segment switches
     - the rated voltage of the switches' type
   * - :math:`V_{TH}`
     - ``v_th``
     - V
     - the threshold voltage
     - segment switches
     - the switches' threshold magnitude (one figure for n and p)
   * - :math:`A_{VT}`
     - ``a_vt``
     - V m
     - the threshold mismatch coefficient: sigma(V_TH) = A_VT / sqrt(W L) for one device
     - segment switches
     - the threshold mismatch coefficient of the switches' type
   * - :math:`L`
     - ``l_ch``
     - m
     - the channel length a device is drawn at (its gate area W L sets its mismatch)
     - segment switches
     - the switches' drawn length

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`x_s` (``x_s``): a larger resistor share makes the output resistance hold over process and voltage and its linearity better, and needs wider switches (more gate and drain capacitance)

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   V_{drv} = 2 V_{sig}

matched (R_out = R_t), the receiver sees V_drv / 2 (``supply``).

.. math::

   R_{on} = \left(1 - x_s\right) N_{seg} R_t

each segment's switch, its share of N_seg R_t (``switch_resistance``).

.. math::

   R_s = x_s N_{seg} R_t

each segment's resistor (``series_resistance``).

.. math::

   W = \frac{R_{on} W}{R_{on}}

each segment's switch width (``width``).

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   V_{sig} = \frac{V_{drv} R_t}{R_{out} + R_t}

the receiver's differential amplitude: V_drv across 2 R_out + 2 R_t, 2 R_t at the receiver (``swing``).

.. math::

   f_{out} = \frac{1}{2 \pi \tau_E}

the bandwidth read from the first moment (``bandwidth``).

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   R_{out} = \frac{R_{on} + R_s}{N_{seg}}

the segments in parallel: the line's back-termination (``output_resistance``).

.. math::

   C_{in} = 3 N_{seg} C_g/W W

every segment's three switches' gates, an output (``input_capacitance``).

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   S_{rx} = 8 k_B T R_{out} \left(\frac{R_t}{R_{out} + R_t}\right)^{2}

each half's R_out (its channels and resistors, 4 k T R) through the divider to the receiver, two halves (``noise``).

Power and bias
~~~~~~~~~~~~~~

.. math::

   I(s) = \frac{V_{drv}}{2 R_t} \left|s\right| \left(1 - \frac{\left|s\right|}{2}\right)

the supply's current: the driving share of the segments from V_drv through the shunt and the line in parallel (``ffe_current``).

| Implemented by ``ShuntBranchDriver.current_a``.

.. math::

   P = V_{DD} I(s)

the static current drawn through the regulator from V_DD (``power``).

*The mean over the data, with the logic and the gates, is the class's power_w.*

Timing
~~~~~~

.. math::

   \tau_E = C_L R_t \parallel \frac{R_{on} + R_s}{N_{seg}} + 3 N_{seg} C_d/W W \frac{R_{on}}{N_{seg}} \parallel \left(\frac{R_s}{N_{seg}} + R_t\right)

the first moment to the pad: each capacitance times the resistance it sees, three switches' drains a segment (``elmore``).

Mismatch
~~~~~~~~

.. math::

   \sigma_{R_{out}} = \frac{R_{out} \left(1 - x_s\right) A_{VT}}{\sqrt{N_{seg} W L} \left(V_{DD} - V_{TH}\right)}

each segment's switch R_on, a share 1 - x_s of the segment, moves by sigma(V_TH) / (V_DD - V_TH) of itself; N_seg independent segments in parallel average it by 1 / sqrt(N_seg) (``termination_spread``).

*The series resistors taken as matched (their own spread, trimmed in practice, is not in it).*

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   2 \pi B \left(\frac{R_t C_L}{2} + \frac{3 R_{on} W C_d/W \left(1 + x_s\right)}{2}\right) \geq 1

matched, tau_E = R_t C_L / 2 + 3 tau_d (1 + x_s) / 2 for any N_seg and width: at or past 1 / (2 pi B) no segmentation reaches B (``pad_too_slow``).

.. math::

   2 V_{sig} > V_{DD}

the regulated supply 2 V_sig above the supply it is regulated from (``supply_too_low``).

.. math::

   2 V_{sig} > V_{max}

the switches would hold more than their rated voltage (``past_rated_voltage``).

.. math::

   \left(x_s < 0\right) \quad\mathrm{or}\quad \left(x_s \geq 1\right)

the resistor's share of a segment lies in [0, 1): a switch needs some on-resistance (``share_out_of_range``).

Approximations and conventions
------------------------------

- Switch level: R_on and R_s in series per segment, segments in parallel.
- The line is its impedance R_t (a lossless matched line seen from the pad); the far end a differential 2 R_t, R_t per half.
- The bandwidth is read from the first moment; two real poles lie behind it.

Sources
-------

- Energy-efficient equalization circuits for high-speed wireline links, UC Berkeley technical report UCB/EECS-2016-178, chapter 2 and appendix A: Eqs. 2.1 to 2.5, the signalling power; Eqs. 2.6 and 2.9 to 2.12, the segmented driver with pre-emphasis; Eqs. 2.22 to 2.24, the shunt-branch driver (library: ``ucb_eecs_2016_178``)
- S. Palermo, "Electrical Links" (serial links chapter), 2011, Fig. 9.3 and its text: current-mode and voltage-mode output stages, the voltage-mode driver's quarter of the current for the same swing (library: ``ecen721_serial_links_chapter_palermo_2011``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
