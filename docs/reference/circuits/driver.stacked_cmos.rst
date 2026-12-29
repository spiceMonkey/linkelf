Stacked high-swing CMOS driver
==============================

:Key: ``driver.stacked_cmos``
:Family: Driver
:Status: built: a class or function of the package implements it, and its equations are checked against it and against an independent solve
:Implemented by: :class:`~linkelf.core.signal.analog.driver_circuit.StackedCmosDriver`

A cascode stack: in each half a thin-oxide switch at its rail, driven by its pre-driver over the core supply, and a thin-oxide cascode between it and the output whose gate sits at a fixed bias, so the output swings past one device's rating with every device's \|V_GS\|, \|V_GD\|, \|V_DS\| and \|V_GB\| within it: a ring modulator's driver past the core supply, up to 2 v_max - v_th. Built as :class:\`~linkelf.core.signal.analog.driver_circuit.StackedCmosDriver\` (a cascode), whose closed form these equations are.

**When to choose it.** A swing past one core device's rating, from core devices: a switch and a cascode a half, up to twice the rating less a threshold; for more switches in series than an inverter.

Schematic
---------

.. image:: svg/driver.stacked_cmos.svg
   :alt: Stacked high-swing CMOS driver, its schematic

Small-signal model
------------------

Switch level: the conducting half is its switch R_sw (gate at V_g) into the node it shares with its cascode, then the cascode R_c (gate at V_b; the pull-up's at V_b,p = V_sw - V_b, drawn so) into the pin. The shared node holds a drain and a source junction, C_x = 2 (C_d / W) W, and swings dv = V_b - v_th from its rail, a share s_x = dv / V_sw of the output's swing, so it enters the ladder as s_x C_x; the pin holds the two cascodes' drains and the off half's shared node at the same share, C_out = C_x (1 + s_x); then the load's own ladder behind the pin (its first moment tau_load); the switch's gate driven through the pre-driver's last stage, one pole tau_pre. Its first moment, the Elmore time constant, is tau_pre + R_sw s_x C_x + (R_sw + R_c)(C_out + C_L) + tau_load; each device's on-resistance at its gate drive is the figure's at v_dd times the overdrive's ratio.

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
   * - :math:`V_{sw}`
     - ``V_sw``
     - V
     - the output swing required, the stack's supply
   * - :math:`t_e`
     - ``t_e``
     - s
     - the 20 to 80 % edge required at the load's last node, read as its single-pole equivalent ln 4 tau_E
   * - :math:`C_L`
     - ``C_L``
     - F
     - the loading: the load's whole capacitance behind the pin
   * - :math:`\tau_{load}`
     - ``tau_load``
     - s
     - the loading: the load's own first moment behind the pin, its series resistances into the capacitance past them (0 for a lumped load)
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
     - each device's width
   * - :math:`V_g`
     - ``V_g``
     - V
     - the switches' gate drive, the pre-driver's supply domain (the inputs' swing, not drawn)
   * - :math:`V_b`
     - ``V_b``
     - V
     - the pull-down cascode's gate bias (the pull-up's V_sw - V_b)
   * - :math:`R_{sw}`
     - ``R_sw``
     - ohm
     - each switch's on-resistance at V_g
   * - :math:`R_c`
     - ``R_c``
     - ohm
     - each cascode's on-resistance at V_b, its source at its rail
   * - :math:`F`
     - ``F``
     - 1
     - the pre-driver's taper, each stage's load over its input (not drawn)
   * - :math:`C_0`
     - ``C_0``
     - F
     - the pre-driver chain's first input, from which it tapers (not drawn)

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`k_{sw}`
     - ``k_sw``
     - 1
     - the switch's overdrive ratio: its on-resistance at V_g over the figure's at v_dd
   * - :math:`k_c`
     - ``k_c``
     - 1
     - the cascode's overdrive ratio: its on-resistance at V_b over the figure's at v_dd
   * - :math:`s_x`
     - ``s_x``
     - 1
     - the shared node's swing over the output's, (V_b - v_th) / V_sw
   * - :math:`V_{dev}`
     - ``V_dev``
     - V
     - the largest voltage across any device's two terminals in either DC state
   * - :math:`V_{lim}`
     - ``V_lim``
     - V
     - the largest swing a switch and a cascode at a fixed bias hold within the rating
   * - :math:`\tau_{pre}`
     - ``tau_pre``
     - s
     - the pre-driver's last stage, its devices' own drains and its load of F times its input
   * - :math:`\tau_E`
     - ``tau_E``
     - s
     - the Elmore time constant at the load's last node
   * - :math:`f_{out}`
     - ``f_out``
     - Hz
     - the output's bandwidth read from tau_E
   * - :math:`C_{in}`
     - ``C_in``
     - F
     - each switch's gate, the load of its half's pre-driver chain
   * - :math:`C_x`
     - ``C_x``
     - F
     - the node a switch shares with its cascode: a drain and a source junction
   * - :math:`C_{out}`
     - ``C_out``
     - F
     - the pin's own capacitance: the two cascodes' drains and the off half's shared node at its share
   * - :math:`\sigma^2_{out}`
     - ``sigma2_out``
     - V^2
     - the output's integrated noise
   * - :math:`S_0`
     - ``S_0``
     - V^2/Hz
     - the output's noise density at low frequency
   * - :math:`E_{load}`
     - ``E_load``
     - J
     - the load's charge per bit
   * - :math:`E_{own}`
     - ``E_own``
     - J
     - the output node's drains' charge per bit
   * - :math:`E_{inner}`
     - ``E_inner``
     - J
     - the two shared nodes' charge per bit
   * - :math:`N_{pre}`
     - ``N_pre``
     - 1
     - each pre-driver chain's stages, tapered by F from C_0, at least one
   * - :math:`E_{pre}`
     - ``E_pre``
     - J
     - the two pre-driver chains' charge per bit
   * - :math:`E_{crowbar}`
     - ``E_crowbar``
     - J
     - both halves on during the gate's ramp, per bit (Veendrick's form, an upper estimate)
   * - :math:`E_b`
     - ``E_b``
     - J
     - the energy per bit, random NRZ
   * - :math:`P`
     - ``P``
     - W
     - the driver's power, random NRZ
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
     - every stacked device
     - each device's switching resistance with its gate at v_dd, the mean of V/I while it pulls its node from the rail to mid-swing, n and p averaged (not the triode r_on_w)
   * - :math:`C_d/W`
     - ``c_d_per_w``
     - F/m
     - a switch's drain capacitance per width (its junction and overlap)
     - every stacked device
     - a drain or source junction and overlap at the node's mid-swing voltage
   * - :math:`C_g/W`
     - ``c_g_per_w``
     - F/m
     - a logic gate's input capacitance per width
     - every stacked device
     - each switch's gate at its domain's supply
   * - :math:`V_{DD}`
     - ``v_dd``
     - V
     - the supply the topology runs from
     - every stacked device
     - the supply r_sw_w is quoted at, and the switches' gate drive and the cascodes' bias where the rating allows
   * - :math:`V_{max}`
     - ``v_max``
     - V
     - the most voltage a device's terminals may hold for its rated lifetime
     - every stacked device
     - the rated voltage of the devices' type: the most each may hold across any two terminals
   * - :math:`V_{TH}`
     - ``v_th``
     - V
     - the threshold voltage
     - every stacked device
     - the devices' threshold magnitude (one figure for n and p): the shared node's off level below the bias
   * - :math:`A_{VT}`
     - ``a_vt``
     - V m
     - the threshold mismatch coefficient: sigma(V_TH) = A_VT / sqrt(W L) for one device
     - every stacked device
     - the threshold mismatch coefficient of the devices' type
   * - :math:`L`
     - ``l_ch``
     - m
     - the channel length a device is drawn at (its gate area W L sets its mismatch)
     - every stacked device
     - the devices' drawn length

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`V_b` (``V_b``): the cascodes' bias within V_sw - v_max + v_th to v_max: the core supply where that holds it (the class's choice); a higher bias lowers R_c and raises the shared node's swing
- :math:`F` (``F``): a lower taper gives a faster gate edge (a smaller tau_pre) for more pre-driver stages and charge

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   V_{lim} = 2 V_{max} - V_{TH}

the cascode holds its bias as V_GS with its half on and V_sw - V_b + v_th as V_DS with it off, so V_b <= v_max and V_b >= V_sw - v_max + v_th (``rating_limit``).

*More devices at fixed biases hold the same: the output's own device holds the two voltages. A swing past it takes a cascode whose gate moves with the output (a dynamic bias), not built.*

| Implemented by ``StackedCmosDriver.largest_swing_v``.

.. math::

   V_g = \min\left(V_{DD}, V_{max}\right)

the switches' gates over the core supply (``gate_drive``).

| Implemented by ``StackedCmosDriver.from_response``.

.. math::

   V_b = \min\left(\max\left(V_g, V_{sw} - V_{max} + V_{TH}, V_{TH}\right), V_{max}\right)

the core supply where the rating's window holds it, else the window's nearer end (``bias``).

| Implemented by ``StackedCmosDriver.from_response``.

.. math::

   k_{sw} = \frac{V_{DD} - V_{TH}}{V_g - V_{TH}}

the triode resistance's law: the on-resistance at a gate drive V_g over the figure's at v_dd (``overdrive_switch``).

| Implemented by ``linkelf.core.signal.analog.driver_contract.DeviceClass.overdrive_ratio``.

.. math::

   k_c = \frac{V_{DD} - V_{TH}}{V_b - V_{TH}}

the same law at the cascode's bias, its source at its rail (``overdrive_cascode``).

| Implemented by ``linkelf.core.signal.analog.driver_contract.DeviceClass.overdrive_ratio``.

.. math::

   W = \frac{R_{sw} W \left(k_{sw} + k_c\right) C_L}{\frac{t_e}{\ln\left(4\right)} - \tau_{pre} - R_{sw} W C_d/W \left(2 s_x k_{sw} + 2 \left(1 + s_x\right) \left(k_{sw} + k_c\right)\right) - \tau_{load}}

the width whose Elmore time constant is the edge's single-pole equivalent t_e / ln 4 (``width``).

*The class's sizing "closed form"; its "exact" sizing refines the width on the ladder's exact step.*

| Implemented by ``StackedCmosDriver.from_response``.

.. math::

   R_{sw} = \frac{R_{sw} W k_{sw}}{W}

each switch's on-resistance at its gate drive (``on_resistance``).

| Implemented by ``StackedCmosDriver.r_on_ohm``.

.. math::

   R_c = \frac{R_{sw} W k_c}{W}

each cascode's on-resistance at its bias (``cascode_resistance``).

| Implemented by ``StackedCmosDriver.r_cascode_ohm``.

.. math::

   N_{pre} = \max\left(1, \left\lceil \frac{\ln\left(\max\left(\frac{C_{in}}{C_0}, 1\right)\right)}{\ln\left(F\right)} \right\rceil\right)

the stages from C_0 to C_in at a taper F (``predriver_stages``).

| Implemented by ``StackedCmosDriver.predriver_stages``.

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   t_e = \ln\left(4\right) \tau_E

the edge's single-pole equivalent (``edge``).

*The class's figure edge_closed_form_s; its exact edges at the junction are beside it.*

| Implemented by ``StackedCmosDriver.figures``.

.. math::

   f_{out} = \frac{1}{2 \pi \tau_E}

the bandwidth read from the first moment (``bandwidth``).

*An all-pole network of real poles has its -3 dB at or above 1 / (2 pi tau_E): there the product of (1 + (omega / p_i)^2) is at most 2 since the sum of 1 / p_i is tau_E. Above it by about 9 to 10 % at a 60 fF load, a 30 ps edge and F = 2 (the pre-driver's pole beside the switches'), for swings from 0.8 to 1.9 V on devices of v_max 1.2 V: a safe-side reading.*

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C_x = 2 C_d/W W

the shared node's drain and source (``inner_capacitance``).

| Implemented by ``StackedCmosDriver.inner_nodes``.

.. math::

   C_{out} = C_x \left(1 + s_x\right)

the two cascodes' drains and the off half's shared node, which follows the pin over the share s_x of its swing (``output_capacitance``).

| Implemented by ``StackedCmosDriver.c_out_f``.

.. math::

   C_{in} = C_g/W W

each switch's gate, its half's chain's load (``input_capacitance``).

| Implemented by ``StackedCmosDriver.gate_c_f``.

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   S_0 = 4 k_B T \left(R_{sw} + R_c\right)

the switch and the cascode in series below the pole (``noise_low_frequency``).

.. math::

   \sigma^2_{out} = \frac{k_B T}{C_L + C_{out}}

kT/C of the output node: in an RC network of grounded capacitors a node's variance is k T over its own capacitance (``noise_integrated``).

*On a lumped load. Behind a series resistance (a ring's junction) the class gives the last node's k T / C_j.*

Power and bias
~~~~~~~~~~~~~~

.. math::

   E_{load} = \frac{C_L {V_{sw}}^{2}}{4}

the load's charge on a quarter of the bits (``energy_load``).

| Implemented by ``StackedCmosDriver.energy_j_per_bit``.

.. math::

   E_{own} = \frac{C_x {V_{sw}}^{2}}{4}

the pin's two drains on a quarter of the bits (``energy_own``).

| Implemented by ``StackedCmosDriver.energy_j_per_bit``.

.. math::

   E_{inner} = \frac{C_x s_x {V_{sw}}^{2}}{2}

the two shared nodes, each charged by its swing s_x V_sw from the top rail on a rising transition (the pull-up's through its switch, the pull-down's through its cascode from the pin), C dV V each on a quarter of the bits (``energy_inner``).

| Implemented by ``StackedCmosDriver.energy_j_per_bit``.

.. math::

   E_{pre} = \frac{\frac{C_{in} \left(1 - F^{-N_{pre}}\right)}{1 - \frac{1}{F}} \left(1 + \frac{C_d/W}{C_g/W F}\right) \left({V_g}^{2} + V_g V_{sw}\right)}{4}

the two chains' gates and drains, each stage F times smaller, on a quarter of the bits: the pull-down's from its own supply V_g, the pull-up's, over V_sw - V_g to V_sw, from the top rail (``energy_predriver``).

| Implemented by ``StackedCmosDriver.energy_j_per_bit``.

.. math::

   E_{crowbar} = \frac{\frac{V_{sw}}{V_g} \cdot 2.75 \tau_{pre} \max\left(V_g - 2 V_{TH}, 0\right)^{3}}{48 R_{sw} \left(V_g - V_{TH}\right)}

both halves on while the gate ramps through 2.2 tau_pre / 0.8 (Veendrick), square-law switches, their current from the top rail: an upper estimate (``energy_crowbar``).

| Implemented by ``StackedCmosDriver.energy_j_per_bit``.

.. math::

   E_b = E_{load} + E_{own} + E_{inner} + E_{pre} + E_{crowbar}

the energy per bit (``energy``).

| Implemented by ``StackedCmosDriver.energy_j_per_bit``.

.. math::

   P = f_b E_b

the power at the bit rate, random NRZ (``power``).

Large-signal law
~~~~~~~~~~~~~~~~

.. math::

   V_{dev} = \max\left(V_g, V_b, V_{sw} - V_b + V_{TH}\right)

the largest of: a switch's or a cascode's gate over its source with its half on, an off cascode's drain over its source (its source no higher than V_b - v_th), an off switch's drain (no higher than V_b) (``device_voltage``).

| Implemented by ``StackedCmosDriver.largest_device_v``.

.. math::

   s_x = \frac{\min\left(V_b - V_{TH}, V_{sw}\right)}{V_{sw}}

the shared node swings from its rail to V_b - v_th, where its cascode turns off: its share s_x of the swing (``inner_share``).

| Implemented by ``StackedCmosDriver.inner_nodes``.

Timing
~~~~~~

.. math::

   \tau_{pre} = R_{sw} W k_{sw} \left(2 C_d/W + 2 F C_g/W\right)

the pre-driver's last stage, whatever its width: its pair's drains and its load, F times its pair's gates (``predriver``).

| Implemented by ``StackedCmosDriver.tau_pre_s``.

.. math::

   \tau_E = \tau_{pre} + R_{sw} s_x C_x + \left(R_{sw} + R_c\right) \left(C_{out} + C_L\right) + \tau_{load}

the first moment at the load's last node: the pre-driver's pole, the switch on the shared node at its share, the switch and the cascode on the pin and the load, and the load's own behind the pin (``elmore``).

| Implemented by ``StackedCmosDriver.elmore_s``.

Mismatch
~~~~~~~~

.. math::

   \sigma_{dcd} = \frac{\ln\left(2\right) \sqrt{2} A_{VT}}{\sqrt{W L}} \sqrt{\left(\frac{R_{sw} \left(s_x C_x + C_{out} + C_L\right)}{V_g - V_{TH}}\right)^{2} + \left(\frac{R_c \left(C_{out} + C_L\right)}{V_b - V_{TH}}\right)^{2}}

each device's on-resistance moving by sigma(V_TH) over its own overdrive, independently, each through the capacitance after it (its Elmore weight), the two halves independent (``duty_cycle``).

| Implemented by ``StackedCmosDriver.skew_random_sigma_s``.

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   V_{sw} > 2 V_{max} - V_{TH}

no fixed bias holds every device within its rating: the output's cascode would hold more than v_max (``swing_past_rating``).

| Refused by ``StackedCmosDriver.from_response``.

.. math::

   \frac{t_e}{\ln\left(4\right)} - \tau_{pre} - R_{sw} W C_d/W \left(2 s_x k_{sw} + 2 \left(1 + s_x\right) \left(k_{sw} + k_c\right)\right) - \tau_{load} \leq 0

the pre-driver, the stack's own nodes and the load's own RC alone are slower than the edge: no width reaches it (``stack_too_slow``).

| Refused by ``StackedCmosDriver.from_response``.

Approximations and conventions
------------------------------

- Switch level: the conducting half's switch and cascode each on at its gate drive (the overdrive's ratio); the shared node a drain and a source junction, 2 C_d; the pin its two drains.
- The shared node swings from its rail to V_b - v_th (an off cascode's source rises until it holds its threshold), so it enters the ladder at that share of the output's swing; leakage may take it to V_b, which the rating's check takes as its worst. The off half's shared node follows the pin over the first s_x of its travel, taken as a capacitance s_x C_x at the pin over the whole edge.
- The edge is read from the Elmore time constant, the ladder's first moment (exact), as a single pole's: ln 4 tau_E. On a load that holds a line the first moment leaves its inductance out and is safe-side.

Findings
--------

Where the implementing code and this entry's derivation part, or what it leaves to a later step.

- A chain of n devices in series in each half, each gated over its own supply domain of V_sw / n, holds no such swing: with a half on every node sits at its rail, so the k-th device's gate stands k V_sw / n above its source, past the rating for k >= 2 (1.33 V on 0.88 V devices at 2 V). This circuit is a cascode: a fixed bias holds the swing to 2 v_max - v_th; the micro-ring design's 2.0 Vpp across its junction is the push-pull's with cascode sides.
- An inner node's energy is its C dV V from the top rail: (j V / n)^2 from the rail gives about half of it.
- A width with no overdrive ratio, no pre-driver pole and a lumped load reads 70 % low on the micro-ring design's 3D crossing, with R_on 24 % low, and a power of the output node's alone 50 % low. This entry is the class's closed form, checked against it to the last bits.

Sources
-------

- S. Palermo, "Ring Resonator Modulator TX", ECEN 721 Optical Interconnects Circuits and Systems, lecture 11, Texas A&M University, slides 30 and 50: the high-swing cascode output stage, and a segmented output stage's drain-source overstress and parasitic capacitance (library: ``ecen721_lecture11_ee721_rrm_tx``)
- C. Li et al., ring-resonator modulator transceiver circuits, IEEE Journal of Solid-State Circuits, 2014, the transmitter's pulsed-cascode output stages at twice the core supply (library: ``ecen721_2014_ring_resonator_xcvr_circuits_li_jssc``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
