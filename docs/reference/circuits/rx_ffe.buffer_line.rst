Receive FFE on a line of buffers
================================

:Key: ``rx_ffe.buffer_line``
:Family: Receive FFE
:Status: built: a class or function of the package implements it, and its equations are checked against it and against an independent solve
:Implemented by: :class:`~linkelf.core.signal.analog.rx_ffe_circuit.BufferLineFfe`

A tapped line of resistively loaded differential pairs, m equal ones a cell, whose poles are the delay, with a differential pair per tap on one resistive load. What the devices can drive bounds the bandwidth a cell has at its delay: the entry's stage limit says where.

**When to choose it.** No coil and a high-impedance input, where the delay is long against the devices' own: a low rate, or a fraction of a UI. Its bandwidth grows only as the root of its stages and stops at what the devices can drive; its power grows with them, its noise is a line of coils' several times over, and every stage compresses the signal again.

Schematic
---------

.. image:: svg/rx_ffe.buffer_line.svg
   :alt: Receive FFE on a line of buffers, its schematic

Small-signal model
------------------

A cell is m equal poles of gain a; each stage a transconductance onto R_b and the node's capacitance; each tap's pair a transconductance onto R_D in parallel with C_S a side. One side is drawn, one device of each pair.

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
   * - :math:`D`
     - ``D``
     - s
     - a cell's delay toward DC, every cell alike here
   * - :math:`\tau_s`
     - ``tau_s``
     - s
     - the summer's time constant
   * - :math:`B`
     - ``B``
     - 1
     - the taps' largest weights, their sum
   * - :math:`B_1`
     - ``B_1``
     - 1
     - the main tap's largest weight
   * - :math:`b`
     - ``b``
     - 1
     - the weights applied, the sum of their sizes
   * - :math:`C_L`
     - ``C_L``
     - F
     - the loading: each side's capacitance that is not the summer's own
   * - :math:`a`
     - ``a``
     - V/V
     - a stage's gain, the cell's to the power 1 / m

The circuit
~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`m`
     - ``m``
     - 1
     - the stages of a cell (one drawn, the box the rest)
   * - :math:`g_b`
     - ``g_b``
     - S
     - each device of the last cell's stages
   * - :math:`R_b`
     - ``R_b``
     - ohm
     - their load a side
   * - :math:`R_D`
     - ``R_D``
     - ohm
     - each side's load of the summer
   * - :math:`g_m`
     - ``g_m``
     - S
     - the main tap's pair, each device at its largest weight
   * - :math:`I_T`
     - ``I_T``
     - A
     - its tail there

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`C_g`
     - ``C_g``
     - F
     - each side of the main tap's pair's gate
   * - :math:`C_S`
     - ``C_S``
     - F
     - each side of the summer, its own drains in it
   * - :math:`\sigma_n`
     - ``sigma_n``
     - V
     - the summer's own noise at its output, differential rms
   * - :math:`P`
     - ``P``
     - W
     - the summer's power at the weights applied, by slices
   * - :math:`V^*_{tail}`
     - ``Vs_tail``
     - V
     - the V\* a tail source needs
   * - :math:`\tau_b`
     - ``tau_b``
     - s
     - a stage's time constant
   * - :math:`f_c`
     - ``f_c``
     - Hz
     - a cell's -3 dB bandwidth
   * - :math:`C_b`
     - ``C_b``
     - F
     - each side of a stage's output
   * - :math:`P_b`
     - ``P_b``
     - W
     - the last cell's power
   * - :math:`\sigma_b`
     - ``sigma_b``
     - V
     - one stage's own noise at its output, differential rms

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
     - every pair
     - small-signal, at the pairs' V\* and channel length
   * - :math:`\rho_{dd}`
     - ``rho_dd``
     - 1
     - C_dd / C_gg, the drain's own capacitance (its junction and C_gd, gate and source at AC ground) over the gate's: the drain-to-gate capacitance ratio
     - every pair
     - at the pairs' V\*, the drain at the node's common mode
   * - :math:`\rho_{gd}`
     - ``rho_gd``
     - 1
     - C_gd / C_gg, the gate-drain (Miller) part of the gate capacitance
     - every pair
     - at the pairs' V\*, the drain at the node's common mode
   * - :math:`\gamma_n`
     - ``gamma_n``
     - 1
     - the channel noise coefficient: the drain current noise 4 k T gamma_n g_m
     - every pair
     - the white drain-current noise in saturation at each device's V\*
   * - :math:`V^{*}`
     - ``v_star``
     - V
     - 2 I_D / g_m, the inverse of the current efficiency (the overdrive of a square-law device)
     - every pair
     - the pairs' bias, I / g_m at balance
   * - :math:`V_{DD}`
     - ``v_dd``
     - V
     - the supply the topology runs from
     -  
     - the supply

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`m` (``m``): more stages widen a cell as the root of their number, until each cannot drive its like
- :math:`V^{*}` (``v_star``): a larger V\* keeps every pair linear over the whole signal, which each sees before the sum, for more current and less headroom

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   \tau_b = \frac{D}{m}

a stage's share of the cell's delay: its pole (``stage_delay``).

| Implemented by ``BufferLineFfe.stage_tau_s``.

.. math::

   g_b = \frac{C_g}{\frac{\tau_b}{a} - \frac{\rho_{dd}}{\omega_T}}

the last cell's: its tap's gate to drive, and its own drain (``stage``).

*The cells before it drive the next cell's first gate as well.*

| Implemented by ``BufferLineFfe.stage_g_m_s``.

.. math::

   R_b = \frac{a}{g_b}

its gain (``stage_load``).

| Implemented by ``BufferLineFfe.stage_r_ohm``.

.. math::

   R_D = \frac{\tau_s - \frac{\rho_{dd} B}{\omega_T}}{C_L}

what the summer's settling leaves after its own drains, over the load (``load``).

| Implemented by ``BufferLineFfe.from_response``.

.. math::

   g_m = \frac{B_1}{R_D}

the main tap's pair at its largest weight (``transconductance``).

| Implemented by ``BufferLineFfe.tap_g_m_s``.

.. math::

   I_T = g_m V^{*}

its tail there (``tail``).

| Implemented by ``BufferLineFfe.tap_currents_a``.

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   f_c = \frac{\sqrt{2^{\frac{1}{m}} - 1} m}{2 \pi D}

m equal poles whose delays add to D (``cell_bandwidth``).

| Implemented by ``BufferLineFfe.cell_bandwidths_hz``.

.. math::

   \tau_s = R_D C_S

the summer's pole (``settling``).

| Implemented by ``BufferLineFfe.summer_tau_s``.

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C_b = C_g + \frac{\rho_{dd} g_b}{\omega_T}

the tap's gate, or the next stage's padded to it, and a drain (``stage_node``).

| Implemented by ``BufferLineFfe``.

.. math::

   C_g = \frac{g_m}{\omega_T} \left(1 + \rho_{gd} B_1\right)

what the main tap asks of the line, its gate-drain part seen through its gain (``tap_gate``).

| Implemented by ``BufferLineFfe.tap_gate_f``.

.. math::

   C_S = C_L + \frac{\rho_{dd} B}{R_D \omega_T}

the load and one drain of every pair (``summer_capacitance``).

| Implemented by ``BufferLineFfe.summer_c_f``.

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   \sigma_b = \sqrt{\frac{2 k_B T}{C_b} \left(1 + \gamma_n a\right)}

one stage's, before the stages and the weights after it (``stage_noise``).

| Implemented by ``BufferLineFfe``.

.. math::

   \sigma_n = \sqrt{\frac{2 k_B T}{C_S} \left(1 + \gamma_n b\right)}

the loads and every pair at balance, through the summer's pole; the line's own noise is beside it (``noise``).

| Implemented by ``BufferLineFfe.noise_v2_per_hz``.

Power and bias
~~~~~~~~~~~~~~

.. math::

   P_b = V_{DD} m g_b V^{*}

the last cell's tails (``line_power``).

| Implemented by ``BufferLineFfe.power_w``.

.. math::

   P = \frac{V_{DD} b V^{*}}{R_D}

every tail at the weights applied (``power``).

*By slices of pair and tail. A pair of fixed width with its tail turned down takes (c / B_i)^2 of its full tail at a weight c, and compresses sooner; that holds in strong inversion, down to about a third of its range at a V\* of 0.2 V.*

| Implemented by ``BufferLineFfe.power_w``.

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   \frac{\rho_{dd} B}{\omega_T} \geq \tau_s

the summer's own drains are slower than the settling asked, whatever its current (``self_loading``).

| Refused by ``BufferLineFfe.from_response``.

.. math::

   \tau_b \leq \frac{a \left(\rho_{dd} + 1 + \rho_{gd} a\right)}{\omega_T}

a stage of these devices cannot drive its like in its share of the delay, whatever its current (``stage_self_loading``).

| Refused by ``BufferLineFfe``.

.. math::

   V_{DD} - B V^{*} < V^*_{tail} + \sqrt{2} V^{*}

every tail on one side leaves the output below a tail's V\* and the steered device over it (``no_headroom``).

| Refused by ``BufferLineFfe.from_response``.

Approximations and conventions
------------------------------

- Every pair sees the whole signal and compresses it on its own tap, before the sum.
- Every cell alike here; the class takes each cell's own delay.
- The noise is at balance.
- Every stage of a cell is alike, the inner ones padded to the last one's load.
- The buffers have the taps' V\* and law, and compress before them.

Sources
-------

- C. Thakkar, "Design of Multi-Gb/s Multi-Coefficient Mixed-Signal Equalizers", UC Berkeley technical report UCB/EECS-2014-189, 2014, chapter 4 (pp. 69-70, 83-85): the analog delays of a receive FFE and its weights; Eqs. 2.2 and 2.11 (pp. 31-32), a node's self-loading (library: ``thakkar2014``)
- Energy-efficient equalization circuits for high-speed wireline links, UC Berkeley technical report UCB/EECS-2016-178, Eqs. 4.2 to 4.4 (p. 81): a stage built from its response, its load and its own drains (library: ``ucb_eecs_2016_178``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
