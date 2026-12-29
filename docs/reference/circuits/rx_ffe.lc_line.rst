Receive FFE on a line of coils
==============================

:Key: ``rx_ffe.lc_line``
:Family: Receive FFE
:Status: built: a class or function of the package implements it, and its equations are checked against it and against an independent solve
:Implemented by: :class:`~linkelf.core.signal.analog.rx_ffe_circuit.LcLineFfe`

A tapped line of constant-k sections, series coils and shunt capacitances ended in the line's impedance, with a differential pair per tap on one resistive load: the pairs' gates are part of the line's capacitance, and their tails set the weights.

**When to choose it.** The delays a high rate needs: its bandwidth grows with its sections and its line takes no current. For a coil a section on each side, their loss, a fixed rate, and a stage before it that drives the line's impedance.

Schematic
---------

.. image:: svg/rx_ffe.lc_line.svg
   :alt: Receive FFE on a line of coils, its schematic

Small-signal model
------------------

A ladder of n sections a cell between two matches, the taps' voltages along it; each tap's pair a transconductance onto R_D in parallel with C_S a side. One side of a differential circuit is drawn, one device of each pair.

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

The circuit
~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`Z_0`
     - ``Z_0``
     - ohm
     - the line's impedance a side and its end's, a design choice
   * - :math:`n`
     - ``n``
     - 1
     - the sections of a cell (not drawn as a value: two are drawn)
   * - :math:`L`
     - ``L``
     - H
     - each section's coil
   * - :math:`C`
     - ``C``
     - F
     - each section's shunt capacitance, the taps' gates in it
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
   * - :math:`f_c`
     - ``f_c``
     - Hz
     - the frequency the sections stop at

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

- :math:`Z_0` (``Z_0``): a lower impedance absorbs larger gates and asks more of the stage before the line
- :math:`n` (``n``): more sections raise the stop frequency, for more and smaller coils
- :math:`V^{*}` (``v_star``): a larger V\* keeps every pair linear over the whole signal, which each sees before the sum, for more current and less headroom

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   L = \frac{Z_0 D}{n}

a section's share of the delay, at the line's impedance (``coil``).

| Implemented by ``LcLineFfe.coil_h``.

.. math::

   C = \frac{D}{Z_0 n}

the same share, the other element (``shunt``).

| Implemented by ``LcLineFfe.section_c_f``.

.. math::

   R_D = \frac{\tau_s - \frac{\rho_{dd} B}{\omega_T}}{C_L}

what the summer's settling leaves after its own drains, over the load (``load``).

| Implemented by ``LcLineFfe.from_response``.

.. math::

   g_m = \frac{B_1}{R_D}

the main tap's pair at its largest weight (``transconductance``).

| Implemented by ``LcLineFfe.tap_g_m_s``.

.. math::

   I_T = g_m V^{*}

its tail there (``tail``).

| Implemented by ``LcLineFfe.tap_currents_a``.

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   D = n \sqrt{L C}

toward DC (``cell_delay``).

| Implemented by ``LcLineFfe.line_response``.

.. math::

   f_c = \frac{1}{\pi \sqrt{L C}}

n / (pi D): the delay bends before it and nothing passes after (``stop``).

| Implemented by ``LcLineFfe.stop_hz``.

.. math::

   \tau_s = R_D C_S

the summer's pole (``settling``).

| Implemented by ``LcLineFfe.summer_tau_s``.

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C_g = \frac{g_m}{\omega_T} \left(1 + \rho_{gd} B_1\right)

what the main tap asks of the line, its gate-drain part seen through its gain (``tap_gate``).

| Implemented by ``LcLineFfe.tap_gate_f``.

.. math::

   C_S = C_L + \frac{\rho_{dd} B}{R_D \omega_T}

the load and one drain of every pair (``summer_capacitance``).

| Implemented by ``LcLineFfe.summer_c_f``.

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   \sigma_n = \sqrt{\frac{2 k_B T}{C_S} \left(1 + \gamma_n b\right)}

the loads and every pair at balance, through the summer's pole; the line's own noise is beside it (``noise``).

| Implemented by ``LcLineFfe.noise_v2_per_hz``.

Power and bias
~~~~~~~~~~~~~~

.. math::

   P = \frac{V_{DD} b V^{*}}{R_D}

every tail at the weights applied (``power``).

*By slices of pair and tail. A pair of fixed width with its tail turned down takes (c / B_i)^2 of its full tail at a weight c, and compresses sooner; that holds in strong inversion, down to about a third of its range at a V\* of 0.2 V.*

| Implemented by ``LcLineFfe.power_w``.

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   \frac{\rho_{dd} B}{\omega_T} \geq \tau_s

the summer's own drains are slower than the settling asked, whatever its current (``self_loading``).

| Refused by ``LcLineFfe.from_response``.

.. math::

   \frac{g_m}{\omega_T} \left(1 + \rho_{gd} B_1\right) > C

the main tap's gate is more than a whole section's capacitance: the line cannot absorb it (at either end of the line the room is half a section's) (``gate_past_the_line``).

| Refused by ``LcLineFfe``.

.. math::

   V_{DD} - B V^{*} < V^*_{tail} + \sqrt{2} V^{*}

every tail on one side leaves the output below a tail's V\* and the steered device over it (``no_headroom``).

| Refused by ``LcLineFfe.from_response``.

Approximations and conventions
------------------------------

- Every pair sees the whole signal and compresses it on its own tap, before the sum.
- Every cell alike here; the class takes each cell's own delay.
- The noise is at balance.
- The coils are uncoupled, with a series resistance from their Q at one frequency, which near DC moves a long line's delay.
- Coils of no loss ring at the stop frequency: a line of five taps or more wants their Q.
- The line's end is a resistance, which matches toward DC and less toward the stop frequency, where the taps ring.

Sources
-------

- C. Thakkar, "Design of Multi-Gb/s Multi-Coefficient Mixed-Signal Equalizers", UC Berkeley technical report UCB/EECS-2014-189, 2014, chapter 4 (pp. 69-70, 83-85): the analog delays of a receive FFE and its weights; Eqs. 2.2 and 2.11 (pp. 31-32), a node's self-loading (library: ``thakkar2014``)
- O. J. Zobel, "Theory and Design of Uniform and Composite Electric Wave-Filters", Bell System Technical Journal, vol. 2, no. 1, pp. 1-46, 1923, the constant-k ladder: its impedance, its delay toward DC and its stop frequency
- Energy-efficient equalization circuits for high-speed wireline links, UC Berkeley technical report UCB/EECS-2016-178, Eqs. 4.2 to 4.4 (p. 81): a stage built from its response, its load and its own drains (library: ``ucb_eecs_2016_178``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
