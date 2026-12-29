Current-integrating summer
==========================

:Key: ``summer.integrating``
:Family: Equalizer summer
:Status: built: a class or function of the package implements it, and its equations are checked against it and against an independent solve
:Implemented by: :class:`~linkelf.core.signal.analog.summer_circuit.IntegratingSummer`

The same pairs with no load resistor: the node is reset to the supply, then their currents integrate on its capacitance over a window. For the same load it takes a fraction of a resistive summer's current, and its noise is higher.

**When to choose it.** Less current for the same gain and range where its window is longer than the settling summer's time constant by more than its reset switches take (three times less at half a UI against a sixth); for more noise, a clock and a reset each UI, so a half-rate or slower receiver.

Schematic
---------

.. image:: svg/summer.integrating.svg
   :alt: Current-integrating summer, its schematic

Small-signal model
------------------

Each side a capacitance C = (1 + k_reset)(C_L + one drain of every pair), reset, then charged by the pairs' currents for W: an ampere of differential current gives W / C. Noise: the reset's k T / C a side, each cursor device's channel and each tap's tail source, integrated over W.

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
   * - :math:`W`
     - ``W_int``
     - s
     - the window it integrates over
   * - :math:`G`
     - ``G``
     - V/V
     - the cursor path's gain, 1 in a DFE block
   * - :math:`B`
     - ``B``
     - V
     - the taps' full scales at the node, their sum, differential
   * - :math:`b`
     - ``b``
     - V
     - the taps as applied at the node, the sum of their sizes, differential
   * - :math:`C_L`
     - ``C_L``
     - F
     - the loading: each side's capacitance that is not the summer's own (the samplers' inputs, the wiring)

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
     - each cursor device's transconductance at balance
   * - :math:`I_T`
     - ``I_T``
     - A
     - the cursor pair's tail current
   * - :math:`I_1`
     - ``I_1``
     - A
     - a tap's full-scale tail current, tap 1's drawn
   * - :math:`k_{reset}`
     - ``k_reset``
     - 1
     - the reset switches' capacitance over the rest of the node's (not drawn)

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`B_1`
     - ``B_1``
     - V
     - tap 1's full scale at the node, differential
   * - :math:`V^*_{tap}`
     - ``Vs_tap``
     - V
     - the taps' pairs' V\* at balance, half the full-scale current in each device, which sizes them
   * - :math:`V^*_{tail}`
     - ``Vs_tail``
     - V
     - the taps' tail sources' V\*
   * - :math:`C`
     - ``C``
     - F
     - each side's whole capacitance
   * - :math:`C_{in}`
     - ``C_in``
     - F
     - each cursor gate's load
   * - :math:`\sigma_n`
     - ``sigma_n``
     - V
     - the noise at the slicer, differential rms
   * - :math:`V_{low}`
     - ``V_low``
     - V
     - the lowest output, every current on one side
   * - :math:`V_{1dB}`
     - ``V_1dB``
     - V
     - the input at which the cursor pair's gain is 1 dB down
   * - :math:`P`
     - ``P``
     - W
     - the power with the taps applied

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
     - the cursor pair
     - at the cursor pair's V\*, the drain at the node's common mode
   * - :math:`\gamma_n`
     - ``gamma_n``
     - 1
     - the channel noise coefficient: the drain current noise 4 k T gamma_n g_m
     - the cursor pair, the taps' tails
     - the white drain-current noise in saturation at each device's V\*
   * - :math:`V^{*}`
     - ``v_star``
     - V
     - 2 I_D / g_m, the inverse of the current efficiency (the overdrive of a square-law device)
     - the cursor pair
     - the cursor pair's bias, I_T / g_m
   * - :math:`V_{DD}`
     - ``v_dd``
     - V
     - the supply the topology runs from
     -  
     - the summer's supply

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`V^{*}` (``v_star``): a larger V\* keeps the cursor pair linear over the signal and the ISI not yet removed, for more current and less headroom
- :math:`V^*_{tap}` (``Vs_tap``): a larger V\* makes the taps' pairs smaller, so less self-loading, and asks a larger swing of the latch that steers them
- :math:`V^*_{tail}` (``Vs_tail``): a larger V\* lowers the taps' tail noise and takes headroom

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C = \frac{\left(1 + k_{reset}\right) C_L}{1 - \frac{\left(1 + k_{reset}\right) \rho_{dd}}{\omega_T W} \left(G + \frac{B}{V^*_{tap}}\right)}

each side's capacitance with the drains the gain and the taps ask for (``node_from_response``).

| Implemented by ``IntegratingSummer.from_response``.

.. math::

   g_m = \frac{G C}{W}

the cursor pair from the gain (``transconductance``).

| Implemented by ``IntegratingSummer.from_response``.

.. math::

   I_1 = \frac{B_1 C}{W}

tap 1's tail from its full scale over the whole window (``tap_current``).

| Implemented by ``IntegratingSummer.from_response``.

.. math::

   I_T = g_m V^{*}

the cursor pair's tail at its V\* (``tail``).

| Implemented by ``IntegratingSummer.power_w``.

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   G = \frac{g_m W}{C}

the cursor path's gain over the whole window (``gain``).

| Implemented by ``IntegratingSummer.gain``.

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C = \left(1 + k_{reset}\right) \left(C_L + \frac{\rho_{dd}}{\omega_T} \left(g_m + \frac{B C}{W V^*_{tap}}\right)\right)

the external load, every pair's drain and the reset switch (``node_capacitance``).

| Implemented by ``IntegratingSummer.node_c_f``.

.. math::

   C_{in} = \frac{g_m}{\omega_T} \left(1 + \rho_{gd} G\right)

C_gs and the Miller-multiplied C_gd (``input_capacitance``).

| Implemented by ``IntegratingSummer.input_load_f``.

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   \sigma_n = \sqrt{\frac{2 k_B T}{C} \left(1 + 2 \gamma_n G + \frac{2 \gamma_n b}{V^*_{tail}}\right)}

the reset, the cursor pair and the taps' tails, white currents integrated over the window (``noise``).

| Implemented by ``linkelf.core.noise.devices.summer_circuit_noise_v2``.

Power and bias
~~~~~~~~~~~~~~

.. math::

   P = V_{DD} \left(I_T + \frac{b C}{W}\right)

the tails, each taken as always on (``power``).

*An upper bound where the tails are gated during the reset; the reset's clock is not counted.*

| Implemented by ``IntegratingSummer.power_w``.

Large-signal law
~~~~~~~~~~~~~~~~

.. math::

   V_{1dB} = 2 V^{*} \sqrt{1 - 10^{\frac{-1}{10}}}

a square-law pair's gain, sqrt(1 - (x / V\*)^2 / 4) of its small-signal gain, 1 dB down (``one_db``).

*The pair sees the whole sample, the ISI the DFE removes after it included.*

| Implemented by ``IntegratingSummer.cursor_law``.

.. math::

   V_{low} = V_{DD} - G V^{*} - B

every current on one side, below the supply (``lowest_output``).

| Implemented by ``IntegratingSummer.from_response``.

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   \frac{\left(1 + k_{reset}\right) \rho_{dd}}{\omega_T} \left(G + \frac{B}{V^*_{tap}}\right) \geq W

the summer's own drains take more charge than the window gives: more current brings larger devices in proportion (``self_loading``).

| Refused by ``IntegratingSummer.from_response``.

.. math::

   V_{DD} - G V^{*} - B < V^*_{tail}

every current on one side takes the node below what the tail sources need to stay in saturation (``no_headroom``).

| Refused by ``IntegratingSummer.from_response``.

Approximations and conventions
------------------------------

- The devices' output resistance is left out, and each pair's capacitance is read at balance, whatever it is steered to.
- The input is a held sample, settled when the slicer decides.
- The reset takes no time: a window of 1 UI needs interleaved summers, of which one is counted.
- The input is held through the window: a moving input is averaged over it, a loss at high frequency that is not modelled.
- The cursor pair's noise is read at balance: 4 % more noise power at a signal of V\*, by the square law.
- The latch that steers the taps, its clock-to-Q and its finite swing are not part of the entry (the latch entries).

Sources
-------

- C. Thakkar, "Design of Multi-Gb/s Multi-Coefficient Mixed-Signal Equalizers", UC Berkeley technical report UCB/EECS-2014-189, 2014, Eqs. 2.1 to 2.12 (pp. 30-33), the resistively loaded summer and its self-loading limit; Eqs. 3.1 to 3.16 (pp. 51-60), the current-integrating summer (library: ``thakkar2014``)
- Energy-efficient equalization circuits for high-speed wireline links, UC Berkeley technical report UCB/EECS-2016-178, Eqs. 4.2 to 4.4 (p. 81) and p. 83: a DFE's summer as a stage built from its response, its load and its own drains (library: ``ucb_eecs_2016_178``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
