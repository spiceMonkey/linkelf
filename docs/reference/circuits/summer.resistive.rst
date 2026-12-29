Resistively loaded current summer
=================================

:Key: ``summer.resistive``
:Family: Equalizer summer
:Status: built: a class or function of the package implements it, and its equations are checked against it and against an independent solve
:Implemented by: :class:`~linkelf.core.signal.analog.summer_circuit.ResistiveSummer`

A DFE's summing node: a cursor pair and one hard-steered pair per tap share a resistive load a side. The time constant, the taps' full scale and the load set R_D and every current; the pairs' own drains set a time constant no current can beat.

**When to choose it.** The simple summer: it settles through its own time constant, so the feedback's residue and its noise follow from it, and it needs no clock.

Schematic
---------

.. image:: svg/summer.resistive.svg
   :alt: Resistively loaded current summer, its schematic

Small-signal model
------------------

Each side of the node R_D in parallel with C = C_L + one drain of every pair. The cursor pair drives g_m v_in / 2 into each side; a tap's pair, steered hard, passes its tail current to one side. Noise: each R_D, each cursor device's channel, and each tap's tail source whole on the side it drives.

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
   * - :math:`\tau`
     - ``tau``
     - s
     - the node's time constant, which settles the feedback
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
   * - :math:`R_D`
     - ``R_D``
     - ohm
     - each side's load
   * - :math:`I_T`
     - ``I_T``
     - A
     - the cursor pair's tail current
   * - :math:`I_1`
     - ``I_1``
     - A
     - a tap's full-scale tail current, tap 1's drawn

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

   R_D = \frac{\tau - \frac{\rho_{dd}}{\omega_T} \left(G + \frac{B}{V^*_{tap}}\right)}{C_L}

what the settling leaves after the summer's own drains, over the external load (``load_resistor``).

| Implemented by ``ResistiveSummer.from_response``.

.. math::

   g_m = \frac{G}{R_D}

the cursor pair from the gain (``transconductance``).

| Implemented by ``ResistiveSummer.from_response``.

.. math::

   I_1 = \frac{B_1}{R_D}

tap 1's tail from its full scale, all of it on one side (``tap_current``).

| Implemented by ``ResistiveSummer.from_response``.

.. math::

   I_T = g_m V^{*}

the cursor pair's tail at its V\* (``tail``).

| Implemented by ``ResistiveSummer.power_w``.

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   \tau = R_D C

the node's pole (``settling``).

| Implemented by ``ResistiveSummer.response``.

.. math::

   G = g_m R_D

the cursor path's gain (``gain``).

| Implemented by ``ResistiveSummer.gain``.

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C = C_L + \frac{\rho_{dd}}{\omega_T} \left(g_m + \frac{B}{R_D V^*_{tap}}\right)

the external load, the cursor pair's drain and every tap's pair's, each pair sized at its full scale (``node_capacitance``).

| Implemented by ``ResistiveSummer.node_c_f``.

.. math::

   C_{in} = \frac{g_m}{\omega_T} \left(1 + \rho_{gd} G\right)

C_gs and the Miller-multiplied C_gd (``input_capacitance``).

| Implemented by ``ResistiveSummer.input_load_f``.

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   \sigma_n = \sqrt{\frac{2 k_B T}{C} \left(1 + \gamma_n G + \frac{\gamma_n b}{V^*_{tail}}\right)}

the loads, the cursor pair and the taps' tails (2 b / (V\*_tail R_D) their transconductance), each through the node's pole (``noise``).

| Implemented by ``linkelf.core.noise.devices.summer_circuit_noise_v2``.

Power and bias
~~~~~~~~~~~~~~

.. math::

   P = V_{DD} \left(I_T + \frac{b}{R_D}\right)

the tails, each always on (``power``).

| Implemented by ``ResistiveSummer.power_w``.

Large-signal law
~~~~~~~~~~~~~~~~

.. math::

   V_{1dB} = 2 V^{*} \sqrt{1 - 10^{\frac{-1}{10}}}

a square-law pair's gain, sqrt(1 - (x / V\*)^2 / 4) of its small-signal gain, 1 dB down (``one_db``).

*The pair sees the whole sample, the ISI the DFE removes after it included.*

| Implemented by ``ResistiveSummer.cursor_law``.

.. math::

   V_{low} = V_{DD} - G V^{*} - B

every current on one side, below the supply (``lowest_output``).

| Implemented by ``ResistiveSummer.from_response``.

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   \frac{\rho_{dd}}{\omega_T} \left(G + \frac{B}{V^*_{tap}}\right) \geq \tau

the summer's own drains are slower than the settling asked: more current brings larger devices in proportion (``self_loading``).

| Refused by ``ResistiveSummer.from_response``.

.. math::

   V_{DD} - G V^{*} - B < V^*_{tail}

every current on one side takes the node below what the tail sources need to stay in saturation (``no_headroom``).

| Refused by ``ResistiveSummer.from_response``.

Approximations and conventions
------------------------------

- The devices' output resistance is left out, and each pair's capacitance is read at balance, whatever it is steered to.
- The input is a held sample, settled when the slicer decides.
- The noise is drawn white from UI to UI: a resistive summer's is correlated by exp(-T / tau), 0.25 % at six time constants a UI.
- The cursor pair's noise is read at balance: 4 % more noise power at a signal of V\*, by the square law.
- The latch that steers the taps, its clock-to-Q and its finite swing are not part of the entry (the latch entries).

Sources
-------

- C. Thakkar, "Design of Multi-Gb/s Multi-Coefficient Mixed-Signal Equalizers", UC Berkeley technical report UCB/EECS-2014-189, 2014, Eqs. 2.1 to 2.12 (pp. 30-33), the resistively loaded summer and its self-loading limit; Eqs. 3.1 to 3.16 (pp. 51-60), the current-integrating summer (library: ``thakkar2014``)
- Energy-efficient equalization circuits for high-speed wireline links, UC Berkeley technical report UCB/EECS-2016-178, Eqs. 4.2 to 4.4 (p. 81) and p. 83: a DFE's summer as a stage built from its response, its load and its own drains (library: ``ucb_eecs_2016_178``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
