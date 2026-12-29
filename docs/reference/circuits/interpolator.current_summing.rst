Current-summing quadrature interpolator
=======================================

:Key: ``interpolator.current_summing``
:Family: Phase interpolator
:Status: built: a class or function of the package implements it, and its equations are checked against it and against an independent solve
:Implemented by: :class:`~linkelf.core.signal.analog.interpolator_circuit.CurrentSummingInterpolator`

Four differential pairs on the clocks at 0, 90, 180 and 270 degrees share one load; their tails are the weights that set the output's phase. Linear weights are easy to make and miss the phase by up to 4.07 degrees of the clock; sinusoidal ones do not, and hold the amplitude.

**When to choose it.** Clocks of a small swing and a static supply current; its linearity rests on the weights and on how hard the clocks drive the pairs, and it needs four quadrature phases and a buffer back to full swing.

Schematic
---------

.. image:: svg/interpolator.current_summing.svg
   :alt: Current-summing quadrature interpolator, its schematic

Small-signal model
------------------

Pairs inside their linear range: each a transconductance in proportion to its tail, on the load R_D in parallel with C a side, C the external load and one drain of every pair. The output is a_I times one clock and a_Q times the other, through one pole.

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
     - the output's time constant
   * - :math:`V_{sw}`
     - ``V_sw``
     - V
     - the output's differential amplitude with one clock at its full weight
   * - :math:`f_{clk}`
     - ``f_clk``
     - Hz
     - the clocks' frequency
   * - :math:`x`
     - ``x_q``
     - 1
     - the way through a quadrant, 0 to 1
   * - :math:`C_L`
     - ``C_L``
     - F
     - the loading: each side's capacitance that is not the interpolator's own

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
     - each side's load
   * - :math:`I_T`
     - ``I_T``
     - A
     - a tail at its full weight, which sizes its pair
   * - :math:`g_m`
     - ``g_m``
     - S
     - a pair's device's transconductance at its full tail

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`k_1`
     - ``k_1``
     - 1
     - the fundamental of a pair's current at its full tail over that tail
   * - :math:`|a_I|`
     - ``a_I``
     - 1
     - the weight on the nearer clock
   * - :math:`|a_Q|`
     - ``a_Q``
     - 1
     - the weight on the later clock
   * - :math:`\phi`
     - ``phi``
     - rad
     - the output's phase past the nearer clock
   * - :math:`A`
     - ``A_o``
     - V
     - the output's amplitude at the code
   * - :math:`C`
     - ``C``
     - F
     - each side's whole capacitance
   * - :math:`\sigma_n`
     - ``sigma_n``
     - V
     - the output's noise, differential rms, pairs inside their range
   * - :math:`\sigma_t`
     - ``sigma_t``
     - s
     - the rms jitter that noise leaves at the crossing
   * - :math:`P`
     - ``P``
     - W
     - the power with the two tails of the quadrant on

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
     - the pairs
     - small-signal, at the pairs' V\* and channel length
   * - :math:`\rho_{dd}`
     - ``rho_dd``
     - 1
     - C_dd / C_gg, the drain's own capacitance (its junction and C_gd, gate and source at AC ground) over the gate's: the drain-to-gate capacitance ratio
     - the pairs
     - at the pairs' V\*, the drain at the output's common mode
   * - :math:`\gamma_n`
     - ``gamma_n``
     - 1
     - the channel noise coefficient: the drain current noise 4 k T gamma_n g_m
     - the pairs, the tails
     - the white drain-current noise in saturation at each device's V\*
   * - :math:`V^{*}`
     - ``v_star``
     - V
     - 2 I_D / g_m, the inverse of the current efficiency (the overdrive of a square-law device)
     - the pairs
     - the pairs' bias at the full tail, I_T / g_m
   * - :math:`V_{DD}`
     - ``v_dd``
     - V
     - the supply the topology runs from
     -  
     - the interpolator's supply

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`\tau` (``tau``): a slower output takes out more of the harmonics of pairs driven past V\*, for more current at the same swing
- :math:`V^{*}` (``v_star``): a larger V\* takes a larger clock before the pairs switch, smaller devices, and headroom

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   I_T = \frac{V_{sw} \sqrt{1 + \left(2 \pi f_{clk} \tau\right)^{2}}}{k_1 R_D}

the tail whose fundamental gives the swing through the output's pole (``tail``).

| Implemented by ``CurrentSummingInterpolator.from_response``.

.. math::

   R_D = \frac{\tau - \frac{\frac{4 \rho_{dd}}{\omega_T} V_{sw} \sqrt{1 + \left(2 \pi f_{clk} \tau\right)^{2}}}{k_1 V^{*}}}{C_L}

what the time constant leaves after the four pairs' own drains, over the external load (``load``).

| Implemented by ``CurrentSummingInterpolator.from_response``.

.. math::

   g_m = \frac{I_T}{V^{*}}

each device at its full tail (``transconductance``).

| Implemented by ``CurrentSummingInterpolator.node_c_f``.

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   |a_I| = 1 - x

linear weights: the nearer clock's (sinusoidal: cos(x pi / 2)) (``linear_near``).

| Implemented by ``linkelf.core.signal.analog.interpolator_circuit.summing_weights``.

.. math::

   |a_Q| = x

linear weights: the later clock's (sinusoidal: sin(x pi / 2)) (``linear_far``).

| Implemented by ``linkelf.core.signal.analog.interpolator_circuit.summing_weights``.

.. math::

   \phi = \tan^{-1}\left(\frac{|a_Q|}{|a_I|}\right)

the angle of the two weights: x pi / 2 with sinusoidal ones; with linear ones off by up to 4.07 degrees, at x = 0.24 and 0.76 (``phase``).

*Pairs inside their linear range. Driven past V\* their currents carry harmonics and, by the square law, a weight that goes from sqrt(I) to I with the drive: the class solves the waveform.*

| Implemented by ``CurrentSummingInterpolator.phases_turn``.

.. math::

   A = V_{sw} \sqrt{{|a_I|}^{2} + {|a_Q|}^{2}}

the amplitude: V_sw / sqrt(2) midway with linear weights (``amplitude``).

| Implemented by ``CurrentSummingInterpolator.amplitude_v``.

.. math::

   \tau = R_D C

the output's pole (``settling``).

| Implemented by ``CurrentSummingInterpolator.tau_s``.

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C = C_L + \frac{4 \rho_{dd} g_m}{\omega_T}

the external load and one drain of each of the four pairs (``node_capacitance``).

| Implemented by ``CurrentSummingInterpolator.node_c_f``.

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   \sigma_n = \sqrt{\frac{2 k_B T}{C} \left(1 + \gamma_n g_m R_D \left(|a_I| + |a_Q|\right)\right)}

the loads and the two pairs at balance, through the pole (``noise``).

*Pairs inside their range whose g_m goes as their tail. Steered, a pair's own noise falls and its tail's comes through: the class averages both over the clock.*

| Implemented by ``CurrentSummingInterpolator.noise_rms_v``.

.. math::

   \sigma_t = \frac{\sigma_n}{2 \pi f_{clk} A}

the noise over a sinusoid's slope at its crossing (``jitter``).

| Implemented by ``CurrentSummingInterpolator.jitter_rms_s``.

Power and bias
~~~~~~~~~~~~~~

.. math::

   P = V_{DD} I_T \left(|a_I| + |a_Q|\right)

the two tails that are on; 2 I_T with all four always on (``power``).

| Implemented by ``CurrentSummingInterpolator.power_w``.

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   \frac{\frac{4 \rho_{dd}}{\omega_T} V_{sw} \sqrt{1 + \left(2 \pi f_{clk} \tau\right)^{2}}}{k_1 V^{*}} \geq \tau

the four pairs' own drains are slower than the time constant asked: more current brings larger pairs in proportion (``self_loading``).

| Refused by ``CurrentSummingInterpolator.from_response``.

Approximations and conventions
------------------------------

- The equations hold for pairs inside their linear range; the class solves any drive, period by period.
- The class also refuses an output with no headroom: the most either side carries, read off the solved currents, against a tail's V\* and the pair's steered device over it.
- The clocks are sinusoids a quarter period apart, with no error of their own.
- The output's crossing alone is asked of the buffer after it, which limits the amplitude.

Findings
--------

Where the implementing code and this entry's derivation part, or what it leaves to a later step.

- How hard the clocks drive the pairs matters as much as the weights. A pair of one width driven gently has a g_m that goes as the square root of its tail. With only the quadrant's two tails on, that bends the phase toward the quadrant's middle: sinusoidal weights then miss by up to 12.8 degrees, and near V\*, on a node of 0.2 of a period, linear ones are the straighter (0.90 steps of 128 against 1.84), their own error bending the other way. With all four pairs always on, a weight is a difference of two pairs, the bend is mostly gone and sinusoidal weights are the straighter (0.20 against 1.60), at twice the current. Well past V\* the pairs switch and the clocks' harmonics bend either.

Sources
-------

- R. Kreienkamp, U. Langmann, C. Zimmermann, T. Aoyama and H. Siedhoff, "A 10-Gb/s CMOS Clock and Data Recovery Circuit With an Analog Phase Interpolator", IEEE Journal of Solid-State Circuits, vol. 40, no. 3, pp. 736-743, 2005, section III, Eqs. 1 to 3, Figs. 3 and 4: four pairs on one load, the circular and the triangular weights (library: ``kreienkamp2005_jssc``)
- S. Palermo, "CDRs", lecture 18 of ECEN 689, High-Speed Links Circuits and Systems, Texas A&M University, 2011, slides 30 to 36: sinusoidal and linear weights, tail-current and voltage-mode summation
- E. J. Arenas et al., "A 128 Steps Phase Interpolator Implementation using Coarse and Fine Control Technique", Research Square preprint rs-4871170, 2024, Eqs. 1 to 6, Table 1, Fig. 5: the linear code's nonlinearity at 128 codes and a corrected code's (library: ``arenas2024_rs``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
