CMOS inverter interpolator
==========================

:Key: ``interpolator.cmos_inverter``
:Family: Phase interpolator
:Status: built: a class or function of the package implements it, and its equations are checked against it and against an independent solve
:Implemented by: :class:`~linkelf.core.signal.analog.interpolator_circuit.CmosInterpolator`

Inverter segments of two neighbouring clock phases drive one node: the share on the later phase moves the crossing between them. Its linearity is set by the phases' spacing over the node's time constant and by the clocks' own edges.

**When to choose it.** Full-swing clocks in and out and no static bias, so its power goes with the rate; its linearity rests on closely spaced phases and slow edges, and its supply's noise reaches the phase (not modelled).

Schematic
---------

.. image:: svg/interpolator.cmos_inverter.svg
   :alt: CMOS inverter interpolator, its schematic

Small-signal model
------------------

A segment is a switch of resistance to a rail, so every code shows one resistance R and a source between the two clocks: tau dv/dt + v = (1 - alpha) A(t) + alpha A(t - dt), tau = R C, C the external load and both sides' n and p drains.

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
   * - :math:`\Delta t`
     - ``dt_s``
     - s
     - the spacing of the two clock phases
   * - :math:`\alpha`
     - ``alpha``
     - 1
     - the share of the segments on the later phase, 0 to 1
   * - :math:`f_{clk}`
     - ``f_clk``
     - Hz
     - the clocks' frequency
   * - :math:`C_L`
     - ``C_L``
     - F
     - the loading: the output's capacitance that is not the interpolator's own

The circuit
~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`R`
     - ``R``
     - ohm
     - the output's resistance, every segment that is on together (not drawn: the switches' own)
   * - :math:`W`
     - ``W``
     - m
     - each switch's width, one side's segments together

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`t_x`
     - ``t_x``
     - s
     - the crossing of mid-rail after the earlier edge, both edges past
   * - :math:`S_x`
     - ``S_x``
     - V/s
     - the slope at that crossing
   * - :math:`C`
     - ``C``
     - F
     - the output's whole capacitance
   * - :math:`C_{in}`
     - ``C_in``
     - F
     - one side's gates, all its segments on
   * - :math:`\sigma_n`
     - ``sigma_n``
     - V
     - the output's rms noise
   * - :math:`\sigma_t`
     - ``sigma_t``
     - s
     - the rms jitter that noise leaves at the crossing
   * - :math:`P`
     - ``P``
     - W
     - the power at a code that takes one clock alone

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
     - the segments
     - the switches' switching resistance, the mean of V/I while one pulls the node to mid-rail, n and p averaged
   * - :math:`C_d/W`
     - ``c_d_per_w``
     - F/m
     - a switch's drain capacitance per width (its junction and overlap)
     - the segments
     - the switches' drain junction and overlap at mid-swing
   * - :math:`C_g/W`
     - ``c_g_per_w``
     - F/m
     - a logic gate's input capacitance per width
     - the segments
     - the switches' gates at the supply
   * - :math:`V_{DD}`
     - ``v_dd``
     - V
     - the supply the topology runs from
     -  
     - the interpolator's supply, its output's swing

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`\tau` (``tau``): a slower node blends the two edges into a straighter phase, and crosses with less slope, so more jitter; past half a period's worth it no longer settles
- :math:`\Delta t` (``dt_s``): a closer spacing is straighter and needs more clock phases

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   R = \frac{\tau - 4 R_{sw} W C_d/W}{C_L}

what the time constant leaves after the switches' own drains, over the external load (``resistance``).

| Implemented by ``CmosInterpolator.from_response``.

.. math::

   W = \frac{R_{sw} W}{R}

each kind of switch on each side: either side can take every segment (``width``).

| Implemented by ``CmosInterpolator.width_m``.

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   t_x = \tau \ln\left(2 \left(1 - \alpha + \alpha e^{\frac{\Delta t}{\tau}}\right)\right)

the two exponentials' sum at mid-rail, for steps, from a settled rail (``crossing``).

*Where the crossing is past the later edge. Before it, t = -tau ln(1 - 1 / (2 (1 - alpha))). The class solves the periodic clocks, ramped or not, exactly.*

| Implemented by ``CmosInterpolator.phases_turn``.

.. math::

   S_x = \frac{V_{DD}}{2 \tau}

the node still half the supply from its rail, over tau (``slope``).

*Past both edges.*

| Implemented by ``CmosInterpolator.slope_v_per_s``.

.. math::

   \tau = R C

the output's pole (``settling``).

| Implemented by ``CmosInterpolator.tau_s``.

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C = C_L + 4 C_d/W W

the external load and both sides' n and p drains (``node_capacitance``).

| Implemented by ``CmosInterpolator.node_c_f``.

.. math::

   C_{in} = 2 C_g/W W

one side's n and p gates (``input_capacitance``).

| Implemented by ``CmosInterpolator.input_load_f``.

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   \sigma_n = \sqrt{\frac{k_B T}{C}}

one resistance on the node (``noise``).

| Implemented by ``CmosInterpolator.noise_rms_v``.

.. math::

   \sigma_t = \frac{\sigma_n}{S_x}

the noise over the slope at the crossing (``jitter``).

| Implemented by ``CmosInterpolator.jitter_rms_s``.

Power and bias
~~~~~~~~~~~~~~

.. math::

   P = C {V_{DD}}^{2} f_{clk}

the node's charge once a period (``power``).

*A node that settles, alpha 0. Between, the two sides fight while they disagree: the class adds it.*

| Implemented by ``CmosInterpolator.power_w``.

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   4 R_{sw} W C_d/W \geq \tau

the switches' own drains are slower than the time constant asked, at any width (``self_loading``).

| Refused by ``CmosInterpolator.from_response``.

Approximations and conventions
------------------------------

- Switch level: a segment is one resistance to a rail over the whole swing, n and p alike.
- The closed forms take steps and a node that settles in half a period; the class takes ramps and the last edge's memory.
- The clocks are evenly spaced, with no error of their own.

Findings
--------

Where the implementing code and this entry's derivation part, or what it leaves to a later step.

- Weinlader's Eq. 3.2, as printed, multiplies the current's ramp by the step's exponential; the node's response to a ramp is their convolution, (t - tau (1 - e^(-t / tau))) / t_r while it ramps, which the class uses. The conclusion drawn from it, that edges as slow as twice the spacing straighten the phase, holds.

Sources
-------

- D. K. Weinlader, "Precision CMOS Receivers for VLSI Testing Applications", PhD dissertation, Stanford University, 2001, section 3.1 and appendix A, Eq. 3.1, Figs. A.2 to A.6: two buffers on one node, their crossing and its linearity against the spacing over the time constant (library: ``weinlader_thesis``)
- S. Palermo, "CDRs", lecture 18 of ECEN 689, High-Speed Links Circuits and Systems, Texas A&M University, 2011, slides 30 to 36: sinusoidal and linear weights, tail-current and voltage-mode summation

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
