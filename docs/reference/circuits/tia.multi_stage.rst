Multi-stage TIA over its die
============================

:Key: ``tia.multi_stage``
:Family: Transimpedance amplifier
:Status: built: a class or function of the package implements it, and its equations are checked against it and against an independent solve
:Implemented by: :class:`~linkelf.core.signal.analog.tia_circuit.MultiStageTia`

A shunt-feedback loop around a self-biased inverter core, then N gain stages, every device sized from the die's figures (its f_T, its capacitance ratios, its noise coefficient and its intrinsic gain). The TIA's input capacitance sets the core's gate and so its g_m and its noise; the stages share the gain after the loop, each sized from the last back on the input of the one after it. The loop's R_F, A0 and f_A follow by a fit on the exact network before the pin (the shunt-feedback entry's closed form where the source is a capacitance).

Schematic
---------

.. image:: svg/tia.multi_stage.svg
   :alt: Multi-stage TIA over its die, its schematic

Small-signal model
------------------

The core an inverter of transconductance g_m = omega_T C_gg, its gate's C_gs at the pin beside the fixed C_fix, its C_gd across R_F as the loop's C_F (no Miller multiplication at the pin: the loop holds the core's output), its load the first stage's input, the wiring and R_F's parasitic. Each stage a voltage gain A_s with one pole f_p into its load C_L: g_m from its gain-bandwidth by Eq. 4.4, its input C_gs + (1 + A_s) C_gd (Miller), its load resistor setting A_s below A_v0. Noise: the core's channel noise over the TIA's whole input with the excess X of published TIAs, each stage's channel and load noise, input-referred at its own input.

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
   * - :math:`R_T`
     - ``R_T``
     - ohm
     - the whole DC transimpedance, the loop's and the stages'
   * - :math:`BW`
     - ``BW``
     - Hz
     - the -3 dB bandwidth
   * - :math:`Q`
     - ``Q``
     - 1
     - the loop's quality factor
   * - :math:`C_{TIA}`
     - ``C_tia``
     - F
     - the TIA's whole input capacitance: its fixed part and its core's gate (a free variable)
   * - :math:`C_{fix}`
     - ``C_fix``
     - F
     - the input capacitance the core's size does not move: its pad and input wiring
   * - :math:`X`
     - ``X``
     - 1
     - the core's channel noise over the die's ideal: published TIAs' excess, one stated factor
   * - :math:`N`
     - ``N``
     - 1
     - the number of gain stages
   * - :math:`A_{post}`
     - ``A_post``
     - V/V
     - the stages' whole gain (a free variable)
   * - :math:`r_p`
     - ``r_p``
     - 1
     - each stage's pole over the bandwidth
   * - :math:`C_{out}`
     - ``C_out``
     - F
     - what the last stage drives
   * - :math:`C_w`
     - ``C_w``
     - F
     - each internal node's wiring
   * - :math:`C_{RF}`
     - ``C_rf``
     - F
     - R_F's parasitic at the core's output
   * - :math:`V^*`
     - ``V_st``
     - V
     - the devices' bias, g_m / I by its usual share: the design's choice, not the table's
   * - :math:`V_{DD}`
     - ``V_DD``
     - V
     - the die's chosen supply: the design's, checked against the table's class

The circuit
~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`C_{gg}`
     - ``C_gg``
     - F
     - the core's gate capacitance, C_gs and C_gd (not drawn)
   * - :math:`g_m`
     - ``g_m``
     - S
     - the core's transconductance
   * - :math:`C_F`
     - ``C_F``
     - F
     - the core's C_gd, across R_F
   * - :math:`C_{gs}`
     - ``C_gs``
     - F
     - the core's gate-source capacitance, at the pin
   * - :math:`R_F`
     - ``R_F``
     - ohm
     - the loop's feedback resistor: by a fit on the exact network before the pin, not in closed form here
   * - :math:`C_{first}`
     - ``C_first``
     - F
     - the first stage's input, or C_out with no stages: the core's load (not drawn)
   * - :math:`A_s`
     - ``A_s``
     - V/V
     - each stage's gain
   * - :math:`f_p`
     - ``f_p``
     - Hz
     - each stage's pole
   * - :math:`C_{next}`
     - ``C_next``
     - F
     - what a stage drives beside the wiring: the next stage's input, the last's C_out (not drawn)
   * - :math:`C_L`
     - ``C_L``
     - F
     - a stage's load (inside the stages' box, not drawn)
   * - :math:`g_{m,s}`
     - ``g_ms``
     - S
     - a stage's transconductance (inside the stages' box, not drawn)
   * - :math:`R_L`
     - ``R_L``
     - ohm
     - a stage's load resistor (inside the stages' box, not drawn)

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`R_{T,1}`
     - ``R_T1``
     - ohm
     - the loop's DC transimpedance, the whole's over the stages' gain
   * - :math:`C_{in}`
     - ``C_in``
     - F
     - the pin's capacitance as the loop sees it: C_fix and the core's C_gs
   * - :math:`C_{in,s}`
     - ``C_ins``
     - F
     - a stage's input capacitance
   * - :math:`C_{cl}`
     - ``C_cl``
     - F
     - the core's load other than its own drain
   * - :math:`GBW_c`
     - ``GBW_c``
     - Hz
     - the gain-bandwidth the core's g_m gives into its load: A0 f_A's bound
   * - :math:`GBW_s`
     - ``GBW_s``
     - Hz
     - the gain-bandwidth a stage's g_m gives into its load
   * - :math:`A_{tot}`
     - ``A_tot``
     - V/V
     - the stages' gain, their product
   * - :math:`f_{T,eff}`
     - ``f_Teff``
     - Hz
     - f_T over gamma_n X: where the core's noise over its whole input is the die's with X
   * - :math:`e_{n,c}`
     - ``e_nc``
     - V/sqrt(Hz)
     - the core's channel noise at its input
   * - :math:`e_{n,s}`
     - ``e_ns``
     - V/sqrt(Hz)
     - a stage's noise at its input
   * - :math:`P_c`
     - ``P_c``
     - W
     - the core's supply power
   * - :math:`P_s`
     - ``P_s``
     - W
     - a stage's supply power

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
     - every device
     - small-signal, at the devices' V\* and channel length: g_m / C_gg
   * - :math:`\rho_{dd}`
     - ``rho_dd``
     - 1
     - C_dd / C_gg, the drain's own capacitance (its junction and C_gd, gate and source at AC ground) over the gate's: the drain-to-gate capacitance ratio
     - every device
     - C_dd / C_gg at V\*: a stage's own output capacitance in its pole (Eq. 4.3)
   * - :math:`\rho_{gd}`
     - ``rho_gd``
     - 1
     - C_gd / C_gg, the gate-drain (Miller) part of the gate capacitance
     - every device
     - C_gd / C_gg at V\*: the core's C_F and a stage's Miller input
   * - :math:`\gamma_n`
     - ``gamma_n``
     - 1
     - the channel noise coefficient: the drain current noise 4 k T gamma_n g_m
     - every device
     - white drain-current noise in saturation at V\*
   * - :math:`A_{v0}`
     - ``a_v0``
     - V/V
     - the intrinsic gain g_m r_o = g_m / g_ds
     - the stages
     - g_m r_o at V\*: the ceiling on a stage's gain, its load resistor's share

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`C_{TIA}` (``C_tia``): a larger core gate lowers the core's noise over the pin's whole capacitance (capacitive matching, the optimum near C_tia at the source's capacitance at a fixed f_T) and adds to the pin's pole and the power
- :math:`A_{post}` (``A_post``): more gain after the loop lowers the loop's R_T and its R_F noise referred to the input, and adds the stages' noise, power and Miller loading
- :math:`N` (``N``): more stages lower each stage's gain and its Miller load on the one before, and add their power

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C_{gg} = C_{TIA} - C_{fix}

the core's gate: the TIA's input beside its fixed part (``core_gate``).

| Implemented by ``MultiStageTia.realize_roots``.

.. math::

   g_m = \omega_T C_{gg}

the core's transconductance from its gate (``core_g_m``).

| Implemented by ``linkelf.core.signal.analog.gain_stage.DeviceFigures.c_gg_f``.

.. math::

   C_F = \rho_{gd} C_{gg}

the core's C_gd, the loop's C_F (``core_c_f``).

| Implemented by ``linkelf.core.signal.analog.gain_stage.DeviceFigures.c_gd_f``.

.. math::

   R_{T,1} = \frac{R_T}{A_{post}}

the loop's share of the transimpedance (``front_end_r_t``).

| Implemented by ``MultiStageTia.realize_roots``.

.. math::

   A_s = {A_{post}}^{\frac{1}{N}}

each stage's gain, the stages' N-th root (``stage_gain``).

| Implemented by ``MultiStageTia.chain``.

.. math::

   f_p = r_p BW

each stage's pole (``stage_pole``).

| Implemented by ``MultiStageTia.chain``.

.. math::

   g_{m,s} = \frac{2 \pi A_s f_p C_L}{1 - \frac{\rho_{dd} A_s f_p \cdot 2 \pi}{\omega_T}}

a stage's g_m from its gain-bandwidth into its load, its own C_dd counted (UCB/EECS-2016-178, Eq. 4.4) (``stage_g_m``).

| Implemented by ``linkelf.core.signal.analog.gain_stage.DeviceFigures.g_m_for_gbw``.

.. math::

   R_L = \frac{\frac{A_s}{g_{m,s}}}{1 - \frac{A_s}{A_{v0}}}

the load resistor that sets the gain below A_v0: A_s = g_m (r_o \|\| R_L) (``stage_load_resistor``).

| Implemented by ``linkelf.core.signal.analog.gain_stage.LoadedInverterStage.r_load_ohm``.

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   GBW_s = \frac{g_{m,s}}{2 \pi \left(C_L + \frac{\rho_{dd} g_{m,s}}{\omega_T}\right)}

the gain-bandwidth a stage's g_m gives into its load (Eq. 4.2): A_s f_p back (``stage_gbw``).

| Implemented by ``linkelf.core.signal.analog.gain_stage.DeviceFigures.gbw_hz``.

.. math::

   A_{tot} = {A_s}^{N}

the stages' gain back (``stages_gain``).

| Implemented by ``GainStages.gain``.

.. math::

   GBW_c = \frac{g_m}{2 \pi \left(C_{cl} + \frac{\rho_{dd} g_m}{\omega_T}\right)}

the gain-bandwidth the core gives into its load: the loop's A0 f_A is held within it (Eq. 4.2) (``core_gbw``).

| Implemented by ``linkelf.core.signal.analog.gain_stage.DeviceFigures.gbw_hz``.

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C_L = C_{next} + C_w

a stage's load: what it drives and its node's wiring (``stage_load``).

| Implemented by ``MultiStageTia.chain``.

.. math::

   C_{in,s} = \frac{g_{m,s}}{\omega_T} \left(1 + A_s \rho_{gd}\right)

a stage's input: C_gs + (1 + A_s) C_gd, what the stage before it drives (``stage_input``).

| Implemented by ``linkelf.core.signal.analog.gain_stage.GainStage.c_in_f``.

.. math::

   C_{gs} = \left(1 - \rho_{gd}\right) C_{gg}

the core's gate less its C_gd: what the pin sees of it (``core_c_gs``).

| Implemented by ``MultiStageTia.realize_roots``.

.. math::

   C_{in} = C_{fix} + C_{gs}

the pin's capacitance as the loop sees it: C_gd is the loop's C_F, not the pin's (``pin_capacitance``).

| Implemented by ``MultiStageTia.realize_roots``.

.. math::

   C_{cl} = C_{first} + C_w + C_{RF}

the core's load beside its own drain (``core_load``).

| Implemented by ``MultiStageTia.core_load_f``.

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   e_{n,s} = \sqrt{\frac{4 k_B T}{g_{m,s}} \left(\gamma_n + \frac{1}{A_s} - \frac{1}{A_{v0}}\right)}

a stage's noise at its input, its channel and its load resistor (Eq. 4.8 single-ended) (``stage_noise``).

| Implemented by ``linkelf.core.signal.analog.gain_stage.GainStage.e_n_v_per_rthz``.

.. math::

   f_{T,eff} = \frac{\omega_T}{2 \pi \gamma_n X}

f_T over gamma_n X (``f_t_eff``).

| Implemented by ``MultiStageTia.f_t_eff_hz``.

.. math::

   e_{n,c} = \sqrt{\frac{4 k_B T}{2 \pi f_{T,eff} C_{TIA}}}

the core's channel noise over the TIA's whole input: e_n^2 C_TIA = X 4 k T gamma_n / omega_T (``core_noise``).

| Implemented by ``MultiStageTia.realize_roots``.

Power and bias
~~~~~~~~~~~~~~

.. math::

   P_s = \frac{g_{m,s} V^*}{4} V_{DD}

a stage's supply power: a quarter of g_m V\* at V_DD (``stage_power``).

| Implemented by ``linkelf.core.signal.analog.gain_stage.GainStage.power_w``.

.. math::

   P_c = \frac{g_m V^*}{4} V_{DD}

the core's supply power (``core_power``).

| Implemented by ``MultiStageTia.realize_roots``.

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   C_{TIA} \leq C_{fix}

the TIA's input leaves the core no gate beside its fixed part (``no_core_gate``).

| Refused by ``MultiStageTia.realize_roots``.

.. math::

   \frac{\rho_{dd} A_s f_p \cdot 2 \pi}{\omega_T} \geq 1

a stage's gain-bandwidth at or past f_T / rho_dd: its own drain alone holds its pole below f_p (Eq. 4.4) (``stage_past_f_t``).

| Refused by ``linkelf.core.signal.analog.gain_stage.DeviceFigures.g_m_for_gbw``.

.. math::

   A_s \geq A_{v0}

a stage's gain at or past the devices' intrinsic gain: no load resistor gives it (``stage_gain_past_a_v0``).

| Refused by ``linkelf.core.signal.analog.gain_stage.GainStage.from_response``.

Approximations and conventions
------------------------------

- The loop's R_F, A0 and f_A are not in closed form here: they follow by a fit on the exact network before the pin (the shunt-feedback entry's relations where the source is a capacitance alone), and the core's load resistor from the A0 found.
- Each stage one pole; the stages loaded by the next one's input and the wiring, their output resistance not loading the next.
- A device's capacitances in proportion to its g_m at the die's V\* (C_gg = g_m / omega_T); its current a quarter of g_m V\*.

Findings
--------

Where the implementing code and this entry's derivation part, or what it leaves to a later step.

- The pin sees C_fix and the core's C_gs; the core's C_gd sits across R_F as the loop's C_F, not Miller-multiplied at the pin (a nodal solve of the device-level core confirms it, the class's notes).

Sources
-------

- D. Patel, A. Sharif-Bakhtiar and T. Chan Carusone, a 112 Gb/s 4-PAM linear TIA with co-packaged photodiodes, IEEE Journal of Solid-State Circuits 58(3), 771-784, 2023, doi 10.1109/JSSC.2022.3218558, the inverter TIA: a self-biased inverter in the shunt-feedback loop, then inverter gain stages (library: ``patel2023_jssc_tia``)
- Equalization circuits' compact models built from the last stage backwards, UC Berkeley technical report UCB/EECS-2016-178, chapter 4, Eqs. 4.2 to 4.8: a stage's g_m from its gain-bandwidth, its capacitances and its noise from the device's f_T, C_dd / C_gg and gamma (library: ``ucb_eecs_2016_178``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
