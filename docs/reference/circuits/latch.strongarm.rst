StrongARM latch
===============

:Key: ``latch.strongarm``
:Family: Latch and comparator
:Status: reference: documented and checked against an independent solve; no class implements it yet
:Implemented by: none (a reference entry)

A clocked comparator with no static current: on the clock's edge the input pair discharges P and Q (amplification, a gain 2 V_TH / V\* in time 2 C_P V_TH / I_T), then the cross-coupled NMOS pair and then the PMOS pair turn on and regenerate X and Y to the rails. Its noise is set by C_P and V\*, its speed by the inverters' g_m against their own capacitance.

Schematic
---------

.. image:: svg/latch.strongarm.svg
   :alt: StrongARM latch, its schematic

Small-signal model
------------------

Amplification: P and Q are integrators of C_P discharged by the input pair, each device g_m = I_T / V\*; it lasts until P and Q have fallen by V_TH and the NMOS pair conducts. Then X and Y fall with P and Q (C_X and C_P in series carry the common-mode current) by \|V_THP\| until the PMOS pair conducts. Meanwhile, per volt of input, C_X d(X - Y) / dt = g (X - Y + P - Q) and C_P d(P - Q) / dt = -g (X - Y + P - Q) - g_m with g = g_m,r / 2: the sum's natural mode has the time constant tau_3 = C_X / (g (1 - C_X / C_P)), growing for C_X < C_P and decaying for C_X > C_P, and the input pair's differential current g_m V_in keeps forcing it. Then both cross-coupled inverters conduct, g_m,r = g_m3 + g_m5 together: C_X d(X - Y) / dt gains g (X - Y) from the PMOS pair. While the input pair still holds P and Q off ground (in saturation) they float on C_P and the regeneration's time constant is tau_4, up to twice tau_reg; once the tail's current has brought P and Q to ground it is tau_reg = C_X / g_m,r. C_X = C_L + (1 + rho_dd + 2 rho_gd) g_m,r / w_T: the inverters' drains and the other inverter's gates, the four bridging C_gd counted twice.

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
   * - :math:`\sigma_n`
     - ``sigma_n``
     - V
     - the input-referred rms noise, differential
   * - :math:`\tau_{reg}`
     - ``tau_reg``
     - s
     - the regeneration time constant of the cross-coupled inverters
   * - :math:`C_L`
     - ``C_L``
     - F
     - the loading: each output's external capacitance (the next stage)
   * - :math:`V_{in}`
     - ``V_in``
     - V
     - the smallest differential input to decide in T_dq
   * - :math:`V_d`
     - ``V_d``
     - V
     - the differential swing of a full decision
   * - :math:`f_{clk}`
     - ``f_clk``
     - Hz
     - the clock rate (its power)

The circuit
~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`C_P`
     - ``C_P``
     - F
     - the capacitance at P and at Q: the input pair's drains, the NMOS pair's sources, the reset switches and any added
   * - :math:`I_T`
     - ``I_T``
     - A
     - the tail's current in amplification, I_T / 2 a side
   * - :math:`g_m`
     - ``g_m``
     - S
     - each input device's transconductance at I_T / 2
   * - :math:`g_{m,r}`
     - ``g_mr``
     - S
     - each cross-coupled inverter's transconductance, NMOS and PMOS together
   * - :math:`W`
     - ``W``
     - m
     - each input device's width
   * - :math:`V_{tp}`
     - ``V_tp``
     - V
     - the p-channel threshold's magnitude: the vocabulary's v_th read for the PMOS pair (not drawn)

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`t_{amp}`
     - ``t_amp``
     - s
     - the amplification phase's length: P and Q fall by V_TH
   * - :math:`C_X`
     - ``C_X``
     - F
     - each output's capacitance to a differential signal
   * - :math:`A_1`
     - ``A_1``
     - 1
     - the amplification phase's gain from the input to P - Q
   * - :math:`\overline{v^2_{dev}}`
     - ``var_dev``
     - V^2
     - the input pair's noise on P - Q at the end of amplification
   * - :math:`\overline{v^2_{sw}}`
     - ``var_sw``
     - V^2
     - the reset switches' kT/C on P - Q
   * - :math:`t_x`
     - ``t_x``
     - s
     - the time X and Y take to fall by \|V_THP\|
   * - :math:`\tau_3`
     - ``tau_3``
     - s
     - the natural mode's time constant while only the NMOS pair conducts (negative where C_X > C_P: the mode decays)
   * - :math:`n_3`
     - ``n_3``
     - 1
     - that phase's length in its time constants, t_x / tau_3
   * - :math:`A_x`
     - ``A_x``
     - 1
     - the gain from the input to X - Y when the PMOS pair turns on
   * - :math:`A_{p,x}`
     - ``A_px``
     - 1
     - the gain from the input to P - Q when the PMOS pair turns on
   * - :math:`\tau_4`
     - ``tau_4``
     - s
     - the last phase's regeneration time constant while P and Q float on C_P
   * - :math:`A_4`
     - ``A_4``
     - 1
     - the last phase's growing mode on X - Y at the PMOS pair's turn-on, per volt of input
   * - :math:`t_g`
     - ``t_g``
     - s
     - the time after the PMOS pair's turn-on at which the tail's current brings P and Q to ground (infinite where their equilibrium lies above it)
   * - :math:`T_4`
     - ``T_4``
     - s
     - the last phase's length, from the PMOS pair's turn-on to the decision
   * - :math:`T_{dq}`
     - ``T_dq``
     - s
     - the clock-to-Q at V_in
   * - :math:`C_{in}`
     - ``C_in``
     - F
     - each input's capacitance in amplification
   * - :math:`\sigma_{os}`
     - ``sigma_os``
     - V
     - the input-referred rms offset of the input pair's threshold mismatch
   * - :math:`V_{swing}`
     - ``V_swing``
     - V
     - the outputs' swing
   * - :math:`P`
     - ``P``
     - W
     - the power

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
     - M3 to M6
     - small-signal, at the inverters' bias near their switching point (one figure for n and p)
   * - :math:`\rho_{dd}`
     - ``rho_dd``
     - 1
     - C_dd / C_gg, the drain's own capacitance (its junction and C_gd, gate and source at AC ground) over the gate's: the drain-to-gate capacitance ratio
     - M3 to M6
     - at the inverters' bias, the drain near the switching point
   * - :math:`\rho_{gd}`
     - ``rho_gd``
     - 1
     - C_gd / C_gg, the gate-drain (Miller) part of the gate capacitance
     - M3 to M6
     - at the inverters' bias, the drain near the switching point
   * - :math:`\gamma_n`
     - ``gamma_n``
     - 1
     - the channel noise coefficient: the drain current noise 4 k T gamma_n g_m
     - M1, M2
     - the white drain-current noise in saturation at the input pair's V\*
   * - :math:`V^{*}`
     - ``v_star``
     - V
     - 2 I_D / g_m, the inverse of the current efficiency (the overdrive of a square-law device)
     - M1, M2
     - the input pair's bias at the clock's edge, I_T / g_m
   * - :math:`V_{TH}`
     - ``v_th``
     - V
     - the threshold voltage
     - M3, M4
     - the n-channel threshold, with body effect at the NMOS pair's source
   * - :math:`g_m/W`
     - ``g_m_per_w``
     - S/m
     - the transconductance per width
     - M1, M2
     - at the input pair's V\* and channel length
   * - :math:`A_{VT}`
     - ``a_vt``
     - V m
     - the threshold mismatch coefficient: sigma(V_TH) = A_VT / sqrt(W L) for one device
     - M1, M2
     - the threshold mismatch coefficient of the input pair's device type
   * - :math:`L`
     - ``l_ch``
     - m
     - the channel length a device is drawn at (its gate area W L sets its mismatch)
     - M1, M2
     - the input pair's drawn length
   * - :math:`V_{DD}`
     - ``v_dd``
     - V
     - the supply the topology runs from
     -  
     - the latch's supply: its outputs' swing and the reset level

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`V^{*}` (``v_star``): a smaller V\* gives more gain 2 V_TH / V\* before the noisy regeneration and less noise for the same C_P, with wider input devices (more input capacitance and kick-back)
- :math:`t_{amp}` (``t_amp``): a longer amplification needs less tail current (I_T = 2 C_P V_TH / t_amp) and leaves less of the clock-to-Q for regeneration

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C_P = \frac{k_B T}{{\sigma_n}^{2}} \left(\frac{2 \gamma_n V^{*}}{V_{TH}} + \frac{{V^{*}}^{2}}{2 {V_{TH}}^{2}}\right)

the capacitance at P and Q that gives sigma_n: the input pair's integrated noise and the switches' kT/C, each over A_1^2 (``noise_capacitance``).

.. math::

   I_T = \frac{2 C_P V_{TH}}{t_{amp}}

the tail that discharges C_P by V_TH in t_amp (``tail``).

.. math::

   g_m = \frac{I_T}{V^{*}}

each input device at I_T / 2 (``transconductance``).

.. math::

   g_{m,r} = \frac{C_L}{\tau_{reg} - \frac{1 + \rho_{dd} + 2 \rho_{gd}}{\omega_T}}

tau_reg = (C_L + (1 + rho_dd + 2 rho_gd) g_m,r / w_T) / g_m,r solved for g_m,r (``regeneration_transconductance``).

.. math::

   W = \frac{g_m}{g_m/W}

each input device's width (``width``).

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   A_1 = \frac{g_m t_{amp}}{C_P}

the integrators' differential gain over t_amp: 2 V_TH / V\* (``amplification_gain``).

.. math::

   \tau_{reg} = \frac{C_X}{g_{m,r}}

the cross-coupled inverters, P and Q at AC ground (``regeneration``).

.. math::

   T_{dq} = t_{amp} + t_x + T_4

amplification, the NMOS pair's phase to the PMOS pair's threshold, then the last phase (``clock_to_q``).

*Against a transient of the four nodes with piecewise-linear devices (g_m,r / 2 times the overdrive above threshold), over 63 seeded designs with C_X scaled 0.25 to 4 times about each at 1 mV, it lies within -13 % and +12 % where the PMOS pair turns on before the decision with P and Q still above ground (within -6 % and +4 % on the tests' three designs at 1 mV and 10 uV). Where the decision comes first (A_x V_in >= V_d, C_X well below C_P) it reads long, up to +12 %; where the NMOS pair's overdrive I_T C_X / (g_m,r (C_X + C_P)) at the turn-on already exceeds V_DD - V_TH - V_tp (P and Q at ground before the PMOS pair turns on) it reads short, up to -36 %. With square-law cross-coupled devices (g_m,r at a 0.15 V overdrive) it lies within -30 % and +20 %: the form is as good as g_m,r taken as one figure.*

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C_X = C_L + \frac{\left(1 + \rho_{dd} + 2 \rho_{gd}\right) g_{m,r}}{\omega_T}

each output to a differential signal (``output_capacitance``).

.. math::

   C_{in} = \frac{g_m}{\omega_T}

the input device's gate with its drain an integrating node C_P much larger than C_gd (``input_capacitance``).

*The drain's fall of V_TH in amplification also kicks back rho_gd C_gg V_TH of charge onto the input once a decision; not in C_in.*

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   \overline{v^2_{dev}} = \frac{4 k_B T \gamma_n g_m t_{amp}}{{C_P}^{2}}

each input device's 4 k T gamma_n g_m integrated on C_P for t_amp (a one-sided density S integrates to S t / (2 C^2) a node), the two nodes' difference (``device_noise``).

.. math::

   \overline{v^2_{sw}} = \frac{2 k_B T}{C_P}

kT/C on P and on Q from the reset (``switch_noise``).

.. math::

   \sigma_n = \frac{\sqrt{\overline{v^2_{dev}} + \overline{v^2_{sw}}}}{A_1}

referred to the input by the amplification's gain (``input_noise``).

*The cross-coupled devices' noise is left out: it acts after A_1 of gain, as the source notes.*

Power and bias
~~~~~~~~~~~~~~

.. math::

   P = f_{clk} V_{DD} \left(2 C_P V_{DD} + C_X \left(V_{DD} + V_{tp}\right)\right)

every cycle P and Q are discharged to ground and the falling output too, the other output's dip of \|V_THP\| restored from the supply; the reset recharges them (``power``).

*Against a four-node transient (the piecewise-linear devices, each rolled off in triode so the nodes settle at the rails, the supply's charge integrated) it lies within -26 % and +2.2 % for C_X / C_P from 0.09 to 30: short by the crowbar current through the falling side while its PMOS is still on, which grows with C_X / C_P (a lower bound there); over where C_X is well below C_P and the losing output dips less than \|V_THP\|.*

Large-signal law
~~~~~~~~~~~~~~~~

.. math::

   V_{swing} = V_{DD}

rail to rail: one output to ground, the other held at the supply (``swing``).

Timing
~~~~~~

.. math::

   t_{amp} = \frac{2 C_P V_{TH}}{I_T}

P and Q fall by V_TH at I_T / 2 each (``amplification_time``).

.. math::

   \tau_3 = \frac{C_X}{\frac{g_{m,r}}{2} \left(1 - \frac{C_X}{C_P}\right)}

while only the NMOS pair conducts (taken as half of g_m,r): the natural mode of X - Y + P - Q, its loop gain reduced by 1 - C_X / C_P; it grows for C_X < C_P and decays for C_X > C_P (``nmos_regeneration``).

.. math::

   t_x = \frac{2 \left(C_X + C_P\right) V_{tp}}{I_T} + \frac{2 C_X C_P}{g_{m,r} \left(C_X + C_P\right)}

X and Y follow P and Q down, C_X and C_P together carrying I_T / 2 a side, after the NMOS pair's overdrive builds with the time constant C_X C_P / (g_m3 (C_X + C_P)) (``crossing_time``).

.. math::

   n_3 = \frac{t_x}{\tau_3}

the NMOS pair's phase in its natural mode's time constants (``nmos_phase_length``).

.. math::

   A_x = \frac{A_1 g_{m,r} t_x}{2 C_X} \left(\frac{e^{n_3} - 1}{n_3} + \frac{\frac{t_x}{t_{amp}} \left(e^{n_3} - 1 - n_3\right)}{{n_3}^{2}}\right)

X - Y when the PMOS pair turns on, per volt of input: the difference A_1 on P - Q carried by the natural mode, and the input pair's differential current g_m (A_1 / t_amp per C_P) still forcing it through the phase (``handed_gain``).

*At C_X = C_P exactly n_3 = 0 and the form is 0 / 0; its limit is A_1 g_m,r t_x (1 + t_x / (2 t_amp)) / (2 C_X). Past C_X = C_P the natural mode decays and X - Y grows by the forcing alone, about g_m t / (C_X - C_P) per volt.*

.. math::

   A_{p,x} = A_1 \left(e^{n_3} + \frac{\frac{t_x}{t_{amp}} \left(e^{n_3} - 1\right)}{n_3}\right) - A_x

P - Q when the PMOS pair turns on, per volt of input: the forced natural mode less what it handed to X - Y (``handed_difference``).

.. math::

   \tau_4 = \frac{4 \tau_{reg}}{2 - \frac{C_X}{C_P} + \sqrt{4 + \left(\frac{C_X}{C_P}\right)^{2}}}

both inverters conducting with P and Q floating on C_P (the input pair in saturation): the growing natural frequency of C_X dx / dt = g (2 x + p), C_P dp / dt = -g (x + p); tau_reg where C_X << C_P, 2 tau_reg where C_X >> C_P (``floating_regeneration``).

.. math::

   A_4 = \frac{\frac{1}{\tau_4} + \frac{g_{m,r}}{2 C_P}}{\frac{2}{\tau_4} - \frac{1}{\tau_{reg}} + \frac{g_{m,r}}{2 C_P}} \left(A_x + \frac{2 g_m}{g_{m,r}} + \frac{\left(\frac{1}{\tau_{reg}} - \frac{1}{\tau_4}\right) \cdot 2 C_P}{g_{m,r}} \left(A_{p,x} - \frac{4 g_m}{g_{m,r}}\right)\right)

the last phase's growing mode on X - Y from the state the NMOS phase hands it, (A_x, A_px) less the input pair's forced equilibrium (-2 g_m / g_m,r, 4 g_m / g_m,r), projected by the mode's left eigenvector (``growing_weight``).

.. math::

   t_g = \frac{2 \left(C_X + 2 C_P\right)}{g_{m,r}} \max\left(\ln\left(\frac{\frac{\frac{I_T}{g_{m,r}} \left(C_X + 2 C_P\right)}{C_X + C_P}}{\max\left(\frac{2 I_T}{g_{m,r}} - \left(V_{DD} - V_{TH} - V_{tp}\right), 0\right)}\right), 0\right)

the common mode of P and Q, from V_DD - V_TH - V_tp less the NMOS pair's overdrive I_T C_X / (g_m,r (C_X + C_P)) at the turn-on, falls toward V_DD - V_TH - V_tp - 2 I_T / g_m,r with the time constant 2 (C_X + 2 C_P) / g_m,r and reaches ground at t_g; it never does where that equilibrium is above ground (``grounding_time``).

*The common mode's two poles taken as their slower one, \|trace\| / determinant of its matrix: within 15 % of its own two-pole solve on the tests' designs.*

.. math::

   T_4 = \tau_4 \ln\left(\frac{V_d}{A_4 V_{in}}\right) - \max\left(\tau_4 \ln\left(\frac{V_d}{A_4 V_{in}}\right) - t_g, 0\right) \left(1 - \frac{\tau_{reg}}{\tau_4}\right)

growth from A_4 V_in to V_d at tau_4 while P and Q float; past t_g, with P and Q at ground, at tau_reg (``last_phase``).

Mismatch
~~~~~~~~

.. math::

   \sigma_{os} = \frac{\sqrt{2} A_{VT}}{\sqrt{W L}}

the input pair's threshold difference; the cross-coupled devices' act after A_1 of gain and are left out (``offset``).

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   \frac{1 + \rho_{dd} + 2 \rho_{gd}}{\omega_T} \geq \tau_{reg}

the inverters' own capacitance alone regenerates slower than tau_reg: no g_m,r reaches it (``self_loading``).

.. math::

   V_d > V_{DD}

a decision larger than the rail-to-rail swing (``decision_past_supply``).

Approximations and conventions
------------------------------

- The tail an ideal current I_T while P and Q fall (a clocked switch in saturation); the input devices in saturation with a constant g_m through amplification.
- C_P and C_X lumped to ground; one w_T and one set of capacitance ratios for the inverters' NMOS and PMOS, and the NMOS pair's g_m taken as half of g_m,r.
- The clock-to-Q is the sum of the phases, each linear about balance: the NMOS pair's phase, forced by the input pair's current, hands X - Y and P - Q to the last; the last grows at tau_4 while P and Q float and at tau_reg once the tail's current has brought them to ground, their common mode taken as one pole toward its equilibrium (the clock-to-Q's note gives its error against a transient).
- If C_P from the noise is below the devices' own capacitance at P, the noise is lower than asked; not refused.

Findings
--------

Where the implementing code and this entry's derivation part, or what it leaves to a later step.

- The source's Eq. 13 gives the noise on P - Q in amplification as 8 k T gamma_n g_m t / C^2. A one-sided density 4 k T gamma_n g_m on each node integrates over a window t to 4 k T gamma_n g_m t / (2 C^2) a node (the window's \|sin(pi f t) / (pi f C)\|^2 integrates to t / (2 C^2)), 4 k T gamma_n g_m t / C^2 on the difference: Eq. 13, Eq. 14 and the first term of Eq. 15 are twice this. At gamma_n = 1, V\* = 0.15 V, V_TH = 0.35 V the device term is 2 k T gamma_n V\* / (C V_TH) = 0.86 k T / C against the source's 1.71 k T / C. Confirmed independently by a frequency integral and Monte Carlo.
- The source's power, roughly (2 C_P + C_X) V_DD^2 f_CK, leaves out the other output's dip by about \|V_THP\| before the PMOS pair restores it from the supply, C_X \|V_THP\| V_DD a cycle (the term confirmed independently). With it the form is still short of a four-node transient by the crowbar current, up to 26 % at C_X = 30 C_P where the source's is 42 % short (the power relation's note).
- The source's Eq. 9 gives the NMOS pair's regeneration time constant while only it conducts as C_X / (g_m3 (1 - C_X / C_P)). Past C_X = C_P that time constant is negative: the mode decays and there is no regeneration in that phase (the sign confirmed independently). X - Y still grows then, by the input pair's current forcing P - Q (the handed gain A_x): 4.43 V_in at C_X = 7.5 C_P with A_1 = 3.5, in the four nodes' transient (in its linear limit) and in A_x. In the last phase P and Q float on C_P until the tail's current grounds them, so it regenerates at tau_4, 1.77 tau_reg there, rather than at tau_reg.

Sources
-------

- B. Razavi, "The StrongARM Latch", IEEE Solid-State Circuits Magazine, vol. 7, no. 2, pp. 12-17, 2015, Figs. 1 and 2, Eqs. 1 to 15: the four phases, the amplification gain, the regeneration time constants, the power, the offset and the input-referred noise (library: ``razavi2015_sscm_strongarm``)
- S. Palermo, "Electrical Links" (serial links chapter), 2011, Fig. 9.4 and its text: the receiver's regenerative latch; later, a latch's input offset and its correction (library: ``ecen721_serial_links_chapter_palermo_2011``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
