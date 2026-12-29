Circuit model library
=====================

One entry per circuit topology: its schematic, its small-signal model, the conversion equations between its system-level response and its circuit values both ways, its noise, power and limits, and the device figures it needs from a technology with the conditions to extract them at. Every equation is written once, as an expression the manual shows as LaTeX and the tests evaluate: each names the tests that check it, against an independent solve (a small-signal nodal solve, a device-level solve or a closed form derived apart) and, for a built entry, against the class that implements it. A circuit is built from its system-level response and its loading (the capacitance at the node it drives or is driven from): a transfer does not fix the impedance level, the noise needs it.

.. raw:: html

   <pre class="mermaid">
   flowchart LR
     R["the system level:&lt;br/&gt;a response and its loading"] --> S2C["from the response&lt;br/&gt;(closed forms)"]
     D["device figures&lt;br/&gt;(a technology)"] --> S2C
     S2C --> C["the circuit's values"]
     C --> C2S["its response&lt;br/&gt;(circuit to system)"]
     C --> N["its noise, power,&lt;br/&gt;loading and swing"]
     C2S -->|"round trip"| R
     S2C -.->|"no circuit gives it"| L["a refusal, with its reason"]
   </pre>


An entry is **built** when a class or function of the package implements it, **reference** when it is documented and checked but nothing implements it yet. The catalog of every entry as plain data is :download:`catalog.json <catalog.json>`, which :func:`~linkelf.core.signal.analog.circuit_model_library.registry.catalog` returns.

CTLE
----

.. list-table::
   :header-rows: 1
   :widths: 22 10 22 46

   * - Entry
     - Status
     - Implemented by
     - What it is
   * - :doc:`ctle.source_degenerated_pair`
     - built
     - :class:`~linkelf.core.signal.analog.ctle_circuit.SourceDegeneratedCtle`
     - The active CTLE: a differential pair whose sources are joined by R_S in parallel with C_S.
   * - :doc:`ctle.passive_rc`
     - built
     - :class:`~linkelf.core.signal.analog.ctle_circuit.PassiveRcCtle`
     - A passive CTLE: R1 in parallel with C1 in series with the signal, R2 in parallel with C2 to ground, in each leg.
   * - :doc:`ctle.cascade`
     - built
     - :class:`~linkelf.core.signal.analog.ctle_circuit.CtleCascade`
     - Stages of the CTLE contract in cascade, each driving the next one's gates.

Transimpedance amplifier
------------------------

.. list-table::
   :header-rows: 1
   :widths: 22 10 22 46

   * - Entry
     - Status
     - Implemented by
     - What it is
   * - :doc:`tia.shunt_feedback`
     - built
     - :class:`~linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia`
     - A voltage amplifier of DC gain A0 and one pole f_A with R_F (and C_F) from its output to its inverting input, the summing node, where the photodiode's current and every capacitance (C_T = C_PD + C_in) meet.
   * - :doc:`tia.multi_stage`
     - built
     - :class:`~linkelf.core.signal.analog.tia_circuit.MultiStageTia`
     - A shunt-feedback loop around a self-biased inverter core, then N gain stages, every device sized from the die's figures (its f_T, its capacitance ratios, its noise coefficient and its intrinsic gain).
   * - :doc:`tia.common_gate_input`
     - reference
     - none (a reference entry)
     - An open-loop TIA input: the photodiode's current enters M1's source, whose low input resistance 1 / g_m isolates the photodiode's capacitance; the current flows on to R_D, which sets the transimpedance.
   * - :doc:`tia.regulated_cascode_input`
     - reference
     - none (a reference entry)
     - A common-gate input whose gate a local booster M_B drives from the input node: the input resistance falls by 1 + g_mB R_B for the same M1, so a small M1 isolates a large photodiode capacitance.

Amplifier stage
---------------

.. list-table::
   :header-rows: 1
   :widths: 22 10 22 46

   * - Entry
     - Status
     - Implemented by
     - What it is
   * - :doc:`amplifier.source_follower`
     - reference
     - none (a reference entry)
     - A level shifter and buffer: the output follows the gate at a gain just below 1 (the body effect and r_o take it down), with an output resistance about 1 / g_m and an input capacitance mostly bootstrapped away.
   * - :doc:`amplifier.cascode`
     - reference
     - none (a reference entry)
     - A common-source device M1 under a common-gate device M2: M2 holds M1's drain nearly still, so M1's C_gd is multiplied by about 1 + g_m1 / g_m2 rather than by the stage's gain, and the output resistance rises by about g_m2 r_o2.

Peaking network
---------------

.. list-table::
   :header-rows: 1
   :widths: 22 10 22 46

   * - Entry
     - Status
     - Implemented by
     - What it is
   * - :doc:`peaking.shunt_inductive`
     - reference
     - none (a reference entry)
     - An inductor in series with a stage's load resistor: its rising impedance makes up for the falling impedance of the output node's capacitance, so the bandwidth for the same R and C grows by x(m), m = R^2 C / L, at the price of peaking for a small m.
   * - :doc:`peaking.series_inductive`
     - reference
     - none (a reference entry)
     - An inductor in series between a stage's drain node (its load resistor R and the drain's own capacitance C_1) and the load's capacitance C_2: it splits the node's capacitance so each charges in turn.

ESD network
-----------

.. list-table::
   :header-rows: 1
   :widths: 22 10 22 46

   * - Entry
     - Status
     - Implemented by
     - What it is
   * - :doc:`esd.lumped`
     - built
     - :class:`~linkelf.core.signal.analog.esd_circuit.LumpedEsd`
     - The clamp and the pad as one capacitance at the pad's node, no coil: nothing to design.
   * - :doc:`esd.series_peaking`
     - built
     - :class:`~linkelf.core.signal.analog.esd_circuit.SeriesPeakingEsd`
     - The clamp and the pad at the pad's node, a coil in series to the core's terminal: with a current into the pad and R at the far end, a second-order response of damping zeta, its L = R^2 C_A / (4 zeta^2).
   * - :doc:`esd.bridged_t_coil`
     - built
     - :class:`~linkelf.core.signal.analog.esd_circuit.BridgedTCoilEsd`
     - Two coupled coils L1 and L2 from the pad (A) to the core's terminal (B), the clamp at their centre tap (X), a bridging capacitance C_B from A to B.
   * - :doc:`esd.distributed`
     - built
     - :class:`~linkelf.core.signal.analog.esd_circuit.DistributedEsd`
     - The clamp split into N equal parts along a line of N series coils, each section a coil L_n then c_n = C_ESD / N to ground, the pad at the start; L_n = R^2 c_n, so each section's image impedance is R at low frequency.

Photodiode
----------

.. list-table::
   :header-rows: 1
   :widths: 22 10 22 46

   * - Entry
     - Status
     - Implemented by
     - What it is
   * - :doc:`photodiode.pin_equivalent_circuit`
     - built
     - :func:`~linkelf.core.signal.optical.photodetector.transit_for_total_bandwidth`
     - A PIN diode as a current source, its photocurrent R P shaped by the carriers' transit, in parallel with its junction capacitance C_PD and shunt resistance R_sh, with its series resistance R_PD to its terminals.
   * - :doc:`photodiode.surface_pin`
     - built
     - :class:`~linkelf.core.signal.optical.pin_photodiode.SurfacePin`
     - A PIN diode lit through its face: its absorber's thickness and its diameter give the photocurrent's source, its transit response and its capacitance.

Modulator port
--------------

.. list-table::
   :header-rows: 1
   :widths: 22 10 22 46

   * - Entry
     - Status
     - Implemented by
     - What it is
   * - :doc:`modulator.lumped_junction`
     - built
     - :func:`~linkelf.core.signal.optical.electrodes.junction_impedance`
     - A lumped depletion junction, C_j behind its series resistance R_s, at a port with a termination R_T across it, driven by a source of resistance R_drv.

Latch and comparator
--------------------

.. list-table::
   :header-rows: 1
   :widths: 22 10 22 46

   * - Entry
     - Status
     - Implemented by
     - What it is
   * - :doc:`latch.cml_latch`
     - reference
     - none (a reference entry)
     - A current-mode latch: a pair tracks the input onto resistive loads while its tail is on, then a cross-coupled pair of the same size regenerates the tracked difference to a full decision.
   * - :doc:`latch.strongarm`
     - reference
     - none (a reference entry)
     - A clocked comparator with no static current: on the clock's edge the input pair discharges P and Q (amplification, a gain 2 V_TH / V\* in time 2 C_P V_TH / I_T), then the cross-coupled NMOS pair and then the PMOS pair turn on and regenerate X and Y to the rails.

Driver
------

.. list-table::
   :header-rows: 1
   :widths: 22 10 22 46

   * - Entry
     - Status
     - Implemented by
     - What it is
   * - :doc:`driver.cmos_inverter`
     - reference
     - none (a reference entry)
     - A rail-to-rail inverter driving a capacitive load with no termination, as a ring modulator's junction or a short on-die line: its swing is its supply, its speed its on-resistance into the load and its own drains, its power the load's charge once per rising edge.
   * - :doc:`driver.stacked_cmos`
     - built
     - :class:`~linkelf.core.signal.analog.driver_circuit.StackedCmosDriver`
     - A cascode stack: in each half a thin-oxide switch at its rail, driven by its pre-driver over the core supply, and a thin-oxide cascode between it and the output whose gate sits at a fixed bias, so the output swings past one device's rating with every device's \|V_GS\|, \|V_GD\|, \|V_DS\| and \|V_GB\| within it: a ring modulator's driver past the core supply, up to 2 v_max - v_th.
   * - :doc:`driver.sst_segmented`
     - built
     - :class:`~linkelf.core.signal.analog.driver_ffe_circuit.SegmentedVoltageDriver`
     - A voltage-mode driver: in each half N_seg segments in parallel, each an inverter from a regulated supply V_drv and a series resistor R_s, together matching the line R_t.
   * - :doc:`driver.shunt_branch`
     - built
     - :class:`~linkelf.core.signal.analog.driver_ffe_circuit.ShuntBranchDriver`
     - A voltage-mode driver for an FFE: the segments whose taps cancel leave both rails and shunt the two outputs instead, so the output resistance still matches the line and the current falls with the output, where the conventional segmented driver's rises.
   * - :doc:`driver.current_mode`
     - built
     - :class:`~linkelf.core.signal.analog.driver_ffe_circuit.CurrentModeFfeDriver`
     - A differential pair steering its tail current I_T between two back-termination resistors R_D into the line: swing and impedance set apart (the current and the resistors), at four times a matched voltage-mode driver's static power.
   * - :doc:`driver.laser_current_steering`
     - built
     - :class:`~linkelf.core.signal.analog.laser_driver_circuit.CurrentSteeringLaserDriver`
     - A pair steers a tail between the laser and a dummy leg; a second source brings the rest of the laser's bias.
   * - :doc:`driver.laser_push_pull`
     - built
     - :class:`~linkelf.core.signal.analog.laser_driver_circuit.PushPullLaserDriver`
     - A CMOS stage drives the laser's cathode between ground and its own rail; a slow loop holds the laser's far supply where the mean current is its bias.

Equalizer summer
----------------

.. list-table::
   :header-rows: 1
   :widths: 22 10 22 46

   * - Entry
     - Status
     - Implemented by
     - What it is
   * - :doc:`summer.resistive`
     - built
     - :class:`~linkelf.core.signal.analog.summer_circuit.ResistiveSummer`
     - A DFE's summing node: a cursor pair and one hard-steered pair per tap share a resistive load a side.
   * - :doc:`summer.integrating`
     - built
     - :class:`~linkelf.core.signal.analog.summer_circuit.IntegratingSummer`
     - The same pairs with no load resistor: the node is reset to the supply, then their currents integrate on its capacitance over a window.

Phase interpolator
------------------

.. list-table::
   :header-rows: 1
   :widths: 22 10 22 46

   * - Entry
     - Status
     - Implemented by
     - What it is
   * - :doc:`interpolator.current_summing`
     - built
     - :class:`~linkelf.core.signal.analog.interpolator_circuit.CurrentSummingInterpolator`
     - Four differential pairs on the clocks at 0, 90, 180 and 270 degrees share one load; their tails are the weights that set the output's phase.
   * - :doc:`interpolator.cmos_inverter`
     - built
     - :class:`~linkelf.core.signal.analog.interpolator_circuit.CmosInterpolator`
     - Inverter segments of two neighbouring clock phases drive one node: the share on the later phase moves the crossing between them.

Receive FFE
-----------

.. list-table::
   :header-rows: 1
   :widths: 22 10 22 46

   * - Entry
     - Status
     - Implemented by
     - What it is
   * - :doc:`rx_ffe.lc_line`
     - built
     - :class:`~linkelf.core.signal.analog.rx_ffe_circuit.LcLineFfe`
     - A tapped line of constant-k sections, series coils and shunt capacitances ended in the line's impedance, with a differential pair per tap on one resistive load: the pairs' gates are part of the line's capacitance, and their tails set the weights.
   * - :doc:`rx_ffe.buffer_line`
     - built
     - :class:`~linkelf.core.signal.analog.rx_ffe_circuit.BufferLineFfe`
     - A tapped line of resistively loaded differential pairs, m equal ones a cell, whose poles are the delay, with a differential pair per tap on one resistive load.

Device figures
--------------

The one vocabulary every entry names its device figures by. Two figures the literature calls gamma are kept apart: ``rho_dd``, the drain-to-gate capacitance ratio of the compact models, and ``gamma_n``, the channel noise coefficient.

.. list-table::
   :header-rows: 1
   :widths: 8 10 7 30 30 15

   * - Symbol
     - Name
     - Unit
     - Meaning
     - Usually extracted at
     - Also called
   * - :math:`\omega_T`
     - ``omega_T``
     - rad/s
     - the transit frequency g_m / C_gg (f_T = omega_T / 2 pi)
     - small-signal, at the device's V\* and channel length, C_gg with source and drain at AC ground
     -  
   * - :math:`\rho_{dd}`
     - ``rho_dd``
     - 1
     - C_dd / C_gg, the drain's own capacitance (its junction and C_gd, gate and source at AC ground) over the gate's: the drain-to-gate capacitance ratio
     - small-signal, at the device's V\*, its channel length and its drain's mid-swing voltage
     - gamma in the compact models of UCB/EECS-2016-178, Eq. 4.3 (not the noise coefficient)
   * - :math:`\rho_{gd}`
     - ``rho_gd``
     - 1
     - C_gd / C_gg, the gate-drain (Miller) part of the gate capacitance
     - small-signal, at the device's V\*, its channel length and its drain's mid-swing voltage
     -  
   * - :math:`\rho_{ss}`
     - ``rho_ss``
     - 1
     - C_ss / C_gg, the source's own capacitance (C_gs and its junction, gate and drain at AC ground) over the gate's
     - small-signal, at the device's V\* and channel length, its source at its operating voltage
     -  
   * - :math:`\gamma_n`
     - ``gamma_n``
     - 1
     - the channel noise coefficient: the drain current noise 4 k T gamma_n g_m
     - the white drain-current noise at the device's V\* and channel length, in saturation
     - gamma, the usual name; alpha in the compact models of UCB/EECS-2016-178, Eq. 4.8
   * - :math:`f_{1/f}`
     - ``f_flicker``
     - Hz
     - the 1/f corner of the drain-current noise: 4 k T gamma_n g_m (1 + f_flicker / f)
     - the drain-current noise spectrum at the device's bias, width and length (a larger gate area lowers it)
     -  
   * - :math:`A_{v0}`
     - ``a_v0``
     - V/V
     - the intrinsic gain g_m r_o = g_m / g_ds
     - small-signal, at the device's V\*, its channel length and its drain-source voltage
     -  
   * - :math:`V^{*}`
     - ``v_star``
     - V
     - 2 I_D / g_m, the inverse of the current efficiency (the overdrive of a square-law device)
     - the device's bias; chosen by headroom (small enough) and linearity (large enough)
     -  
   * - :math:`\eta_b`
     - ``eta_b``
     - 1
     - g_mb / g_m, the body effect's share of the transconductance
     - small-signal, at the device's V\*, its channel length and its source-body voltage
     -  
   * - :math:`V_{TH}`
     - ``v_th``
     - V
     - the threshold voltage
     - at the device's channel length and its source-body voltage
     -  
   * - :math:`A_{VT}`
     - ``a_vt``
     - V m
     - the threshold mismatch coefficient: sigma(V_TH) = A_VT / sqrt(W L) for one device
     - a matched pair's measured offsets against gate area
     -  
   * - :math:`g_m/W`
     - ``g_m_per_w``
     - S/m
     - the transconductance per width
     - at the device's V\* and channel length
     -  
   * - :math:`R_{on} W`
     - ``r_on_w``
     - ohm m
     - a switch's on-resistance times its width
     - in triode near V_DS = 0, its gate at the supply, at its channel length
     - the triode resistance, which a small-signal switch and its thermal noise 4 k T / R_on read; not r_sw_w, the switching figure an edge's delay follows
   * - :math:`R_{sw} W`
     - ``r_sw_w``
     - ohm m
     - a switch's effective switching resistance times its width: the mean of V/I while it pulls its node from the rail to mid-swing, (3/4) V_DD / I_dsat to first order
     - in an inverter-discharge testbench at the device class's supply, its gate at the supply, at its channel length
     - the equivalent resistance R_eq of a gate-delay model; not r_on_w, the triode figure near V_DS = 0, some 2 to 3 times smaller
   * - :math:`C_d/W`
     - ``c_d_per_w``
     - F/m
     - a switch's drain capacitance per width (its junction and overlap)
     - at the output's mid-swing voltage, the device's channel length
     -  
   * - :math:`C_g/W`
     - ``c_g_per_w``
     - F/m
     - a logic gate's input capacitance per width
     - at the supply, the device's channel length
     -  
   * - :math:`V_{DD}`
     - ``v_dd``
     - V
     - the supply the topology runs from
     - the die's supply for that circuit
     -  
   * - :math:`V_{max}`
     - ``v_max``
     - V
     - the most voltage a device's terminals may hold for its rated lifetime
     - the technology's reliability rating for the device type
     -  
   * - :math:`Q_{ind}`
     - ``q_ind``
     - 1
     - an on-chip inductor's quality factor omega L / R_s: its series loss resistance R_s at that frequency
     - the inductor as drawn (its width, turns, metal), read at the frequency the entry names
     -  
   * - :math:`L`
     - ``l_ch``
     - m
     - the channel length a device is drawn at (its gate area W L sets its mismatch)
     - the drawn length of the device type, the one every other figure of that device is read at
     -  

Shared symbols
--------------

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`k_B`
     - ``k_B``
     - J/K
     - Boltzmann's constant, 1.380649e-23
   * - :math:`q`
     - ``q_e``
     - C
     - the elementary charge, 1.602176634e-19
   * - :math:`h`
     - ``h_P``
     - J s
     - Planck's constant, 6.62607015e-34
   * - :math:`c`
     - ``c_0``
     - m/s
     - the speed of light in vacuum, 299792458
   * - :math:`T`
     - ``T``
     - K
     - the temperature
   * - :math:`s`
     - ``s``
     - rad/s
     - the complex frequency, j omega on the frequency axis
   * - :math:`\omega`
     - ``omega``
     - rad/s
     - the angular frequency, 2 pi f
   * - :math:`f`
     - ``f``
     - Hz
     - the frequency
   * - :math:`t`
     - ``t``
     - s
     - time

.. toctree::
   :hidden:

   ctle.source_degenerated_pair
   ctle.passive_rc
   ctle.cascade
   tia.shunt_feedback
   tia.multi_stage
   tia.common_gate_input
   tia.regulated_cascode_input
   amplifier.source_follower
   amplifier.cascode
   peaking.shunt_inductive
   peaking.series_inductive
   esd.lumped
   esd.series_peaking
   esd.bridged_t_coil
   esd.distributed
   photodiode.pin_equivalent_circuit
   photodiode.surface_pin
   modulator.lumped_junction
   latch.cml_latch
   latch.strongarm
   driver.cmos_inverter
   driver.stacked_cmos
   driver.sst_segmented
   driver.shunt_branch
   driver.current_mode
   driver.laser_current_steering
   driver.laser_push_pull
   summer.resistive
   summer.integrating
   interpolator.current_summing
   interpolator.cmos_inverter
   rx_ffe.lc_line
   rx_ffe.buffer_line
