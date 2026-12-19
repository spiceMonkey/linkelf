CML latch
=========

:Key: ``latch.cml_latch``
:Family: Latch and comparator
:Status: reference: documented and checked against an independent solve; no class implements it yet
:Implemented by: none (a reference entry)

A current-mode latch: a pair tracks the input onto resistive loads while its tail is on, then a cross-coupled pair of the same size regenerates the tracked difference to a full decision. Its clock-to-Q is the tracking time plus the regeneration's log of the gain still needed; the regeneration pair's own capacitance loads the outputs in both phases, which caps its tracking bandwidth at f_T / (2 + 2 rho_dd + 3 rho_gd) at unit gain and fanout (f_T / 4.9 at rho_dd = 1, rho_gd = 0.3).

Schematic
---------

.. image:: svg/latch.cml_latch.svg
   :alt: CML latch, its schematic

Small-signal model
------------------

Each output a node of R_L and C_node = C_L + (1 + 2 rho_dd + 2 rho_gd) C_gg, C_gg = g_m / w_T: the tracking pair's drain (rho_dd), the regeneration pair's drain (rho_dd) and gate (1), and the two bridging C_gd between the outputs, which a differential signal doubles (2 rho_gd). Tracking: one pole, gain A_pre = g_m R_L, time constant tau_pre = R_L C_node. Regenerating: one unstable pole, tau_reg = C_node / (g_m - 1 / R_L) = tau_pre / (A_pre - 1). Noise: each output's R_L (4 k T / R_L) and the conducting pair's channel (4 k T gamma_n g_m).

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
   * - :math:`T_{dq}`
     - ``T_dq``
     - s
     - the clock-to-Q budget: tracking plus regeneration to a full decision (one UI in a DFE)
   * - :math:`A_{tot}`
     - ``A_tot``
     - 1
     - the total gain the latch gives in T_dq: the decision swing over the smallest input
   * - :math:`V_d`
     - ``V_d``
     - V
     - the differential swing of a full decision
   * - :math:`C_L`
     - ``C_L``
     - F
     - the loading: each output's external capacitance (the next stage)
   * - :math:`f_{3dB}`
     - ``f_3dB``
     - Hz
     - the tracking bandwidth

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
     - each device's transconductance at balance (both pairs alike)
   * - :math:`R_L`
     - ``R_L``
     - ohm
     - each load
   * - :math:`I_T`
     - ``I_T``
     - A
     - each pair's tail current, on in its own clock phase

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`A_{pre}`
     - ``A_pre``
     - 1
     - the tracking gain g_m R_L, also the regeneration pair's loop gain
   * - :math:`N_\tau`
     - ``N_tau``
     - 1
     - the tracking time in tracking time constants
   * - :math:`A_{reach}`
     - ``A_reach``
     - 1
     - the gain reached by the end of tracking, a step settled N_tau time constants
   * - :math:`N_{tot}`
     - ``N_tot``
     - 1
     - the clock-to-Q in tracking time constants
   * - :math:`\tau_{pre}`
     - ``tau_pre``
     - s
     - the tracking time constant R_L C_node
   * - :math:`\tau_{reg}`
     - ``tau_reg``
     - s
     - the regeneration time constant
   * - :math:`C_{gg}`
     - ``C_gg``
     - F
     - each device's gate capacitance g_m / w_T
   * - :math:`C_{node}`
     - ``C_node``
     - F
     - each output's capacitance to a differential signal
   * - :math:`C_{in}`
     - ``C_in``
     - F
     - each input's capacitance while tracking
   * - :math:`W`
     - ``W``
     - m
     - each device's width
   * - :math:`\sigma_n`
     - ``sigma_n``
     - V
     - the input-referred rms noise, differential
   * - :math:`\sigma_{os}`
     - ``sigma_os``
     - V
     - the input-referred rms offset of the two pairs' threshold mismatch
   * - :math:`V_{swing}`
     - ``V_swing``
     - V
     - the largest differential output, the tail fully steered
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
     - both pairs
     - small-signal, at the pairs' V\* and channel length (both pairs alike)
   * - :math:`\rho_{dd}`
     - ``rho_dd``
     - 1
     - C_dd / C_gg, the drain's own capacitance (its junction and C_gd, gate and source at AC ground) over the gate's: the drain-to-gate capacitance ratio
     - both pairs
     - at the pairs' V\*, the drain at the output's common-mode voltage
   * - :math:`\rho_{gd}`
     - ``rho_gd``
     - 1
     - C_gd / C_gg, the gate-drain (Miller) part of the gate capacitance
     - both pairs
     - at the pairs' V\*, the drain at the output's common-mode voltage
   * - :math:`\gamma_n`
     - ``gamma_n``
     - 1
     - the channel noise coefficient: the drain current noise 4 k T gamma_n g_m
     - both pairs
     - the white drain-current noise in saturation at the pairs' V\*
   * - :math:`V^{*}`
     - ``v_star``
     - V
     - 2 I_D / g_m, the inverse of the current efficiency (the overdrive of a square-law device)
     - both pairs
     - the pairs' bias at balance, I_T / g_m
   * - :math:`g_m/W`
     - ``g_m_per_w``
     - S/m
     - the transconductance per width
     - both pairs
     - at the pairs' V\* and channel length
   * - :math:`A_{VT}`
     - ``a_vt``
     - V m
     - the threshold mismatch coefficient: sigma(V_TH) = A_VT / sqrt(W L) for one device
     - both pairs
     - the threshold mismatch coefficient of the pairs' device type
   * - :math:`L`
     - ``l_ch``
     - m
     - the channel length a device is drawn at (its gate area W L sets its mismatch)
     - both pairs
     - the pairs' drawn length
   * - :math:`V_{DD}`
     - ``v_dd``
     - V
     - the supply the topology runs from
     -  
     - the latch's supply

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`A_{pre}` (``A_pre``): a higher tracking gain shortens the regeneration (A_pre - 1 sets its rate) and needs more g_m for the same tracking pole: the thesis's low-gain optimum for a DFE's first tap
- :math:`N_\tau` (``N_tau``): more tracking time constants reach more of A_pre before regenerating and leave less of T_dq for it
- :math:`V^{*}` (``v_star``): a larger V\* means smaller devices (less mismatch area is the cost) and more current for the same g_m

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   \tau_{pre} = \frac{T_{dq}}{N_{tot}}

the tracking time constant T_dq allows (``tracking_time_constant``).

.. math::

   g_m = \frac{A_{pre} C_L}{\tau_{pre} - \frac{\left(1 + 2 \rho_{dd} + 2 \rho_{gd}\right) A_{pre}}{\omega_T}}

tau_pre = (A_pre / g_m)(C_L + (1 + 2 rho_dd + 2 rho_gd) g_m / w_T) solved for g_m: the external load's share over what the self-loading leaves (``transconductance``).

.. math::

   R_L = \frac{A_{pre}}{g_m}

the load that gives A_pre (``load``).

.. math::

   I_T = g_m V^{*}

each pair's tail at its V\* (``tail``).

.. math::

   W = \frac{g_m}{g_m/W}

each device's width (``width``).

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   \tau_{pre} = R_L C_{node}

the tracking time constant (``tracking_pole``).

.. math::

   \tau_{reg} = \frac{C_{node}}{g_m - \frac{1}{R_L}}

the regeneration time constant (``regeneration``).

.. math::

   f_{3dB} = \frac{1}{2 \pi \tau_{pre}}

the tracking bandwidth (``bandwidth``).

.. math::

   T_{dq} = N_\tau \tau_{pre} + \max\left(\ln\left(\frac{A_{tot}}{A_{reach}}\right), 0\right) \tau_{reg}

tracking then regeneration to A_tot (``clock_to_q``).

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C_{gg} = \frac{g_m}{\omega_T}

each device's gate (``gate_capacitance``).

.. math::

   C_{node} = C_L + \left(1 + 2 \rho_{dd} + 2 \rho_{gd}\right) C_{gg}

each output to a differential signal: the external load, two drains, the regeneration pair's gate and the two bridging C_gd counted twice (``node_capacitance``).

.. math::

   C_{in} = \left(1 - \rho_{gd}\right) C_{gg} + \rho_{gd} C_{gg} \left(1 + A_{pre}\right)

C_gs and the Miller-multiplied C_gd of the tracking pair, read at low frequency (``input_capacitance``).

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   \sigma_n = \sqrt{\frac{2 k_B T \left(1 + \gamma_n g_m R_L\right) A_{pre}}{C_{node} \left(A_{pre} - 1\right) {A_{reach}}^{2}}}

both outputs' R_L and conducting channel, 2 k T (1 + gamma_n A_pre) / C_node on the difference while tracking, and the noise the regeneration amplifies from its start, 1 / (A_pre - 1) of that: together A_pre / (A_pre - 1) times the tracked noise, over the reached gain A_reach^2 (``noise``).

*The tracked noise is taken stationary at the end of tracking, and the regeneration's term is its limit for a long regeneration (the share 1 - exp(-2 t / tau_reg) of it taken as 1): an upper bound.*

Power and bias
~~~~~~~~~~~~~~

.. math::

   P = I_T V_{DD}

one tail on in each clock phase (``power``).

*A DFE's tap current at the outputs (the thesis's T_t1 term) belongs to the summer, not counted here.*

Large-signal law
~~~~~~~~~~~~~~~~

.. math::

   V_{swing} = I_T R_L

the tail fully steered into one load (``swing``).

Timing
~~~~~~

.. math::

   A_{reach} = A_{pre} \left(1 - e^{-N_\tau}\right)

a step tracked N_tau time constants from rest reaches that share of A_pre (``reached``).

.. math::

   N_{tot} = N_\tau + \frac{\max\left(\ln\left(\frac{A_{tot}}{A_{reach}}\right), 0\right)}{A_{pre} - 1}

T_dq in tracking time constants: N_tau tracking, then ln(A_tot / A_reach) regeneration time constants, each tau_pre / (A_pre - 1) (``time_constants``).

Mismatch
~~~~~~~~

.. math::

   \sigma_{os} = \frac{\sqrt{2} A_{VT}}{\sqrt{W L}} \sqrt{1 + \frac{1}{\left(\left(A_{pre} - 1\right) \left(1 - e^{-N_\tau}\right)\right)^{2}}}

the tracking pair's threshold difference, plus the regeneration pair's referred through the unstable balance it moves, A_pre / (A_pre - 1), and back through the reached gain A_reach (``offset``).

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   \frac{\left(1 + 2 \rho_{dd} + 2 \rho_{gd}\right) A_{pre} N_{tot}}{\omega_T} \geq T_{dq}

the latch's own capacitance alone, at A_pre, is slower than T_dq allows: no g_m reaches it (``self_loading``).

.. math::

   A_{pre} \leq 1

the cross-coupled pair's loop gain g_m R_L at or below 1 does not regenerate (``no_regeneration``).

.. math::

   A_{pre} V^{*} < V_d

the tail's full swing I_T R_L = A_pre V\* is below a full decision (``swing_below_decision``).

Approximations and conventions
------------------------------

- Both pairs the same size and current; their capacitances taken the same in both phases (a pair whose tail is off keeps its overlap and junctions but loses most of its channel's C_gs, so the tracking phase reads slow on the safe side).
- Linear about balance in both phases, as the thesis's analysis is; the regeneration's large-signal end, where one side cuts off, is in the swing only.
- The input a step held through tracking; the tracking phase starts from rest (the last decision's residue, the latch's own memory, is not modelled).
- The loads' own capacitance and the DFE's tap at the outputs are not counted.

Sources
-------

- Energy-efficient equalization circuits for high-speed wireline links, UC Berkeley technical report UCB/EECS-2016-178, appendix B: the CML latch's model, tracking onto resistive loads then regenerating through the cross-coupled pair, the devices' capacitance by its ratios to the gate's, its current and power (library: ``ucb_eecs_2016_178``)
- S. Palermo, "Electrical Links" (serial links chapter), 2011, Fig. 9.4 and its text: the receiver's regenerative latch; later, a latch's input offset and its correction (library: ``ecen721_serial_links_chapter_palermo_2011``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
