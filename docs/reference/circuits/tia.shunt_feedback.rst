Shunt-feedback TIA
==================

:Key: ``tia.shunt_feedback``
:Family: Transimpedance amplifier
:Status: built: a class or function of the package implements it, and its equations are checked against it and against an independent solve
:Implemented by: :class:`~linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia`

A voltage amplifier of DC gain A0 and one pole f_A with R_F (and C_F) from its output to its inverting input, the summing node, where the photodiode's current and every capacitance (C_T = C_PD + C_in) meet. The closed loop is a second-order low-pass whose R_T, f0 and Q follow from the circuit; from the response and C_T, the circuit follows in closed form. An output buffer's pole after the loop band-limits the whole.

**When to choose it.** The usual low-noise receiver front end: its bandwidth and its noise come from one feedback resistor and the amplifier's gain-bandwidth product.

Schematic
---------

.. image:: svg/tia.shunt_feedback.svg
   :alt: Shunt-feedback TIA, its schematic

Small-signal model
------------------

The amplifier as a voltage-controlled source -A(s) v_x, A(s) = A0 / (1 + s / w_A), of no output resistance and no input current; the summing node x loaded by C_T to ground and Y_F = 1 / R_F + s C_F to the output. With the photocurrent drawn from x, Z_T = A / (Y_F + s C_T + A Y_F). Noise: R_F's 4 k T / R_F across it, the amplifier's input current noise at x, its input voltage noise e_n in series with its input, an output-stage noise e_o at its output.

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
     - the DC transimpedance
   * - :math:`f_0`
     - ``f0``
     - Hz
     - the loop's natural frequency
   * - :math:`Q`
     - ``Q``
     - 1
     - the loop's quality factor
   * - :math:`BW`
     - ``BW``
     - Hz
     - the -3 dB bandwidth (the loop's alone, or the whole with the buffer's pole)
   * - :math:`M_{pk}`
     - ``M_pk``
     - V/V
     - the loop's peaking, its largest \|Z_T\| over R_T
   * - :math:`C_T`
     - ``C_T``
     - F
     - the loading: every capacitance at the summing node, C_PD + C_in
   * - :math:`C_{PD}`
     - ``C_PD``
     - F
     - the photodiode's part of C_T
   * - :math:`f_b`
     - ``f_b``
     - Hz
     - the output buffer's pole
   * - :math:`GBP`
     - ``GBP``
     - Hz
     - the largest gain-bandwidth product the amplifier's technology gives

The circuit
~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`R_F`
     - ``R_F``
     - ohm
     - the feedback resistor
   * - :math:`A_0`
     - ``A0``
     - V/V
     - the amplifier's DC gain
   * - :math:`f_A`
     - ``f_A``
     - Hz
     - the amplifier's pole
   * - :math:`C_F`
     - ``C_F``
     - F
     - the feedback capacitor across R_F
   * - :math:`C_{in}`
     - ``C_in``
     - F
     - the amplifier's input capacitance with its pad and layout
   * - :math:`e_n`
     - ``e_n``
     - V/sqrt(Hz)
     - the amplifier's input voltage noise, white (not drawn)
   * - :math:`i_n`
     - ``i_n``
     - A/sqrt(Hz)
     - the amplifier's input current noise, white (not drawn)
   * - :math:`I_G`
     - ``I_G``
     - A
     - a gate or bias current at the input, its shot noise 2 q I_G (not drawn)
   * - :math:`e_o`
     - ``e_o``
     - V/sqrt(Hz)
     - an output-stage voltage noise inside the loop (not drawn)
   * - :math:`g_{m,in}`
     - ``g_m_in``
     - S
     - the amplifier's input device's transconductance, its e_n (not drawn)
   * - :math:`G_b`
     - ``G_b``
     - V/V
     - the output buffer's gain

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`u`
     - ``u_q``
     - 1
     - 1 - 1 / (2 Q^2), the shape term of a second-order low-pass's -3 dB point
   * - :math:`y_b`
     - ``y_b``
     - 1
     - (BW / f0)^2 of the loop under a buffer's pole
   * - :math:`B`
     - ``B_q``
     - 1
     - R_T w0 C_T + 1 / Q, the sum of the design quadratic's roots
   * - :math:`x`
     - ``x_r``
     - 1
     - w0 R_F (C_T + C_F), the design quadratic's larger root
   * - :math:`x_s`
     - ``x_s``
     - 1
     - the design quadratic's smaller root, 1 / x: a second circuit where it exceeds G
   * - :math:`G`
     - ``G_c``
     - 1
     - R_T w0 (C_T + C_F)
   * - :math:`A_0 f_A`
     - ``GBW``
     - Hz
     - the gain-bandwidth product the response needs
   * - :math:`Z_T(s)`
     - ``Z_T``
     - ohm
     - the loop's transimpedance
   * - :math:`Z_{T,b}(s)`
     - ``Z_whole``
     - ohm
     - the whole TIA's transimpedance, the loop's and the buffer's
   * - :math:`Z_{in}(s)`
     - ``Z_in``
     - ohm
     - the pin's input impedance, what a source or a package section ends in
   * - :math:`R_{in}`
     - ``R_in``
     - ohm
     - the pin's input resistance at DC
   * - :math:`S_{R_F}`
     - ``S_RF``
     - A^2/Hz
     - R_F's noise, referred to the input
   * - :math:`S_{i_n}`
     - ``S_i``
     - A^2/Hz
     - the input current noise and the gate current's shot noise
   * - :math:`S_{e_n}`
     - ``S_en``
     - A^2/Hz
     - the input voltage noise, referred to the input
   * - :math:`S_{e_o}`
     - ``S_eo``
     - A^2/Hz
     - the output stage's noise, referred to the input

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
   * - :math:`\gamma_n`
     - ``gamma_n``
     - 1
     - the channel noise coefficient: the drain current noise 4 k T gamma_n g_m
     - the input device
     - the amplifier's input device in saturation at its V\*, white drain-current noise
   * - :math:`f_{1/f}`
     - ``f_flicker``
     - Hz
     - the 1/f corner of the drain-current noise: 4 k T gamma_n g_m (1 + f_flicker / f)
     - the input device
     - the amplifier's input device's 1/f corner at its bias and size: e_n's corner

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`C_F` (``C_F``): stated (0 by default) it fixes A0; a larger C_F needs more A0 f_A for the same response and lowers the noise gain's slope
- :math:`g_{m,in}` (``g_m_in``): sets e_n through 4 k T gamma_n / g_m: more g_m, less e_n, more C_in and power (the amplifier's own topology's)

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   u = 1 - \frac{1}{2 Q^{2}}

the shape term of the -3 dB point (``shape_term``).

| Implemented by ``natural_frequency_for_bandwidth``.

.. math::

   f_0 = \frac{BW}{\sqrt{u + \sqrt{u^{2} + 1}}}

the loop's natural frequency from its -3 dB bandwidth, with no buffer pole (``f0_from_bandwidth``).

| Implemented by ``natural_frequency_for_bandwidth``.

.. math::

   Q = \sqrt{\frac{{M_{pk}}^{2} + M_{pk} \sqrt{{M_{pk}}^{2} - 1}}{2}}

Q from the peaking (above 0 dB): the inverse of M = Q / sqrt(1 - 1 / (4 Q^2)) (``q_from_peaking``).

| Implemented by ``q_for_peaking``.

.. math::

   y_b = \frac{2 - \frac{1}{Q^{2}} + \sqrt{\left(2 - \frac{1}{Q^{2}}\right)^{2} + 4 \left(\frac{2}{1 + \left(\frac{BW}{f_b}\right)^{2}} - 1\right)}}{2}

the loop's (BW / f0)^2 so the loop times the buffer's pole is -3 dB at BW: ((1 - y)^2 + y / Q^2)(1 + (BW / f_b)^2) = 2 (``loop_under_buffer``).

*Q given (the loop's own); with the whole's peaking given the class solves Q by bisection.*

| Implemented by ``loop_under_pole``.

.. math::

   f_0 = \frac{BW}{\sqrt{y_b}}

the loop's natural frequency under the buffer's pole (``f0_under_buffer``).

| Implemented by ``loop_under_pole``.

.. math::

   B = 2 \pi f_0 R_T C_T + \frac{1}{Q}

the design quadratic x^2 - B x + 1 = 0 in x = w0 R_F (C_T + C_F), whatever C_F is (``quadratic_sum``).

| Implemented by ``ShuntFeedbackTia.from_response``.

.. math::

   x = \frac{B + \sqrt{B^{2} - 4}}{2}

its larger root, the one the closed form and the class take (``quadratic_root``).

*The roots' product is 1. Either root in the three relations that follow gives a circuit of the same R_T, f0 and Q where it exceeds G: the larger root the larger R_F, the smaller A0 and the faster core (finding 1).*

| Implemented by ``ShuntFeedbackTia.from_response``.

.. math::

   x_s = \frac{B - \sqrt{B^{2} - 4}}{2}

its smaller root, 1 / x: with it in place of x the same three relations give the second circuit (``quadratic_root_smaller``).

*A circuit where x_s > G, which with C_F = 0 is R_T w0 C_T < min(Q, 1 / Q): a low-gain loop. Where R_T w0 C_T is well above 1 (10 to 60 in the tests' designs) x_s lies below G and its A0 is negative. A co-design solver may take either root and keep the quieter.*

.. math::

   G = 2 \pi f_0 R_T \left(C_T + C_F\right)

R_T w0 (C_T + C_F) (``loop_gain_term``).

| Implemented by ``ShuntFeedbackTia.from_response``.

.. math::

   A_0 = \frac{x}{x - G} - 1

the amplifier's gain, C_F stated (``a0_from_response``).

| Implemented by ``ShuntFeedbackTia.from_response``.

.. math::

   R_F = \frac{x}{2 \pi f_0 \left(C_T + C_F\right)}

the feedback resistor (``r_f_from_response``).

| Implemented by ``ShuntFeedbackTia.from_response``.

.. math::

   f_A = \frac{x \left(x - G\right)}{2 \pi R_F \left(C_T + C_F\right)}

the amplifier's pole (``f_a_from_response``).

| Implemented by ``ShuntFeedbackTia.from_response``.

.. math::

   A_0 f_A = 2 \pi R_T \left(C_T + C_F\right) {f_0}^{2}

the gain-bandwidth A0 f_A the response needs: the transimpedance limit read the other way (``gain_bandwidth``).

| Implemented by ``ShuntFeedbackTia.gain_bandwidth_hz``.

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   Z_T(s) = \frac{A_0}{\left(1 + \frac{s}{2 \pi f_A}\right) \left(\frac{1}{R_F} + s C_F + s C_T\right) + A_0 \left(\frac{1}{R_F} + s C_F\right)}

the loop's transimpedance (``transimpedance``).

| Implemented by ``ShuntFeedbackTia.z_t``.

.. math::

   Z_{T,b}(s) = \frac{G_b Z_T(s)}{1 + \frac{s}{2 \pi f_b}}

the loop followed by the output buffer's gain and pole (``whole_transimpedance``).

| Implemented by ``OutputBuffer.response``.

.. math::

   R_T = \frac{R_F A_0}{A_0 + 1}

its DC value (``dc_transimpedance``).

| Implemented by ``ShuntFeedbackTia.dc_transimpedance_ohm``.

.. math::

   f_0 = \frac{\sqrt{\frac{\left(A_0 + 1\right) \cdot 2 \pi f_A}{R_F \left(C_T + C_F\right)}}}{2 \pi}

its natural frequency (``natural_frequency``).

| Implemented by ``ShuntFeedbackTia.natural_frequency_hz``.

.. math::

   Q = \frac{\sqrt{\left(A_0 + 1\right) \cdot 2 \pi f_A R_F \left(C_T + C_F\right)}}{1 + 2 \pi f_A R_F \left(C_T + \left(A_0 + 1\right) C_F\right)}

its Q (``quality_factor``).

| Implemented by ``ShuntFeedbackTia.q``.

.. math::

   BW = f_0 \sqrt{u + \sqrt{u^{2} + 1}}

the loop's -3 dB bandwidth (``bandwidth``).

| Implemented by ``ShuntFeedbackTia.bandwidth_hz``.

.. math::

   M_{pk} = \frac{Q}{\sqrt{1 - \frac{1}{4 Q^{2}}}}

its peaking, for Q above 1 / sqrt(2) (``peaking``).

| Implemented by ``ShuntFeedbackTia.peaking_db``.

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C_{in} = C_T - C_{PD}

the amplifier's part of the summing node (``input_capacitance_share``).

| Implemented by ``ShuntFeedbackTia.from_response``.

.. math::

   Z_{in}(s) = \frac{1}{s C_{in} + \left(\frac{1}{R_F} + s C_F\right) \left(1 + \frac{A_0}{1 + \frac{s}{2 \pi f_A}}\right)}

what the pin presents to the photodiode or a package section (C_PD is the source's) (``input_impedance``).

| Implemented by ``ShuntFeedbackTia.input_impedance``.

.. math::

   R_{in} = \frac{R_F}{A_0 + 1}

its value at DC (``input_resistance``).

| Implemented by ``ShuntFeedbackTia.input_resistance_ohm``.

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   S_{R_F} = \frac{4 k_B T}{R_F}

R_F's thermal noise, flat at the input (``noise_feedback_resistor``).

| Implemented by ``linkelf.core.noise.devices.tia_input_density``.

.. math::

   S_{i_n} = {i_n}^{2} + 2 q I_G

the input current noise, flat at the input (``noise_input_current``).

| Implemented by ``linkelf.core.noise.devices.tia_input_density``.

.. math::

   S_{e_n} = {e_n}^{2} \left(1 + \frac{f_{1/f}}{f}\right) \left|\frac{1}{R_F} + s \left(C_T + C_F\right)\right|^{2}

e_n through the noise gain: it rises as f^2 above 1 / (2 pi R_F (C_T + C_F)) (``noise_input_voltage``).

| Implemented by ``linkelf.core.noise.devices.tia_input_density``.

.. math::

   S_{e_o} = \frac{{e_o}^{2} \left|\frac{1}{R_F} + s \left(C_T + C_F\right)\right|^{2} \left|1 + \frac{s}{2 \pi f_A}\right|^{2}}{{A_0}^{2}}

e_o, divided by the amplifier's gain (``noise_output_stage``).

| Implemented by ``linkelf.core.noise.devices.tia_input_density``.

.. math::

   e_n = \sqrt{\frac{4 k_B T \gamma_n}{g_{m,in}}}

the amplifier's e_n from its input device: the channel noise 4 k T gamma_n g_m over g_m^2 (``e_n_from_g_m``).

*One input device; a differential input doubles it, a second stage adds its own over the first's gain.*

| Implemented by ``linkelf.core.noise.devices.channel_noise_v_per_rthz``.

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   B < 2

R_T w0 C_T + 1 / Q below 2: the summing node's own pole lies too far above f0 for the Q (``no_real_root``).

| Refused by ``ShuntFeedbackTia.from_response``.

.. math::

   x \leq G

the stated C_F alone holds Q below the response's (``feedback_capacitor_too_large``).

| Refused by ``ShuntFeedbackTia.from_response``.

.. math::

   2 \pi R_T \left(C_T + C_F\right) {f_0}^{2} > GBP

the response needs more gain-bandwidth than the technology's GBP: R_T above GBP / (2 pi (C_T + C_F) f0^2) (``past_the_transimpedance_limit``).

| Refused by ``ShuntFeedbackTia.from_response``.

.. math::

   f_b \leq BW

a buffer pole at or below the bandwidth takes the response to -3 dB alone (``buffer_pole_at_the_bandwidth``).

| Refused by ``loop_under_pole``.

Approximations and conventions
------------------------------

- The amplifier has one pole, no output resistance and no input current but its noise; a second pole inside the loop is not modelled.
- The summing node holds every capacitance: the photodiode at the pin with nothing between (a package between them is the pin form, Z_in with the section's own transfer).
- Its power is the amplifier's own topology's (an inverter or a multi-stage amplifier); this entry has no supply.

Findings
--------

Where the implementing code and this entry's derivation part, or what it leaves to a later step.

- The design quadratic's two roots, x and 1 / x, are each a circuit where they exceed G = R_T w0 (C_T + C_F), with the same R_T, f0, Q and A0 f_A (checked on the nodal solve). The larger root has the larger R_F, the smaller A0 and the faster core: at Q 0.6 and R_T w0 C_T 0.4, R_F 51.5 ohm, A0 0.45 and f_A 17.9 GHz (the input node's pole 15.5 GHz) against the smaller root's 30.8 ohm, 1.07 and 7.5 GHz (25.9 GHz), the core's pole then below the input node's. Input-referred, by source, the smaller root has 1.67 times the R_F noise and 2.7 to 1.8 times the e_n noise (integrated to 0.25 to 1.5 f0), the same i_n noise, and less of the output stage's e_o: 0.54, 0.65 and 0.91 times to 0.25, 0.5 and 1 f0, 1.03 times to 1.5 f0. Which is quieter depends on which source dominates. The closed form and the class take the larger root; a co-design solver may take either and keep the quieter.
- C_in and e_n are independent inputs of the class; through the amplifier's input device they are tied (C_in near g_m / omega_T, e_n^2 = 4 k T gamma_n / g_m), so they trade: the device-level amplifier.

Sources
-------

- S. Palermo, "Transimpedance Amplifiers (TIAs)", ECEN 689 Optical Interconnects Circuits and Systems, lecture 5, Texas A&M University, slides 15 to 18 (the feedback TIA, the transimpedance limit), 21 to 28 (its input-referred noise) (library: ``palermo_l5_689``)
- X. Ramus, "Transimpedance Considerations for High-Speed Amplifiers", Texas Instruments application report SBOA122, 2009, Figure 1, Equations (1) to (13) (library: ``ti_sboa122``)
- ECEN 720/721 lecture 5, "TIAs", Texas A&M University, the shunt-feedback TIA's noise and bandwidth (library: ``ecen721_lecture5_ee721_tias``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
