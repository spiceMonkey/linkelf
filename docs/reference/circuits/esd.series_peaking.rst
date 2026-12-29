Series coil
===========

:Key: ``esd.series_peaking``
:Family: ESD network
:Status: built: a class or function of the package implements it, and its equations are checked against it and against an independent solve
:Implemented by: :class:`~linkelf.core.signal.analog.esd_circuit.SeriesPeakingEsd`

The clamp and the pad at the pad's node, a coil in series to the core's terminal: with a current into the pad and R at the far end, a second-order response of damping zeta, its L = R^2 C_A / (4 zeta^2). Its bandwidth is 2 zeta x(zeta) times the clamp's own: 1.36 at zeta = sqrt(3) / 2, 1.41 at 1 / sqrt(2).

**When to choose it.** One coil a side, between the pad and the core: about 1.4 times the bare clamp's bandwidth from a current source; from a matched source it helps where the core holds capacitance too. The match is not restored.

Schematic
---------

.. image:: svg/esd.series_peaking.svg
   :alt: Series coil, its schematic

Small-signal model
------------------

C_A = C_ESD + C_pad from the pad's node to ground, the coil L with its loss R_s = 2 pi f_Q L / Q from there to port 2, R (and the core's capacitance) at port 2. The current into R over the current into the pad is 1 / (1 + s (R + R_s) C_A + s^2 L C_A) with the core's capacitance 0.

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
   * - :math:`C_{ESD}`
     - ``C_esd``
     - F
     - the loading: the clamp's capacitance its protection needs
   * - :math:`C_{pad}`
     - ``C_pad``
     - F
     - the loading: the pad's own capacitance, at port 1
   * - :math:`C_{core}`
     - ``C_core``
     - F
     - the loading: the core's own capacitance at port 2, held by the core
   * - :math:`R`
     - ``R``
     - ohm
     - the resistance the network is designed against, at port 2
   * - :math:`\zeta`
     - ``zeta``
     - 1
     - the response's damping, the second-order response's from the pad to the termination

The circuit
~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`L`
     - ``L``
     - H
     - the series coil
   * - :math:`f_Q`
     - ``f_Q``
     - Hz
     - the frequency the coils' Q is stated at (not drawn)
   * - :math:`R_s`
     - ``R_s``
     - ohm
     - the coil's loss resistance, in series with it (not drawn)

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`C_A`
     - ``C_A``
     - F
     - the pad's node's capacitance, the clamp's and the pad's
   * - :math:`x(\zeta)`
     - ``x_z``
     - 1
     - a second-order low pass's -3 dB frequency over its natural frequency
   * - :math:`BWX`
     - ``BWX``
     - 1
     - the bandwidth over the clamp's own, 1 / (2 pi R C_A)
   * - :math:`f_{3dB}`
     - ``f_3dB``
     - Hz
     - the -3 dB bandwidth of the current into R, lossless, the core's capacitance 0
   * - :math:`H(s)`
     - ``H``
     - A/A
     - the current into R over the current into the pad, the core's capacitance 0
   * - :math:`Z_L(s)`
     - ``Z_L``
     - ohm
     - port 2's termination, R with the core's capacitance beside it
   * - :math:`Z_{in}(s)`
     - ``Z_in``
     - ohm
     - the pad's input impedance
   * - :math:`S_{coil}`
     - ``S_coil``
     - V^2/Hz
     - the coil's loss's noise, a voltage in series with it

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
   * - :math:`Q_{ind}`
     - ``q_ind``
     - 1
     - an on-chip inductor's quality factor omega L / R_s: its series loss resistance R_s at that frequency
     - the coils
     - the coil as drawn (its width, turns and metal), at the frequency f_Q (inf: lossless)

Free variables
--------------

The choices the response and the loading leave open, a co-design pass's variables.

- :math:`\zeta` (``zeta``): a lower damping, a larger L: more bandwidth, more peaking and group-delay ripple (0.35 to 1.2 by default, L from 0.17 to 2 times R^2 C_A)

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C_A = C_{ESD} + C_{pad}

the capacitance the coil peaks (``pad_node``).

| Implemented by ``SeriesPeakingEsd.c_a_f``.

.. math::

   L = \frac{R^{2} C_A}{4 \zeta^{2}}

the damping zeta = (R / 2) sqrt(C_A / L) read the other way (``coil_from_response``).

| Implemented by ``SeriesPeakingEsd.from_response``.

.. math::

   R_s = \frac{2 \pi f_Q L}{Q_{ind}}

the coil's loss from its Q at f_Q, held at every frequency (``coil_loss``).

| Implemented by ``_coil_r``.

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   H(s) = \frac{1}{1 + s \left(R + R_s\right) C_A + s^{2} L C_A}

the current into R: C_A's share of the pad's current through the coil (``transfer``).

| Implemented by ``SeriesPeakingEsd.abcd``.

.. math::

   \zeta = \frac{R}{2} \sqrt{\frac{C_A}{L}}

the response's damping, lossless (``damping``).

.. math::

   x(\zeta) = \sqrt{1 - 2 \zeta^{2} + \sqrt{\left(1 - 2 \zeta^{2}\right)^{2} + 1}}

the second-order low pass's -3 dB point over its natural frequency (``shape``).

| Implemented by ``low_pass_bandwidth_ratio``.

.. math::

   BWX = 2 \zeta x(\zeta)

its natural frequency 2 zeta times the clamp's own pole (``extension``).

| Implemented by ``SeriesPeakingEsd.bandwidth_extension``.

.. math::

   f_{3dB} = \frac{BWX}{2 \pi R C_A}

the -3 dB bandwidth (``bandwidth``).

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   Z_L(s) = \frac{1}{\frac{1}{R} + s C_{core}}

what port 2 ends in (``termination``).

.. math::

   Z_{in}(s) = \frac{1}{s C_A + \frac{1}{R_s + s L + Z_L(s)}}

what the pad presents (``input_impedance``).

| Implemented by ``SeriesPeakingEsd.input_impedance``.

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   S_{coil} = 4 k_B T R_s

the coil's loss, a thermal voltage in series with it: at port 2 with port 1 open, 4 k T Re Z_22 (Twiss) (``noise_coil``).

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   \zeta \leq 0

a series coil's damping is above 0 and finite (``damping_not_positive``).

.. math::

   C_A \leq 0

a series coil peaks the capacitance at the pad's node: it is above 0 (``nothing_to_peak``).

.. math::

   R \leq 0

the network is designed against a termination above 0 (``no_termination``).

Approximations and conventions
------------------------------

- The clamp a linear capacitance, off (the networks are small-signal); its series resistance, its nonlinearity and its conduction not modelled.
- The coil's loss a constant resistance, its value at f_Q; its own capacitance and self-resonance, and skin effect, left out.
- The design's response read with the core's capacitance 0; the core's own capacitance at port 2 adds a pole the design does not hold.

Sources
-------

- S. Galal and B. Razavi, "Broadband ESD protection circuits in CMOS technology", IEEE JSSC 38(12), 2003, Section III, Equations (2) to (4) and (8): the T-coil's design and its centre tap's response

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
