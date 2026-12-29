Distributed clamp
=================

:Key: ``esd.distributed``
:Family: ESD network
:Status: built: a class or function of the package implements it, and its equations are checked against it and against an independent solve
:Implemented by: :class:`~linkelf.core.signal.analog.esd_circuit.DistributedEsd`

The clamp split into N equal parts along a line of N series coils, each section a coil L_n then c_n = C_ESD / N to ground, the pad at the start; L_n = R^2 c_n, so each section's image impedance is R at low frequency. Its delay is R C_ESD and its Bragg frequency N / (pi R C_ESD).

**When to choose it.** The clamp split along a line: a match over a stated band without a coupled coil; for several inductors.

Schematic
---------

.. image:: svg/esd.distributed.svg
   :alt: Distributed clamp, its schematic

Small-signal model
------------------

C_pad at port 1, then N sections of a series coil L_n (its loss R_s in series) and a shunt c_n, R at port 2. The line's image impedance at the middle of a coil (its T-section's) is sqrt(L_n / c_n) sqrt(1 - (f / f_B)^2).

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
   * - :math:`R`
     - ``R``
     - ohm
     - the resistance the network is designed against, at port 2
   * - :math:`N`
     - ``N``
     - 1
     - the number of sections

The circuit
~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`L_n`
     - ``L_n``
     - H
     - each section's coil
   * - :math:`C_n`
     - ``C_n``
     - F
     - each section's part of the clamp
   * - :math:`f_Q`
     - ``f_Q``
     - Hz
     - the frequency the coils' Q is stated at (not drawn)
   * - :math:`R_s`
     - ``R_s``
     - ohm
     - each coil's loss resistance, in series with it (not drawn)

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`f_B`
     - ``f_B``
     - Hz
     - the sections' cutoff, the Bragg frequency
   * - :math:`t_d`
     - ``t_d``
     - s
     - the line's delay
   * - :math:`Z_{img}(f)`
     - ``Z_img``
     - ohm
     - the line's image impedance at the middle of a coil
   * - :math:`S_{coil}`
     - ``S_coil``
     - V^2/Hz
     - each coil's loss's noise, a voltage in series with it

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

- :math:`N` (``N``): more sections, a higher Bragg frequency for the same delay (2 to 8 by default)
- :math:`R` (``R``): the resistance it is designed against, a quarter to four times the termination

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C_n = \frac{C_{ESD}}{N}

the clamp split evenly (``split``).

| Implemented by ``DistributedEsd.c_section_f``.

.. math::

   L_n = R^{2} C_n

each section's image impedance R at low frequency (``coil``).

| Implemented by ``DistributedEsd.from_response``.

.. math::

   R_s = \frac{2 \pi f_Q L_n}{Q_{ind}}

each coil's loss from its Q at f_Q (``coil_loss``).

| Implemented by ``_coil_r``.

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   f_B = \frac{1}{\pi \sqrt{L_n C_n}}

where the line's image impedance falls to 0 (``bragg``).

| Implemented by ``DistributedEsd.bragg_hz``.

.. math::

   t_d = N \sqrt{L_n C_n}

the line's low-frequency delay (``delay``).

| Implemented by ``DistributedEsd.delay_s``.

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   Z_{img}(f) = \sqrt{\frac{L_n}{C_n}} \sqrt{1 - \left(\frac{f}{f_B}\right)^{2}}

the line's image impedance at the middle of a coil (its T-section's): R at low frequency, 0 at f_B (``image``).

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   S_{coil} = 4 k_B T R_s

each coil's loss, a thermal voltage in series with it: at port 2 with port 1 open, 4 k T Re Z_22 (Twiss) (``noise_coil``).

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   N < 1

a distributed clamp has a whole number of sections, 1 or more (``no_sections``).

.. math::

   C_{ESD} \leq 0

a distributed clamp splits the clamp's capacitance: it is above 0 (``nothing_to_split``).

.. math::

   R \leq 0

the network is designed against a termination above 0 (``no_termination``).

Approximations and conventions
------------------------------

- The clamp a linear capacitance, off (the networks are small-signal); its series resistance, its nonlinearity and its conduction not modelled.
- The coils' loss a constant resistance each, its value at f_Q; their mutual coupling and capacitance left out.
- The line ends in R, not in its image impedance: its input impedance ripples about R towards f_B.

Sources
-------

- B. Kleveland et al., "Distributed ESD protection for high-speed integrated circuits", IEEE EDL 21(8), 2000, the clamp split along a line of sections, each section's image impedance R

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
