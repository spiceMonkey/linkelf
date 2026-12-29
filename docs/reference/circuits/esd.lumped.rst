Lumped clamp
============

:Key: ``esd.lumped``
:Family: ESD network
:Status: built: a class or function of the package implements it, and its equations are checked against it and against an independent solve
:Implemented by: :class:`~linkelf.core.signal.analog.esd_circuit.LumpedEsd`

The clamp and the pad as one capacitance at the pad's node, no coil: nothing to design. The reference the other topologies' bandwidth extensions are read against, the pad's own pole with R.

**When to choose it.** The protection alone, with nothing to hide its capacitance: the reference the others are measured against.

Schematic
---------

.. image:: svg/esd.lumped.svg
   :alt: Lumped clamp, its schematic

Small-signal model
------------------

A shunt capacitance C_A = C_ESD + C_pad on the leg, port 1 and port 2 one node; with R and the core's capacitance at port 2 the pad's node sees a single pole.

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

The circuit
~~~~~~~~~~~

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
     - the clamp and the pad as one capacitance (not drawn: C_ESD and C_pad)

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`f_{3dB}`
     - ``f_3dB``
     - Hz
     - the -3 dB bandwidth of the current into R
   * - :math:`BWX`
     - ``BWX``
     - 1
     - the bandwidth over the clamp's own, 1 / (2 pi R C_A)
   * - :math:`Z_{in}(s)`
     - ``Z_in``
     - ohm
     - the pad's input impedance with R and the core's capacitance at port 2
   * - :math:`S_n`
     - ``S_n``
     - A^2/Hz
     - the network's own noise current at the pad

Device figures
--------------

None: the entry's values are its own circuit's.

Equations
---------

From the system level to the circuit (the from-response design)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C_A = C_{ESD} + C_{pad}

the clamp and the pad together (``shunt``).

| Implemented by ``LumpedEsd.c_f``.

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   f_{3dB} = \frac{1}{2 \pi R \left(C_A + C_{core}\right)}

one pole: the whole node's capacitance with R (``bandwidth``).

.. math::

   BWX = 1

no extension: the reference the others are read against (``extension``).

| Implemented by ``LumpedEsd.bandwidth_extension``.

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   Z_{in}(s) = \frac{1}{\frac{1}{R} + s \left(C_A + C_{core}\right)}

the node's impedance (``input_impedance``).

| Implemented by ``LumpedEsd.input_impedance``.

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   S_n = 0

a lossless capacitance adds no noise: its two-port's real part is 0 (``noise``).

Limits
------

Where no circuit of the topology gives the response: each condition is true where it is refused.

.. math::

   R \leq 0

the network is designed against a termination above 0 (``no_termination``).

.. math::

   \min\left(C_{ESD}, C_{pad}, C_{core}\right) < 0

a capacitance of the specification is 0 or more (``negative_capacitance``).

Approximations and conventions
------------------------------

- The clamp a linear capacitance, off (the networks are small-signal); its series resistance, its nonlinearity and its conduction not modelled.
- The pad's node one node: the wire between the pad and the core no length.

Sources
-------

- S. Galal and B. Razavi, "Broadband ESD protection circuits in CMOS technology", IEEE JSSC 38(12), 2003, Section III, Equations (2) to (4) and (8): the T-coil's design and its centre tap's response

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
