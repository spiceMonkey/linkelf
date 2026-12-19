Cascade of CTLE stages
======================

:Key: ``ctle.cascade``
:Family: CTLE
:Status: built: a class or function of the package implements it, and its equations are checked against it and against an independent solve
:Implemented by: :class:`~linkelf.core.signal.analog.ctle_circuit.CtleCascade`

Stages of the CTLE contract in cascade, each driving the next one's gates. Each node's capacitance is its stage's own C_L and the next stage's input C_in, counted once; the gates draw no other current, so the transfer is the stages' product.

Schematic
---------

.. image:: svg/ctle.cascade.svg
   :alt: Cascade of CTLE stages, its schematic

Small-signal model
------------------

Each stage its own small-signal model, its output node loaded by the next stage's input capacitance; no other interaction (the next stage's gate draws only that capacitance's current).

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
   * - :math:`H_1(s)`
     - ``H_1``
     - V/V
     - the first stage's transfer on its own load plus the next stage's input
   * - :math:`H_2(s)`
     - ``H_2``
     - V/V
     - the second stage's transfer on its own load
   * - :math:`C_L`
     - ``C_L``
     - F
     - the loading: the last stage's output node's capacitance (what the CTLE drives)

The circuit
~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`C_{L,1}`
     - ``C_L1``
     - F
     - the first stage's own output node capacitance
   * - :math:`C_{in,2}`
     - ``C_in2``
     - F
     - the second stage's input capacitance
   * - :math:`C_{n,1}`
     - ``C_n1``
     - F
     - the first output node's whole capacitance, C_L1 + C_in2 (not drawn: its two parts are)

Derived quantities
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 12 16 10 62

   * - Symbol
     - Name
     - Unit
     - Meaning
   * - :math:`H(s)`
     - ``H``
     - V/V
     - the cascade's transfer
   * - :math:`S_1`
     - ``S_1``
     - V^2/Hz
     - the first stage's own noise at its output
   * - :math:`S_2`
     - ``S_2``
     - V^2/Hz
     - the second stage's own noise at its output
   * - :math:`S_{out}`
     - ``S_out``
     - V^2/Hz
     - the cascade's noise at its output

Device figures
--------------

None: the entry's values are its own circuit's.

Equations
---------

From the circuit to the system level (its response)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   H(s) = H_1(s) H_2(s)

the stages' product (``transfer``).

| Implemented by ``CtleCascade.transfer``.

The loading it presents and needs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   C_{n,1} = C_{L,1} + C_{in,2}

each inner node's capacitance, each part counted once (``node_capacitance``).

| Implemented by ``CtleCascade.node_loads``.

Noise: each source and its input-referred form
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   S_{out} = S_1 \left|H_2(s)\right|^{2} + S_2

each stage's own noise through every later stage (``noise``).

| Implemented by ``linkelf.core.noise.devices.cascade_noise_sources``.

Approximations and conventions
------------------------------

- The next stage's input is a capacitance to ground; a gate's C_gs to a degenerated source is partly bootstrapped (ctle.source_degenerated_pair's C_in).

Sources
-------

- S. Palermo, "RX FIR & CTLE Equalization", ECEN 689 High-Speed Links Circuits and Systems, lecture 18, Texas A&M University, 2010, slides 11 to 15: the passive RC CTLE and the source-degenerated pair (library: ``palermo_l18_689_2010``)
- Equalization circuits' compact models built from the last stage backwards, UC Berkeley technical report UCB/EECS-2016-178, chapter 4, Eqs. 4.1 to 4.15: g_m from the gain, the pole and the self-loading ratio (library: ``ucb_eecs_2016_178``)

Every equation here was derived for the library and checked numerically; a source is where it can be read, not its proof.
