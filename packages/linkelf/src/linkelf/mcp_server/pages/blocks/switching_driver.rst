SwitchingDriver
===============

:class:`~linkelf.blocks.analog.SwitchingDriver` is in ``linkelf.blocks.analog``.

What it models
--------------

A ring modulator's driver as its circuit: a CMOS inverter, a stack of thin-oxide devices (a switch and a cascode at a
fixed bias in each half), a thick-oxide inverter or a push-pull pair whose two halves drive the junction's two ends, its output switching between its rails on its input's decisions. It
follows a :doc:`PamTransmitter <pam_transmitter>` of two levels, which keeps the jitter, and its circuit is one of the topologies of
:mod:`~linkelf.core.signal.analog.driver_circuit` over the contract
:class:`~linkelf.core.signal.analog.driver_contract.DriverCircuit`, each built from its system level (a swing
across the junction, an edge at the junction, the bit rate) and the loading its pin sees, or refused naming the limit that binds:
the device's rating (a stack holds at most :math:`2 v_\mathrm{max} - v_\mathrm{th}`), the number of devices a stack
may hold, or the edge the circuit cannot reach on that load.

It is the circuit path of the micro-ring design (``tx_driver_model="circuit"``, off by default: the design's driver is then the
system level, a :class:`~linkelf.blocks.network.TxPort` of a given output resistance, as before). The loading its pin sees is a ladder
of shunt capacitances and series branches; the transmit pad's ESD network is one of its branches whatever ``tx_esd_topology``
names, a bridged T-coil (the design's default) as one branch held exactly, its coupled coils, its bridge and the clamp at its centre
tap (:class:`~linkelf.core.signal.analog.driver_contract.TCoilBranch`). With the circuit on, the pad's network is designed with
the circuit, not against the system level's ``driver_ohm``: a T-coil is solved with the driver's width as one network,
its damping, the capacitance it compensates and the resistance it is designed against chosen within the T-coil's own bounds so the
step at the junction, through the driver's own switch-level ladder, meets the edge and, seen through the OCI's reference receiver
(the fourth-order Bessel-Thomson response TP2 is read through), settles to 1 % by 2 UI past its 50 % crossing at the least energy
per bit; a peaking coil or a distributed line at the fixed point where the circuit sized on that
network gives back the resistance and capacitance it was designed against (a lumped clamp, which no termination moves, sized
once); on the victim's lane and its neighbours' alike.

Model and equations
-------------------

**The waveform.** Each input edge's time is read to the fraction of a sample from the transmitter's samples (each sample the
waveform's mean over its interval). The output switches there, after its direction's delay, toward its rail through one pole, the
pre-driver's last stage, :math:`\tau_\mathrm{pre}`:

.. math::

   v(t) = v_\mathrm{rail} + (v(t_e) - v_\mathrm{rail})\, e^{-(t - t_e - d_\pm)/\tau_\mathrm{pre}},

and each output sample is that waveform's mean over its interval
(:func:`~linkelf.core.signal.analog.driver_contract.switching_chunk`), so with no pole and no delay the block passes its input's
edges to the bit. The rails are :math:`\pm V_\mathrm{sw}/4`: the drive into a matched load, as a
:class:`~linkelf.blocks.network.TxPort`'s waveform is, the network after it doubling it at the open circuit, so the swing across the
junction is the circuit's :math:`V_\mathrm{sw}` peak to peak at DC. The rise and fall delays :math:`d_\pm` differ by the circuit's
rise-fall skew, the pull-up's and the pull-down's strengths apart.

**The source and the ladder.** The block's ``output_port`` is the conducting half's first switch and the node at its drain
(:meth:`DriverCircuit.drive_ladder <linkelf.core.signal.analog.driver_contract.DriverCircuit.drive_ladder>`); a stack's further
switches and inner nodes are its ``rungs``, which the design puts in the section before the pin, so the section (the package's
crossing and the junction) runs at the circuit's switch-level ladder.

**The circuits.** A CMOS inverter of width W has a switch of :math:`R_\mathrm{on} = r_\mathrm{on} W^{-1} (V_{DD} - V_{th}) / (V -
V_{th})` at a stage voltage V (the square law's overdrive) and a drain capacitance :math:`2 c_d W` at its output, so the closed form
sizes W so that the Elmore delay :math:`\tau_E = \tau_\mathrm{pre} + R_\mathrm{on} (2 c_d W + C_L) + \tau_{L,\mathrm{int}}` meets the
edge, :math:`\ln 4\, \tau_E = t_{20-80}`, with :math:`C_L` the load's capacitance and :math:`\tau_{L,\mathrm{int}}` its own delay
past the pin. A stack puts in each half a switch at its rail, its gate driven over the core supply :math:`V_g`, and a
cascode between it and the pin whose gate sits at a fixed bias :math:`V_b` within :math:`V_\mathrm{sw} - v_\mathrm{max} +
v_\mathrm{th} \le V_b \le v_\mathrm{max}`, so every device holds no more than its rating across any two terminals in either state up
to :math:`V_\mathrm{sw} = 2 v_\mathrm{max} - v_\mathrm{th}`; past it a cascode whose gate moves with the output would be needed, not
built. The node a switch shares with its cascode, :math:`C_x = 2 c_d W`, swings a share :math:`s = (V_b - v_\mathrm{th}) /
V_\mathrm{sw}` of the output's swing, the pin holds :math:`C_\mathrm{out} = C_x (1 + s)`, and

.. math::

   \tau_E = \tau_\mathrm{pre} + R_\mathrm{sw} s C_x + (R_\mathrm{sw} + R_c) (C_\mathrm{out} + C_L) + \tau_{L,\mathrm{int}}

(the circuit model library's stacked driver, whose equations are this class's closed form). The exact sizing (the default in the design)
holds the topology and finds the narrowest width whose switch-level ladder's exact step response at the junction, at the
halves' mean resistance, meets the edge (:func:`~linkelf.core.signal.analog.driver_contract.edge_20_80`); on a line, where the
Elmore delay is conservative, it is the narrower. The exact edge is the time the step spends between 20 and 80 % of its final value
(:func:`~linkelf.core.signal.analog.driver_contract.time_in_band`), continuous in the width: on a line the step at the junction is a
staircase of the line's round trips, and where a stair shelves near 80 % its first crossing of 80 % jumps with the width, so a root
found on the first crossings could land on the jump. A root whose edge is not within 1 % of the target is refused. A circuit's
figures report its step's overshoot and its settling to 5 % from its 50 % crossing beside its edge
(:func:`~linkelf.core.signal.analog.driver_contract.step_shape`), and its rise and fall apart (the halves' own resistances).

**The loading.** The micro-ring design builds the load its driver sizes on from the link's own section blocks
(the design's ``ladder_of_section``): each series part a branch, each shunt capacitor a node, a line's RLGC
section as pi sections that keep its skin effect, :math:`R(f) = R_{DC} \sqrt{1 + j f / f_d}`, and its loss tangent,
:math:`G(f) = 2 \pi f C \tan\delta`; then the junction's series resistance and capacitance. Its transfer is the section's within
0.1 % to the bit rate; a lossy load's step, or one with a T-coil, is read by an inverse FFT of its transfer. A T-coil's transfer is
its exact chain matrix; at first order its coils carry no voltage and its bridge no charge, so its Elmore delay counts its centre
tap as a node between its coils' resistances. With the circuit on, the neighbour lanes drive
from the same circuit (their own blocks, or the circuit's port, rungs, pre-driver pole and mean delay in a ring taken by its
response). A push-pull pair drives
each end of the junction from its own side (each side a half circuit: :math:`R_j / 2` and :math:`2 C_j`), twice the swing of one
side across the junction, its skew cancelling.

Knobs
-----

.. block-knobs: SwitchingDriver

.. list-table::
   :header-rows: 1
   :widths: 16 8 14 22 40

   * - Field
     - Unit
     - Default
     - Range
     - Meaning
   * - ``name``
     - —
     - required
     - unique in the link
     - Block name.
   * - ``timebase``
     - —
     - required
     - :class:`~linkelf.core.types.TimeBase`
     - The engine grid.
   * - ``circuit``
     - —
     - ``None``
     - a :class:`~linkelf.core.signal.analog.driver_contract.DriverCircuit`; refused otherwise
     - Its circuit: swing, large-signal path (pole, skew), source port and rungs.
   * - ``input_levels_v``
     - V
     - ``(-0.5, 0.5)``
     - rising, low first
     - The transmitter's two levels.
   * - ``output_scale``
     - —
     - ``1.0``
     - 0 or more
     - Its output's levels as a share of its rails; :meth:`~linkelf.blocks.analog.SwitchingDriver.small_signal` sets it for a
       small-signal pass of what follows it.
   * - ``output_port``
     - —
     - derived
     - —
     - The :class:`~linkelf.blocks.network.TxPort` of the circuit's first switch and first node.

Noise
-----

None drawn. The junction's :math:`k T / C_j` (:func:`~linkelf.core.noise.devices.driver_junction_noise_v2`), some 70 dB below the
swing, is a figure of the circuit (``noise_v_rms``), not a source. A supply's tone moves the edges, not the levels: the circuit's
supply sensitivity (the exact latency's change per volt of the switches' gate supply) is a reported figure, and with no clock
path's circuit the tone is not modelled, the transmitter's periodic jitter a stated number at both levels.

Engine views
------------

**Time-domain engine (process view).** A two-level waveform in, its output waveform in V out, at the grid's rate. The state carries
the level, the last edge's time and value, and the edges still to come past the chunk's end, so the output does not depend on how
the run is cut into chunks.

**Statistical engine.** The output is its rails whatever its input's size: its stage is its curve,
:meth:`~linkelf.blocks.analog.SwitchingDriver.rails` (the rail it settles at for an input held, on either side of the input's
midpoint), which is not linear, so no pulse response describes it and a walk refuses a link that holds it, naming it, as it refuses
every curve that is not linear. There is no linear view, and the curve is the circuit's own: it cannot be replaced
(``curve_slot`` False).

.. list-table::
   :header-rows: 1
   :widths: 22 30 24 24

   * - Setting
     - ``process``
     - ``linear()``
     - Statistical engine
   * - ``circuit``
     - Its swing, pole, skew; its port and rungs in the section.
     - None.
     - Refused.
   * - ``input_levels_v``
     - Where its input's edges are read.
     - None.
     - Refused.

Loop and modes
--------------

No loop drives it. A design that reads its link's small-signal pulse (the sampler's phase at the pulse's peak) takes the small
swing at the driver's output, :meth:`~linkelf.blocks.analog.SwitchingDriver.small_signal`, its input at full swing: a limiting
driver's input at a small swing would not switch it as a decision does. The micro-ring design chooses it with ``tx_driver_model`` (``"system"``, the default, or ``"circuit"``), the
topology with ``tx_driver_topology`` (``"push-pull"`` by default, its sides ``tx_driver_side``, ``"stack"`` by default) and the sizing with ``driver_sizing`` (``"exact"`` or ``"closed form"``).

Relation to the standard
------------------------

The standards hold no driver. The design's edge target, ``driver_edge_s``, is derived from the transmitter's transition time limit
of the interface it is judged against, less the reference receiver's and the ring's own edges in root sum square. The micro-ring
design's 3D crossing takes a faster target by default, 10 ps against the derived 12.3 ps: there the least-energy driver sized to
the derived target misses the interface's TDEC limit at TP2.

Validation
----------

- Tests: the block alone and its circuits: the ladder's transfer and Elmore delay
  against a nodal solve, a lossy ladder against its closed form and its step by FFT against the state space's, its step and
  edges against an ODE integration, the edge continuous where the first crossings jump, the design's loading against the link's
  section to the bit rate, the neighbours driven by the victim's circuit; the exact sizing's edge within 1 % of its target and its
  width's direction with the edge and the load, a root on a jump refused; the stack's closed form against the circuit model library's
  relation; round trips of swing, output resistance and edge in both sizings;
  each refusal; the energy against a transient integration of the supply's charge; the skew against the difference of two edges'
  50 % times; the supply sensitivity against the square law; k T / C; the switching path against a quadrature of its waveform and
  across chunks; a time-domain link of the driver alone (the junction's swing, an isolated edge against the exact ladder); the
  statistical refusal; the design's jitter rows once each, their warning and their report.

Not modelled
------------

From the docstring: noise of its own, a supply's tone (its sensitivity reported only), more than two levels, a Tx FFE (a segmented driver), the
pull-up's and pull-down's slopes apart (only their delays). Source-series-terminated and current-mode drivers are not among the
topologies (their swing into a ring's junction, an open load, is not theirs to set).

Example
-------

>>> from linkelf.core.types import TimeBase
>>> from linkelf.blocks import SwitchingDriver
>>> from linkelf.core.signal.analog.driver_contract import DeviceClass, DriveLoad, DriverResponse
>>> from linkelf.core.signal.analog.driver_circuit import StackedCmosDriver
>>> core = DeviceClass("core", "thin", 0.8, 0.88, 0.25, 600e-6, 1.0e-9, 0.8e-9, 1.1e-9, 18e-9)
>>> c = StackedCmosDriver.from_response(DriverResponse(1.4, 16e-12, 53.125e9), DriveLoad((30e-15, 15e-15), (60.0,)), core)
>>> d = SwitchingDriver("drv", TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32), c)
>>> c.n, d.levels_v, len(d.rungs)
(2, (-0.35, 0.35), 1)
