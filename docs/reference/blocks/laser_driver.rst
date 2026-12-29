LaserDriver
===========

:class:`~linkelf.blocks.analog.LaserDriver` is in ``linkelf.blocks.analog``.

What it models
--------------

What drives a directly modulated laser, as its circuit. A laser is a load of its own kind: it carries a bias all the time, takes its modulation as a current, and its voltage follows a curve. A 1060 nm micro-VCSEL of
312 ohm asks for 1.06 V of swing to change its current by 3.4 mA, more than one device of a core supply holds. So the two questions are whether a circuit can give the swing at all, and how fast it is into such a load.

There are two circuits behind one contract (:class:`~linkelf.core.signal.analog.laser_driver_contract.LaserDriverCircuit`), each derived from the swing, the bias and the edge asked on the laser itself and
its package, or refused with the number that stops it:

- **current steering** (:class:`~linkelf.core.signal.analog.laser_driver_circuit.CurrentSteeringLaserDriver`): a pair steers a tail through the laser or through a dummy leg, and a second source brings the rest of the bias;
- **push-pull** (:class:`~linkelf.core.signal.analog.laser_driver_circuit.PushPullLaserDriver`): a CMOS stage drives the laser's cathode between ground and its own rail, the anode on a supply a slow loop lifts to where the
  mean current is the bias.

Model and equations
-------------------

**The load.** :class:`~linkelf.core.signal.analog.laser_driver_contract.LaserLoad` reads any laser's law: its voltages :math:`V_{lo}` and :math:`V_{hi}` at the two levels, its slope :math:`R_d` and its capacitance. The settled levels are
exact, from the curve; only the speed is taken from the slope. The package (:class:`~linkelf.core.signal.analog.laser_driver_contract.LaserPackage`) is a pad at the driver's end, a series :math:`r` and :math:`L`, and a
capacitance at the laser's. :math:`D = V_{hi} - V_{lo} + r I_m` is the swing at the output.

**Current steering.** :math:`I_T = I_m + D G`, with :math:`G` the back termination and the devices' own conductance across the output, and a supply :math:`V_{hi} + r I_{hi} + V_f` with :math:`V_f` the headroom of the tail, the steered device and
the cascodes. The dummy leg stands on :math:`V_f` alone. A swing past one core device's rating takes a thick-oxide cascode, whose drains slow the output, or two core ones that share it: the upper one, its gate a full drive above its source, is
a switch with a small drop in the bright level, and in the dim one its source rises until it is cut off. Of the stacks that hold their voltages the least power is taken, and of two alike the faster.

**Push-pull.** The laser's whole current goes through the stage. In the bright level the pull-down sinks :math:`I_{hi}` with the output at :math:`V_x`; in the dim one :math:`I_{lo}` flows into the rail, so the output stands :math:`V_y` above it, and that is what the
devices hold. The widths are what carries those currents at those voltages by the devices' law (:class:`~linkelf.core.signal.analog.laser_driver_circuit.SwitchLaw`: triode, velocity saturation, the channel's length, from a device table's figures):

.. math::

   V_S = V_{hi} + r I_{hi} + V_x, \qquad V_{sw} = V_x + D - V_y, \qquad W_n = \frac{I_{hi}}{j(V_x)}, \qquad W_p = \frac{I_{lo}}{j(V_y)}.

:math:`V_x` and :math:`V_y` are free, and the least power that meets the edge asked chooses them, over the ones whose pull-down can give twice the bright current as an edge starts (``reserve``). A width or a rail that cannot carry a level is refused with
the current it can. Two things to provide for: **the rail has to sink current**, half the dim level's on average, and the upper pre-driver runs between it and **a second, low rail** a gate drive below.

**The speed.** With :math:`C_1` at the driver's end and :math:`C_2` at the laser's, and :math:`R` the port's resistance, a step of the laser's current has the first moment

.. math::

   \tau = C_1 \big(R \parallel (r + R_d)\big) + C_2 \big(R_d \parallel (r + R)\big) + \frac{L}{R + r + R_d},

and the edge of one pole, :math:`\ln 4\,\tau`, is the closed form an edge is asked by. It is on the slow side, most of all behind a bond wire; the exact edge of the network is among the figures. A steering stage with no termination has
:math:`R` in the kilohms, so the laser's own :math:`R_d` discharges everything, and its speed hangs on the laser's capacitance, which for the 1060 nm micro-VCSEL is assumed.

**What the devices hold.** Each device's largest voltage at the two levels is held to its rating against its own rail. ``hold_a`` is the current the laser must carry before a steering stage's supply is up, so that nothing is overstressed at start-up.

**In a run.** The block follows a two-level :class:`~linkelf.blocks.transmitter.PamTransmitter`, which keeps the jitter. Each edge switches the output through one pole, the pre-driver's last stage and a steering stage's inner node together. The
rest, the port, the package and the junction, is solved with the laser: :meth:`~linkelf.blocks.analog.LaserDriver.laser_port` gives the :doc:`Vcsel <vcsel>` after it what it takes. A push-pull stage's port has one resistance, the mean of what its two halves
show at their own levels.

**How good that is.** A transistor is not a resistance, so both stages were stepped at transistor level with the package and the laser. Over the 96 sizings the record keeps, the port's
light follows the transistors' within 2 to 8 % rms of its swing. Its eye opening lies from 7 points below theirs to 4 above for a push-pull stage, and from 6 below to 2 above for a steering one; at 3.4 mA through a bump it reads 71 % where the transistors
give 72, and 81 % where they give 79. It flatters a pull-down with little in reserve: by 2 points at 2.3 times the bright current, 7 at 1.9 and 28 at 1.4, which is why twice is asked.

Side by side
~~~~~~~~~~~~

The 1060 nm micro-VCSEL at 5 mA, 32 Gb/s, an example device table: 3.4 mA of swing is 4.0 dB of extinction ratio, 2.6 mA 3.0 dB. Each stage takes its own best sizing: the steering one its termination, its coil and its cascodes, the push-pull one its widths and its rail;
each is shown at its widest eye and at the least power within 3 points of it. Openings are the transistor-level transient's, the worst case of a PRBS11 over the settled swing with no noise, at 40 fF of laser capacitance and in brackets
from 0 to 60 fF.

.. list-table::
   :header-rows: 1
   :widths: 8 21 31 8 13 13 6

   * - Swing (mA)
     - Stage
     - Sizing (bump)
     - Supply (V)
     - Opening, bump
     - Opening, wire
     - pJ/bit
   * - 3.4
     - Push-pull, widest eye
     - stack, 45 and 11 um, rail 0.98 V
     - 3.79
     - 72 % (70 to 76)
     - 81 % (79 to 81)
     - 0.63
   * - 3.4
     - Push-pull, least power near it
     - stack, 38 and 10 um, rail 0.99 V
     - 3.81
     - 72 % (70 to 76)
     - 80 % (78 to 80)
     - 0.63
   * - 3.4
     - Steering, widest eye
     - 50 ohm and 300 pH, two core cascodes
     - 4.47
     - 81 % (79 to 82)
     - 83 % (82 to 85)
     - 1.43
   * - 3.4
     - Steering, least power near it
     - 75 ohm and 600 pH, two core cascodes
     - 4.47
     - 79 % (79 to 80)
     - 81 % (81 to 83)
     - 1.13
   * - 2.6
     - Push-pull, widest eye
     - stack, 42 and 20 um, rail 0.80 V
     - 3.67
     - 76 % (75 to 79)
     - 84 % (80 to 84)
     - 0.60
   * - 2.6
     - Push-pull, least power near it
     - inverter, 37 and 3 um, rail 0.37 V
     - 3.63
     - 74 % (74 to 79)
     - 83 % (80 to 83)
     - 0.58
   * - 2.6
     - Steering, widest eye
     - 50 ohm and 300 pH, a core cascode
     - 4.25
     - 84 % (83 to 85)
     - 86 % (84 to 86)
     - 1.08
   * - 2.6
     - Steering, least power near it
     - 50 ohm and 300 pH, a core cascode
     - 4.25
     - 84 % (83 to 84)
     - 84 % (82 to 85)
     - 1.08

**The steering stage opens wider, by 7 to 10 points through a bump and 1 to 2 through a wire, for 1.6 to 2.3 times the power**; the laser itself takes 0.52 pJ/bit of each at 3.4 mA. It has a coil to choose, which the push-pull stage has not. Edges
may pass a device's rating by up to 10 % for some picoseconds in either stage, and larger coils that ask for more are left out. Read with the laser's response in electrical dB (``micro_1060nm_3um_electrical``) both open further, 89 and 96 % at 3.4 mA through a bump.

Without a termination a steering stage opens 16 % at 0.75 pJ/bit. Three things a designer would add to it are not modelled: a pulse of one unit interval at each edge, which an ideal 2 mA one would take from 16 to 50 % and from 74 to 79 % with
75 ohm and 300 pH, its own power not counted; an active termination; and a pull-up beside the pair.

The current switched straight through the junction would open 82 %. A 0.4 nH bond wire opens these eyes further than a 10 pH bump, since it peaks the response of one lane alone; what a wire costs an array, coupling to its neighbours and a shared return,
is not modelled.

Knobs
-----

.. block-knobs: LaserDriver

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
     - a :class:`~linkelf.core.signal.analog.laser_driver_contract.LaserDriverCircuit`; required
     - Its circuit, built by a topology's ``from_response``.
   * - ``input_levels_v``
     - V
     - ``(-0.5, 0.5)``
     - rising, low first
     - The transmitter's two levels, the high one for more light.
   * - ``circuit_noise``
     - —
     - ``True``
     - ``True`` or ``False``
     - Draw the circuit's own noise. A knob.

Noise
-----

As a current at the output (:func:`~linkelf.core.noise.devices.laser_driver_noise_a2_per_hz`): the tail's channel noise while the tail goes through the laser, the bias source's, and a termination's or a push-pull stage's :math:`4kT/R`. It is drawn at each
level's own density and declared at their mean. :meth:`~linkelf.core.signal.analog.laser_driver_contract.LaserDriverCircuit.rin_added` puts it beside the laser's own RIN: on the micro-VCSEL a terminated steering stage adds 6 to 8 % of the laser's
own noise in amplitude, a push-pull stage 2 to 3 %. The references and the supplies are taken as quiet.

Engine views
------------

**Time-domain engine (process view).** A two-level ``"waveform"`` chunk in V in; a ``"waveform"`` chunk out, the port's source: in A for a steering stage, half the open-circuit voltage in V for a push-pull one.

**Statistical engine.** Its output is its levels whatever its input's size, which is not linear, and the laser after it is not either: a link that holds them is refused.

Loop and modes
--------------

The bias is a current a slow loop holds; the loop itself is not modelled. :meth:`~linkelf.core.signal.analog.laser_driver_contract.LaserLoad.bias_move_a` says why there must be one: at a fixed voltage the 850 nm device's 5 mA grow by 1.2 mA
from 25 to 70 C.

Relation to the standard
------------------------

The standards hold no driver; they specify the light at the fiber.

Validation
----------

- Tests: the levels by Kirchhoff's law with the laser's own V(I) and the devices' law written out apart; the first moment, the step and the edge against a nodal network and a stiff solver; each source of noise through the
  nodal network; the power against what the supplies give; every refusal; the block's levels, edges, noise, chunks and a minimal link.
- Tests: devices, package and laser stepped together at transistor level, none of it from the package: the levels each sizing settles at, and how far the port is.
- Tests: the port, the package and the laser together against a stiff solver.
- Tests: the library's equations against the circuits.
- the comparison in full, and three published drivers against criteria set before the runs. A 90 nm steering driver (ISSCC 2012): supply, power and edge met; its tail is not determined by the
  paper. A 28 nm shunting driver (Micromachines 2025): either reading of its bias meets its power, 40 or 50 mW against 39.8, and only one its extinction ratio, so it validates nothing. A 28 nm driver at 40 Gb/s (CICC 2017) into a 1060 nm laser: supply and the laser's power met, the
  edges missed, 13 and 14 ps for a half unit interval of 12.5, with another process's devices and a CMOS pre-driver. ``laser_driver_2026-12-28.json`` is the first comparison, withdrawn: its stages were sized wrongly.

Not modelled
------------

The bias loop, references, regulators and supply noise; mismatch; crowbar current; a push-pull stage's resistance moving through an edge, which the record's transient holds and a run does not; more than two levels; an FFE in the driver; a package measured as S-parameters.

Example
-------

A swing one device cannot hold, refused with what is missing; the stack that gives it; and the laser after it:

>>> import numpy as np
>>> from linkelf.blocks import LaserDriver, Vcsel
>>> from linkelf.core.signal.analog.circuit_contract import UnrealizableResponse
>>> from linkelf.core.signal.analog.laser_driver_circuit import PushPullLaserDriver
>>> from linkelf.core.signal.analog.laser_driver_contract import LaserDriverResponse, LaserLoad
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.devices import load_device_table
>>> from linkelf.profiles.vcsel import laser_package, vcsel_law
>>> tb, law = TimeBase(ui_s=1 / 32e9, samples_per_ui=32), vcsel_law("micro_1060nm_3um")
>>> ask, load = LaserDriverResponse(swing_a=3.4e-3, bias_a=5e-3, f_b_hz=32e9), LaserLoad(law, laser_package("flip_chip_bump"))
>>> devices = PushPullLaserDriver.device_from_table(load_device_table("example_finfet"))
>>> try:
...     PushPullLaserDriver.from_response(ask, load, stage="inverter", **devices)
... except UnrealizableResponse as e:
...     print(str(e).split("inverter: ")[1])
the laser alone asks for a 1.062 V swing and the devices hold 0.9 V
>>> c = PushPullLaserDriver.from_response(ask, load, **devices)
>>> [round(x * 1e6) for x in (c.pull_down_m, c.pull_up_m)], round(c.rail_v, 2), round(c.supply_v, 2), round(c.power_w()["total"] / 32e9 * 1e12, 2)          # um, V, pJ/bit
([38, 10], 0.99, 3.81, 0.63)
>>> d = LaserDriver("drv", tb, c)
>>> laser = Vcsel("vcsel", tb, law, 5e-3, **d.laser_port())
>>> lo, hi = np.abs(laser.steady_field(d.levels)) ** 2
>>> round(float(10 * np.log10(hi / lo)), 2)                                                 # the extinction ratio, dB
4.0
