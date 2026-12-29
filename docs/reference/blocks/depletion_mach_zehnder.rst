DepletionMachZehnder
====================

:class:`~linkelf.blocks.optical.DepletionMachZehnder` is in ``linkelf.blocks.optical``.

What it models
--------------

A silicon depletion Mach-Zehnder modulator: two PN-junction phase shifters in series push-pull, one in each arm, on a
travelling-wave electrode that the junctions load. It takes the drive (V), the voltage across the series pair, from the electrical
chain and the carrier (field) from a laser's side chain on its second input, ``"carrier"``, and gives a field. A sibling of
:doc:`MachZehnder <mach_zehnder>`, which takes a curve's V_pi and a drive bias: this block takes the device, each arm's phase shifter
about its junction's DC reverse bias (its law, V_pi L, its loss and the loss's slope with the voltage, or a measured table), the arms'
length and the heater's static phase that sets the quadrature. Its V_pi is the small-signal one these give.

Model and equations
-------------------

The physics is in :mod:`linkelf.core.signal.optical.depletion`. The filter, curve, filter: the electrode's response on the
drive; the curve; an optional optical pole.

**The phase shifter.** Each arm's phase follows the junction's depletion charge :math:`q(V)` about the bias :math:`V_b`, scaled so
that its slope at the bias is :math:`\pi / (V_\pi L)` per volt and metre: for an abrupt junction of equal doping
:math:`q(V) \propto \sqrt{V_{bi} + V}`, with the built-in voltage :math:`V_{bi}` from the doping
(:func:`~linkelf.core.signal.optical.depletion.built_in_voltage`); a graded junction, a linear law, or a measured table of the
phase and the loss against the voltage are the others. A measured table covers the bias and the drive's whole swing: outside its
voltages the arm is read at the table's end, the series pair's split is then solved on a held charge, and a
:class:`~linkelf.core.signal.optical.depletion.PhaseTableRangeWarning` says so. The arm's loss is the phase shifter's at the bias plus its slope times the
coordinate, the free carriers' absorption moving with the charge.

**The series pair.** The drive :math:`v` across the pair splits so that the two junctions' charges move equally and oppositely,
:math:`q(V_a) = -q(V_b)` with :math:`V_a - V_b = v` (by charge, not equally). For the abrupt law
the split is closed,

.. math::

   \sqrt{V_{bi} + V_{a,b}} = s \pm \frac{v}{4 s}, \qquad s = \sqrt{V_{bi} + V_b},

so the charge, and so the differential phase, is linear in :math:`v`: with no loss modulation the curve is a sine, :doc:`MachZehnder
<mach_zehnder>`'s at :attr:`~linkelf.blocks.optical.DepletionMachZehnder.v_pi_v`; each junction's voltage moves by more than
:math:`v / 2` one way and less the other (:meth:`~linkelf.blocks.optical.DepletionMachZehnder.junction_voltages`).

**The curve.** With :math:`\Phi`, :math:`a` each arm's phase and amplitude, :math:`\theta` the heater's phase (default
:math:`-\pi/2`, the quadrature on the rising slope) and :math:`w_{1,2} = (1 \pm g)/2` the couplers' imbalance from the extinction
ratio,

.. math::

   t(v) = 10^{-IL/20}\Bigl[w_2\, a(V_a)\, e^{-j(\Phi(V_a) + \theta/2)} + w_1\, a(V_b)\, e^{-j(\Phi(V_b) - \theta/2)}\Bigr]

(:func:`~linkelf.core.signal.optical.depletion.depletion_mach_zehnder_transmission`). With loss modulation the two arms' amplitudes
move against each other and the light carries a small chirp: at the quadrature, balanced, the small-signal
:math:`\alpha_H = \ln 10\, \kappa\, V_\pi L / (20\pi)` with :math:`\kappa` the loss's slope in dB per metre per volt (0.046 at
-0.084 dB/mm/V and 1.5 V cm).

**The couplers' side**. The weaker weight :math:`w_2` is on arm a, the arm a positive drive depletes more. Weakening
arm b instead is the same device on the falling slope with the drive inverted, exactly: :math:`t(v)` at :math:`\theta` with
:math:`w_1` and :math:`w_2` exchanged equals :math:`t(-v)` at :math:`-\theta`, since the split by charge exchanges the junctions when
the drive changes sign. Both are physical: which arm a fabricated coupler weakens is not drawn, and the bias control picks the slope
it locks to. Their chirps differ in sign: on the 200G pluggable's modulator (25 dB of extinction) +0.160 on this side and -0.066 on
the other. Through the 800GBASE-DR4 transmitter test's compliance channels this side loses at most 0.028 dB at 53 GHz and the other
0.02 dB, so the model's side is the conservative one.

**The electrode.** ``input_port`` a :class:`~linkelf.blocks.optical.TravellingWaveElectrode` loaded by its junctions
(``junction_c_f_per_m``, ``junction_r_ohm_m``; :doc:`modulator_electrodes`): its response is the junction's voltage along it, averaged
as the light sees it, per the voltage at its input. ``bandwidth_hz`` and ``eo_s21`` as :doc:`MachZehnder <mach_zehnder>`'s. The
junctions' DC bias comes from a bias tee and the pair's centre node, so the network and the electrode carry the drive alone. The
split is the charge's at every frequency, the centre node floating: a resistor R that holds it at the bias relaxes it toward the
equal split below :math:`1/(2\pi R\, 2 c_j L)` (0.15 MHz for 1 Mohm to 15 MHz for 10 kohm on the 200G pluggable's 2.75 mm), where
the two splits differ by 0.005 dB of OMA and 0.01 dB of extinction; that slow wander is not modelled.

*Reference:* the carriers' index and loss, R. A. Soref and B. R. Bennett, IEEE J. Quantum Electron. 23(1), 1987; the phase shifter, G. T. Reed et al., Nature Photonics 4, 2010; the loaded push-pull line, D. Patel et al., Opt. Express 23(11), 2015.

Knobs
-----

.. block-knobs: DepletionMachZehnder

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
   * - ``phase_shifter``
     - —
     - required
     - a :class:`~linkelf.core.signal.optical.depletion.PhaseShifter`
     - Each arm's phase shifter (the two alike): its bias, V_pi L, loss and loss slope at the bias, its law and built-in voltage, or a
       measured table.
   * - ``length_m``
     - m
     - required
     - finite, above 0
     - The phase shifters' length, each arm's, and the electrode's too. Not a knob: a modulator of another length is
       built again with its electrode.
   * - ``thermal_phase_rad``
     - rad
     - ``None``
     - any
     - The heater's static phase; ``None``: -pi / 2, the quadrature on the rising slope (+pi / 2 the falling one). A knob.
   * - ``insertion_loss_db``
     - dB
     - ``0.0``
     - any
     - The couplers' and the routing's passive loss, beside the phase shifters' own. A knob.
   * - ``extinction_ratio_db``
     - dB
     - ``inf``
     - above 0
     - From the couplers' imbalance. A knob.
   * - ``bandwidth_hz``
     - Hz
     - ``None``
     - below fs / 2
     - The electrode's pole, the voltage form; ``None``: none. A knob.
   * - ``optical_bandwidth_hz``
     - Hz
     - ``None``
     - below fs / 2
     - The optical output pole on the envelope; ``None``: none.
   * - ``te_only``
     - —
     - ``False``
     - flag
     - Modulates the first polarization component and blocks the second.
   * - ``input_port``
     - —
     - ``None``
     - a :class:`~linkelf.blocks.optical.LumpedElectrode` or :class:`~linkelf.blocks.optical.TravellingWaveElectrode`; keyword only
     - The modulator's electrical port, where a driver's network section ends; for a silicon modulator a travelling-wave electrode
       its junctions load. Not with ``bandwidth_hz`` or ``eo_s21``.
   * - ``eo_s21``
     - V/V
     - ``None``
     - a :class:`~linkelf.core.types.Response` of kind ``"frequency"``; keyword only
     - A measured response of driver and modulator together. Not with ``bandwidth_hz`` or ``input_port``.
   * - ``electrode``
     - —
     - derived
     - —
     - The electrode's filter as the block runs it: a :class:`~linkelf.blocks.linear.RationalFilter`, a
       :class:`~linkelf.blocks.linear.ConvolutionFIR` (a travelling-wave electrode, a measured response), or None.
   * - ``optical``
     - —
     - derived
     - —
     - The optical pole's :class:`~linkelf.blocks.linear.RationalFilter`, or None.

Noise
-----

None of its own; the carrier brings the laser's.

Engine views
------------

**Time-domain engine (process view).** As :doc:`MachZehnder <mach_zehnder>`'s: a ``"waveform"`` chunk of the drive in, a ``"field"``
chunk out, the carrier on its side input; its filters keep their state across chunks; its
:class:`~linkelf.blocks.stages.TransferCurve` holds the curve and runs. A drive that takes a junction past its built-in voltage
forward is refused.

**Statistical engine.** Its curve is not linear, so the statistical engine refuses a link with it, its message naming the curved
blocks and the time-domain engine, which runs it (:doc:`/guide/time_domain`), as for :doc:`MachZehnder
<mach_zehnder>`. At the default heater's phase the light rises with the drive and the link does not invert.

**Linear view.** None: the curve is nonlinear.

Loop and modes
--------------

No loop drives it; a bias control loop that holds the heater at the quadrature is not modelled (a static ``thermal_phase_rad``). It
cannot be bypassed: it turns a drive and a carrier into a field.

Relation to the standard
------------------------

The 802.3 PMDs specify the transmitter at the fiber (OMA, extinction ratio, TDECQ), not the modulator. The depletion phase shifter's
law is the textbook abrupt junction (Sze and Ng, Physics of Semiconductor Devices, 2007); the series push-pull pair and its loaded
line are the literature's (Patel et al., Opt. Express 23(11), 2015), cited at :mod:`linkelf.core.signal.optical.depletion` and
:mod:`linkelf.core.signal.optical.electrodes`.

Validation
----------

- Tests: the laws, the split by charge (its closed form against a Newton solve, the charges equal and
  opposite), V_pi from V_pi L, the loss at the bias and its slope, the chirp's closed form at the quadrature, the abrupt law with no
  loss modulation equal to :class:`~linkelf.blocks.optical.MachZehnder` per sample to 1e-13 at three heater phases, every refusal.
  The couplers' other side equal to the falling slope with the drive inverted, to 1e-15, with the chirp's sign.
- Tests: the block's V_pi, loss and junction voltages, its stages, the loaded electrode's FIR with
  its DC sum 1, the refusals; its length not a knob.
- Tests: the 200G silicon-photonics pluggable's modulator at its targets (V_pi L 1.5 V cm, V_pi
  6.7 V and 3.5 dB of on-chip loss at 2.25 mm, the balanced chirp at its closed form); the junction's capacitance and the loss slope
  from their inputs (Soref and Bennett's 1.3 um coefficients); the chirp's sign through the fiber, the device's field against the
  closed form within 1e-4 dB.

Not modelled
------------

Forward bias; a junction capacitance that follows the swing (the electrode's loading is the bias's); the phase's change with the
wavelength; a heater's crosstalk, its dither and a bias that drifts; dual drive; a common mode.

Example
-------

>>> import numpy as np
>>> from linkelf.blocks import DepletionMachZehnder
>>> from linkelf.core.signal.optical.depletion import PhaseShifter, built_in_voltage
>>> from linkelf.core.types import TimeBase
>>> tb = TimeBase(ui_s=1 / 106.25e9, samples_per_ui=8)
>>> ps = PhaseShifter(2.5, 0.015, 1300.0, -84.0, law="abrupt", built_in_v=built_in_voltage(6.7e17, 6.7e17))
>>> mzm = DepletionMachZehnder("mzm", tb, ps, 2.75e-3, insertion_loss_db=0.57)
>>> round(mzm.v_pi_v, 3), round(mzm.on_chip_loss_db, 3)
(5.455, 4.145)
>>> va, vb = mzm.junction_voltages(np.array([0.9]))
>>> round(float(va[0]), 4), round(float(vb[0]), 4)
(2.9648, 2.0648)
