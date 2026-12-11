MachZehnder
===========

:class:`~linkelf.blocks.optical.MachZehnder` is in ``linkelf.blocks.optical``.

What it models
--------------

A Mach-Zehnder modulator, the external modulator of the external-laser architecture: the electrical-to-optical
interface. It takes the drive (V) from the electrical chain and the carrier (field) from a laser's side chain on its second
input, ``"carrier"``, and gives a field. A modulator with no carrier is refused.

Model and equations
-------------------

The filter, curve, filter: the electrode's response on the drive, :math:`v_e = h_{el} * v`; the curve,

.. math::

   E_{out}(t) = E_{carrier}(t)\; t(v_e(t)), \qquad
   t(v) = t_{IL}\,\bigl(\cos\phi + j g \sin\phi\bigr)\, \bigl[e^{j\phi}\bigr]_{\text{single drive}}, \qquad
   \phi = \frac{\pi (v + V_{bias})}{2 V_\pi},

with :math:`g = 10^{-ER/20}` from the extinction ratio (:func:`~linkelf.core.signal.optical.modulators.mach_zehnder_transmission`); then an
optional optical pole on each component of the field. Push-pull with a balanced modulator is chirp-free; single drive adds
the common phase, whose small-signal chirp factor is :math:`-\cot\phi` (-1 at the quadrature). With ``te_only`` it modulates
the first polarization component and blocks the second.

The electrode's response takes one of three forms. ``bandwidth_hz``: a single pole on the drive, the voltage form. ``input_port``: the
modulator's electrical port, :doc:`a lumped or travelling-wave electrode <modulator_electrodes>`, where a network section from the driver
ends (a :class:`~linkelf.blocks.network.TxPort` and the bond wire and package between): the section gives the voltage at the port, with
the driver's impedance, the reflections and the termination, and the block runs the electrode's own response on it (for a travelling-wave electrode, the voltage the light sees along it, averaged, with the walk-off and the wave the termination reflects). ``eo_s21``:
a measured response of driver and modulator characterized together, the drive straight in. The bias is added at the curve, as from a bias
tee at the device, so the network and the electrode carry the drive alone. With none of them the drive reaches the curve as it is.

Knobs
-----

.. block-knobs: MachZehnder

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
   * - ``v_pi_v``
     - V
     - ``2.0``
     - above 0
     - V_pi. A knob.
   * - ``bias_v``
     - V
     - ``None``
     - any
     - Added to the drive; ``None``: V_pi / 2, the quadrature on the falling slope (the levels fall as the drive rises);
       -V_pi / 2 is the quadrature on the rising slope. A knob.
   * - ``insertion_loss_db``
     - dB
     - ``0.0``
     - any
     - Loss at the peak. A knob.
   * - ``extinction_ratio_db``
     - dB
     - ``inf``
     - above 0
     - Peak over null, from an arm imbalance. A knob.
   * - ``drive``
     - —
     - ``'push-pull'``
     - ``"push-pull"`` or ``"single"``
     - How the arms are driven.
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
     - Modulates the first polarization component and blocks the second: polarization-dependent.
   * - ``input_port``
     - —
     - ``None``
     - a :class:`~linkelf.blocks.optical.LumpedElectrode` or :class:`~linkelf.blocks.optical.TravellingWaveElectrode`; keyword only
     - The modulator's electrical port: the load a driver's network section ends in, and the electrode's response, which the block runs on
       the port's voltage; with no section before it, the drive is the port's voltage. Not with ``bandwidth_hz`` or ``eo_s21``.
   * - ``eo_s21``
     - V/V
     - ``None``
     - a :class:`~linkelf.core.types.Response` of kind ``"frequency"``; keyword only
     - A measured response of driver and modulator characterized together: the curve's voltage per drive, the drive straight in. Not
       with ``bandwidth_hz`` or ``input_port``.
   * - ``electrode``
     - —
     - derived
     - —
     - The electrode's filter as the block runs it: a :class:`~linkelf.blocks.linear.RationalFilter` (a pole, a lumped junction), a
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

**Time-domain engine (process view).** A ``"waveform"`` chunk of the drive in, a ``"field"`` chunk out, with the carrier the
engine gives it as a :class:`~linkelf.core.types.SettingUpdate` named ``"carrier"``: the side chain's output over the drive's
samples. A carrier of another start or length is refused. Its filters keep their state, so the result does not depend on the
chunk size. Its :class:`~linkelf.blocks.stages.TransferCurve` holds the curve and runs.

**Statistical engine.** Its curve is not linear, so a link with it is taken by its symbol patterns (:func:`~linkelf.engines.statistical.patterns.pattern_walk`): the
block runs in a noiseless pass of the time-domain engine, its optical output filter as a block of its own after it, so that the pass
records the field the curve gives. The carrier's laser noise is given to each pattern to first order on that field, through the
optical output filter and the blocks after it, as the time domain filters it. A modulator on its falling slope,
the default bias V_pi / 2 among them, inverts the levels, and the receiver corrects the polarity: the ``levels_v``
the pattern path gives are those its slicer sees, rising with the symbol, and its warnings say that it corrected them.

**Which slope.** The power transmission of a balanced modulator is :math:`\cos^2(\pi (V + V_{bias}) / (2 V_\pi))`, its peak at
0 V and its null at V_pi. At the default bias, V_pi / 2, a drive that rises dims the light, and the link inverts: the received levels
fall as the symbol rises. Every engine's receiver corrects that polarity, as a receiver with link training does (IEEE
P802.3dj D3.3 178B.7.7, a draft): it reads the polarity at its decision device's input and, where it is against the device's levels,
reads the signal negated from its first digital stage on, and the run's warnings say so (see :doc:`DecisionFeedback
<decision_feedback>`). A slicer, a DFE, an MLSE detector and an equalizer's adaptation take levels that rise with the symbol, as the
device sees them after the correction: the levels the pattern path reports for this link. Levels on the link's own axis, falling,
are refused with a message that says why and what to give. The field at V_pi / 2 under a drive v is the field at -V_pi / 2, the
quadrature on the rising slope, under -v: on the pattern path and the screen the two links give one figure to rounding, and in the
time domain this link decides the symbols s as the other decides the symbols L - 1 - s, mirrored. Biased at -V_pi / 2, or with the
drive inverted (a negative ``amplitude_v`` on the transmitter), the link does not invert and nothing is corrected; the user guide's
optical link is biased so (:doc:`/guide/optical_link`).

**Linear view.** None: the curve is nonlinear.

Loop and modes
--------------

No loop drives it; a bias control loop is later. It cannot be bypassed: it turns a drive and a carrier into a field.

Relation to the standard
------------------------

The 802.3 PMDs specify the transmitter at the fiber (OMA, extinction ratio, TDECQ), not the modulator.

Validation
----------

- Tests: the curve on the carrier, the filters and their state across chunks, the curve
  stage filled and running, the TE-only modulator, the refusals of a missing or misaligned carrier.
- Tests: a driver's network into the modulator's port: the section is the single
  section of its blocks, the travelling-wave electrode's response the voltage along it averaged as the light sees it, the voltage form
  an ideal driver into a lumped electrode; the block runs its electrode's FIR whatever the chunks; one electrical form at a time; the
  pattern path and the time domain agree on a network-driven link.
- Tests: through the engine, its detected small-signal response through 10 km at 1271 nm has
  its notch where :func:`~linkelf.core.signal.optical.fiber.dispersion_notch_frequencies_hz` puts it, push-pull and single drive, and a link
  with no carrier is refused by the check and the run.

Not modelled
------------

A bias that drifts, the curve's dependence on the wavelength. The electrode's reflections and its walk-off are modelled with
``input_port``, not with ``bandwidth_hz``.

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import Chunk, SettingUpdate, TimeBase
>>> from linkelf.blocks import MachZehnder
>>> tb = TimeBase(ui_s=1 / 106.25e9, samples_per_ui=4)
>>> mzm = MachZehnder("mzm", tb, v_pi_v=2.0, insertion_loss_db=3.0)
>>> carrier = Chunk(np.full(3, np.sqrt(1e-3) + 0j), 0, tb, "field", "sqrt(W)", carrier_hz=229e12)
>>> out = mzm.process(Chunk(np.array([0.0, 1.0, -1.0]), 0, tb, "waveform", "V"), None, (SettingUpdate("carrier", carrier, 0),)).out
>>> np.round(np.abs(out.values) ** 2 * 1e3, 4).tolist()
[0.2506, 0.0, 0.5012]
