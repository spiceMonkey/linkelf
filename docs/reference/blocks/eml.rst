Eml
===

:class:`~linkelf.blocks.optical.Eml` is in ``linkelf.blocks.optical``.

What it models
--------------

An electro-absorption modulated laser, the integrated source: a DFB laser and an electro-absorption
modulator in one block, drive (V) in, field out. It takes the drive alone; it needs no side chain.

Model and equations
-------------------

Its laser is a :doc:`CwLaser <cw_laser>`'s field from the same generator. The three stages run on it: the
electrode's response on the drive, the curve

.. math::

   E_{out}(t) = E_{laser}(t)\; 10^{-IL/20} \sqrt{T(v_e + V_{bias})}\; e^{j(\alpha/2)\ln T(v_e + V_{bias})},

with :math:`T` the measured power transmission (a table interpolated in dB, or a callable) and :math:`\alpha` the chirp factor,
positive when the frequency rises with the transmission (:func:`~linkelf.core.signal.optical.modulators.electro_absorption_transmission`),
and an optional optical pole.

**A chirp that follows the bias** (``chirp_alpha_curve``). An EAM's alpha follows its absorption, through the
Kramers-Kronig relations: positive where it absorbs little, through zero near the steep part of the curve, negative where it absorbs
most, so across one PAM4 swing it runs from 0 to about 1. Given as :math:`\alpha(V)` (a table, linear between its voltages and held
beyond, or a callable), the field's phase is the integral along the curve

.. math::

   \varphi(V) = \int \frac{\alpha(V)}{2}\, d\ln T(V)
               = \frac{1}{2}\Big[\alpha(V) \ln T(V) - \int \ln T\, d\alpha\Big],

so the instantaneous chirp is :math:`(\alpha(V)/4\pi)\, d\ln P/dt` at the voltage the modulator is at
(:func:`~linkelf.core.signal.optical.modulators.electro_absorption_phase`). Written by parts, the second integral is exactly 0 where
:math:`\alpha` does not vary, so a constant :math:`\alpha(V)` gives the constant ``chirp_alpha``'s field to the last bit. On a
tabulated curve, :math:`\alpha` and :math:`\ln T` are both linear on the union of their grids, so the integral's trapezoids are exact
there. A phase table beside the power table (the two columns T(V) and :math:`\varphi(V)`) is this integral tabulated, one
:math:`\alpha(V) = 2\, d\varphi / d\ln T`, so either form gives the same model.

The measured O-band CWDM EML of IEEE 802.3df contribution johnson_3df_01a_221011 (October 2022) gives alpha at its four PAM4 levels at
three biases; all twelve lie within 0.004 of one cubic,

.. math::

   \alpha(V) = 1.669 V^3 + 6.607 V^2 + 10.273 V + 6.692, \qquad -2.0 \le V \le -0.9\ \text{V},

0, 0.43, 0.76 and 1.08 on the levels of a 0.6 Vpp swing about -1.45 V, 0.6 at that bias and 0 near -1.75 V. A constant alpha of 0.6
is adequate where the dispersion is small (500 m to 10 km at 1311 nm); alpha(V) matters on the CWDM grid's edge lanes, at 10 km on
it, and wherever the bias moves. The time domain takes it through the curve's stage, the block's own
:meth:`~linkelf.blocks.optical.Eml.transmission`.

**A temperature corner** (:meth:`~linkelf.blocks.optical.Eml.at_corner`). An uncooled EML's absorption edge drifts against its laser's
line (about 0.5 nm/K against 0.1 nm/K), so its module tracks the bias, some +16 mV/K, and the curve's slope changes. The corner's
curve is the nominal one moved to the corner's bias and stretched about it,

.. math::

   T_c(V) = T\big(V_{b0} + (V - V_b)/\sigma\big),

alpha(V) moved with it (so alpha follows the absorption state), and the junction's capacitance the corner's
(:func:`~linkelf.core.signal.optical.modulators.ea_curve_at_corner`). For the threshold-cubic curve fitted to that EML, stretches of
1.92 at 5 C (bias -2.35 V) and 1.37 at 85 C (bias -1.05 V) give the 5.0 and 7.15 dB of outer extinction at 1.0 Vpp that an uncooled
chip measured (an EML vendor's technical report, 2023).

The electrode's response takes one of three forms. ``bandwidth_hz``: a single pole on the drive, the voltage form. ``input_port``: the
modulator's electrical port, :doc:`a lumped or travelling-wave electrode <modulator_electrodes>`, where a network section from the driver
ends (a :class:`~linkelf.blocks.network.TxPort` and the bond wire and package between): the section gives the voltage at the port, with
the driver's impedance, the reflections and the termination, and the block runs the electrode's own response on it (for a lumped electrode, the junction's divider 1 / (1 + j w R_s C_j)). ``eo_s21``:
a measured response of driver and modulator characterized together, the drive straight in. The bias is added at the curve, as from a bias
tee at the device, so the network and the electrode carry the drive alone. With none of them the drive reaches the curve as it is.

*Reference:* the chirp of an external modulator, F. Koyama and K. Iga, J. Lightwave Technol. 6(1), 1988. The absorption curve is a measured one, given by the caller or the design's profile.

Knobs
-----

.. block-knobs: Eml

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
   * - ``curve``
     - —
     - ``None``
     - a table ``(v, T)`` with increasing voltages and T in (0, 1], or a callable; required
     - T(V), the power transmission.
   * - ``chirp_alpha``
     - —
     - ``0.0``
     - any
     - The chirp factor. A knob.
   * - ``bias_v``
     - V
     - ``0.0``
     - any
     - Added to the drive before the curve. A knob.
   * - ``insertion_loss_db``
     - dB
     - ``0.0``
     - any
     - Extra loss, no phase. A knob.
   * - ``bandwidth_hz``
     - Hz
     - ``None``
     - below fs / 2
     - The electrode's pole. A knob.
   * - ``optical_bandwidth_hz``
     - Hz
     - ``None``
     - below fs / 2
     - The optical output pole on the envelope.
   * - ``power_dbm``
     - dBm
     - ``0.0``
     - any
     - Its laser's average power. A knob.
   * - ``wavelength_nm``
     - nm
     - ``1310.0``
     - above 0
     - Its laser's wavelength. A knob.
   * - ``linewidth_hz``
     - Hz
     - ``0.0``
     - 0 or more
     - Its laser's linewidth. A knob.
   * - ``rin_db_per_hz``
     - dB/Hz
     - ``None``
     - as :doc:`CwLaser <cw_laser>`: a level, a table, a callable or a :class:`~linkelf.core.noise.optical.laser.RinProfile`
     - Its laser's RIN. A knob.
   * - ``polarizations``
     - —
     - ``None``
     - 1, 2 or ``None``
     - Components it gives; ``None``: as :func:`~linkelf.system.config.configure` chooses.
   * - ``phase0_rad``
     - rad
     - ``0.0``
     - any
     - Phase of its laser's first sample.
   * - ``input_port``
     - —
     - ``None``
     - a :class:`~linkelf.blocks.optical.LumpedElectrode`; keyword only
     - The modulator's electrical port: the load a driver's network section ends in, and the junction's divider, which the block runs on
       the port's voltage; with no section before it, the drive is the port's voltage. Not with ``bandwidth_hz`` or ``eo_s21``.
   * - ``eo_s21``
     - V/V
     - ``None``
     - a :class:`~linkelf.core.types.Response` of kind ``"frequency"``; keyword only
     - A measured response of driver and modulator characterized together: the curve's voltage per drive, the drive straight in. Not
       with ``bandwidth_hz`` or ``input_port``.
   * - ``chirp_alpha_curve``
     - —
     - ``None``
     - a table ``(v, alpha)`` with increasing voltages, or a callable (with a tabulated ``curve``); keyword only
     - alpha(V) against the voltage at the curve (the drive plus ``bias_v``), in place of ``chirp_alpha``, which then stays 0.
       ``None``: the constant ``chirp_alpha``.
   * - ``phase_noise``
     - dBc/Hz
     - ``None``
     - as :doc:`CwLaser <cw_laser>`; keyword only
     - Its laser's phase noise as a profile, in place of ``linewidth_hz``. ``None``: the linewidth.
   * - ``phase_noise_f_min_hz``
     - Hz
     - ``None``
     - as :doc:`CwLaser <cw_laser>`; keyword only
     - The lowest frequency of the profile's frequency noise a run draws; ``None``: :math:`f_s/2^{24}`.
   * - ``electrode``
     - —
     - derived
     - —
     - The electrode's filter as the block runs it: a :class:`~linkelf.blocks.linear.RationalFilter` (a pole, a lumped junction), a
       :class:`~linkelf.blocks.linear.ConvolutionFIR` (a measured response), or None.
   * - ``optical``
     - —
     - derived
     - —
     - The optical pole's :class:`~linkelf.blocks.linear.RationalFilter`, or None.

Noise
-----

Its laser's RIN and phase noise, declared in its :class:`~linkelf.blocks.stages.Source` stage as
:class:`~linkelf.blocks.optical.OpticalNoise` and realized by its code, as a :doc:`CwLaser <cw_laser>`'s: each a number or a
spectrum, and the same three warnings: a RIN table or a profile's table held beyond its points where that
part gives more than a tenth, and a profile's frequency noise left out below the lowest frequency drawn where it gives more than a
tenth of the phase's change over the line's coherence delay. A drive that, with the bias, is outside the curve's voltages for more
than a tenth of a run is said too, once (:class:`~linkelf.warn.TableRangeWarning`): the transmission is held at the curve's end there.

Engine views
------------

**Time-domain engine (process view).** A ``"waveform"`` chunk of the drive in, a ``"field"`` chunk out; its laser, filters
and noise keep their state, so the result does not depend on the chunk size. Its :class:`~linkelf.blocks.stages.TransferCurve`
holds the curve and runs.

**Statistical engine.** Its curve is not linear (a bias-dependent alpha included), so the statistical engine refuses a link with it,
its message naming the curved blocks and the time-domain engine, which runs it (:doc:`/guide/time_domain`). There
its laser's RIN, given as a number, a table, a function or a spectrum alike, and its phase noise ride on its field through the optical pole and
then the fiber as they act on the field: dispersion, or a chirped field through the pole, turns phase noise into intensity noise.

**Which slope.** The received levels rise with the symbol where T rises with V over the drive's swing around ``bias_v``, as for a
curve given against the junction's voltage with its sign (reverse bias negative, as in the example). A table of T against a reverse
bias in positive volts falls with V, and so do the levels: the link inverts, as a :doc:`Mach-Zehnder <mach_zehnder>` on its falling
slope does, and the receiver corrects the polarity in every engine and says so (:doc:`DecisionFeedback
<decision_feedback>`). Give the voltages with their sign, or invert the drive (a negative ``amplitude_v`` on the transmitter), for a
link that does not invert.

**Linear view.** None.

Loop and modes
--------------

No loop drives it. It cannot be bypassed: it turns a drive into a field.

Relation to the standard
------------------------

As for :doc:`MachZehnder <mach_zehnder>`: the 802.3 PMDs specify the transmitter at the fiber.

Validation
----------

- Tests: its output is its laser's field times the electro-absorption curve, its stages
  and declarations, two components, its refusals.
- Tests: an EML link runs through fiber, photodetector and TIA.
- Tests: the voltage form equals an ideal driver into a lumped electrode with its pole at
  R_s C_j; one electrical form at a time; a link with the EML's port written out and read back.
- Tests: a constant alpha(V) gives the constant's field to the bit; a linear alpha on a
  linear ln T gives its known phase to rounding; the phase rises by alpha / 2 d(ln T); it matches a phase table worked out
  independently from the published cubic above to 0.005 rad; a corner's curve is the nominal one moved and stretched.
- Tests: the block with a constant alpha table is the constant-alpha block to the bit;
  on 10 km at 1271 nm alpha(V) moves the levels by more than 1e-2 of the eye from the constant at the bias; a corner's bias, stretch
  and capacitance; the corners' 5.0 and 7.15 dB.
- its laser's noise in each form against its closed form at a constant
  drive, the refusals and warnings, a level, a table and a callable drawing what the primitives drew before, sample for sample, and
  a link of the EML through the time-domain engine.

Not modelled
------------

The laser's own chirp from the modulator's load, light reflected into the cavity, a junction capacitance that follows the bias
within a swing (no published data). Its laser's RIN and phase noise are drawn independently: where dispersion, a ring
or a reflection turns the phase noise into intensity noise, the cross term of a real laser's correlated noise is missing. The other single electrical-to-optical block, a directly modulated laser, is :doc:`Vcsel <vcsel>`.

Example
-------

>>> import numpy as np
>>> from linkelf.core.signal.optical.field import dbm_to_w
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import Eml
>>> tb = TimeBase(ui_s=1 / 106.25e9, samples_per_ui=4)
>>> eml = Eml("eml", tb, curve=([-2.0, 0.0], [0.05, 0.8]), chirp_alpha=0.5, power_dbm=3.0, bias_v=-1.0)
>>> out = eml.process(Chunk(np.array([1.0, 0.0, -1.0]), 0, tb, "waveform", "V"), eml.init_state(tb, np.random.default_rng(1))).out
>>> np.round(np.abs(out.values) ** 2 / dbm_to_w(3.0), 6).tolist()
[0.8, 0.2, 0.05]
