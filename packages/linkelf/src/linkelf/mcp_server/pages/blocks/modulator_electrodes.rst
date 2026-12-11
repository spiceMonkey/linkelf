Modulator electrodes
====================

:class:`~linkelf.blocks.optical.LumpedElectrode` and :class:`~linkelf.blocks.optical.TravellingWaveElectrode` are in
``linkelf.blocks.optical``. They are not blocks of a path: a modulator holds one as its ``input_port``.

What it models
--------------

A modulator's electrical port, the transmit side's mirror of the receive side's interface. On the receive side the
photodiode is a Norton :class:`~linkelf.blocks.network.TxPort` into a network section loaded by the TIA's input. On the transmit side
the driver is a Thevenin :class:`~linkelf.blocks.network.TxPort` (R and C, or a measured ``.s2p``) into a section of network blocks
(a bond wire, a flip-chip bump, a package) that ends in the modulator's electrical port. So the driver sees the
modulator's impedance, and the reflections between them and the termination are in the section's one transfer function.

The port does two things. Its impedance is the section's load, and the section gives the voltage at the port per the driver's
waveform. Its electrode's own response takes that voltage to the one that drives the curve, and the modulator
(:doc:`MachZehnder <mach_zehnder>`, :doc:`Eml <eml>`, :doc:`MicroRing <micro_ring>`) runs it as its electrical filter, before its
curve:

- :class:`~linkelf.blocks.optical.LumpedElectrode`, for an electro-absorption modulator, a micro-ring's junction or a short
  Mach-Zehnder: a termination beside the junction's series resistance and capacitance, or a measured ``.s1p``; the curve takes
  the junction's voltage;
- :class:`~linkelf.blocks.optical.TravellingWaveElectrode`, for a Mach-Zehnder: a terminated transmission line beside the optical
  waveguide; the curve takes the voltage the light sees along it, averaged, with the velocity walk-off and the wave the
  termination reflects, in closed form or from a measured EO S21.

In signal order: the driver's waveform, the :class:`~linkelf.blocks.network.TxPort`, the network blocks, the port (one section, the
voltage at the port), the electrode's response (the curve's voltage), the curve.

Model and equations
-------------------

The physics is in :mod:`linkelf.core.signal.optical.electrodes`.

**Lumped.** Per leg, a termination :math:`R_T` beside the junction, a series :math:`R_s` and a capacitance :math:`C_j`:

.. math::

   Z = R_T \parallel \Bigl(R_s + \frac{1}{j\omega C_j}\Bigr), \qquad \frac{V_j}{V_{port}} = \frac{1}{1 + j\omega R_s C_j},

one pole at :math:`1/(2\pi R_s C_j)`. A Thevenin source of resistance :math:`R` into :math:`C_j` alone (no :math:`R_s`, no
:math:`R_T`) is one pole at :math:`1/(2\pi R C_j)`. A measured ``.s1p`` gives the port's impedance in place of the model; the
junction's divider stays :math:`R_s` and :math:`C_j`, since a ``.s1p`` holds the impedance at the port, not the voltage inside it.

**Travelling-wave.** A line of impedance :math:`Z_0`, length :math:`L` and propagation constant

.. math::

   \gamma(f) = (1 + j)\,\alpha_0 \sqrt{f / 1\,\mathrm{GHz}} + j\,\frac{2\pi f n_m}{c},

whose loss grows as the square root of frequency with its skin phase (a loss with no phase would make the line non-causal), ended in
:math:`Z_T` (a resistor, with an optional capacitance across it), :math:`\Gamma_T = (Z_T - Z_0)/(Z_T + Z_0)`. The port sees the line's
input impedance :math:`Z_{in} = Z_0 (1 + \Gamma_T e^{-2\gamma L}) / (1 - \Gamma_T e^{-2\gamma L})`, which repeats every
:math:`c/(2 n_m L)` when :math:`\Gamma_T \ne 0`. The light enters at :math:`z = 0` and moves at :math:`c/n_o`, so it meets the voltage
at :math:`z` a time :math:`n_o z / c` later; averaged along the electrode, per the voltage at the port,

.. math::

   H = \frac{1}{L}\int_0^L \frac{V(z)}{V(0)}\, e^{j\omega n_o z/c}\, dz
     = \frac{F(u_-) + \Gamma_T e^{-u_-} F(u_+)}{1 + \Gamma_T e^{-2\gamma L}}, \qquad
   u_\mp = \Bigl(\gamma \mp j\frac{\omega n_o}{c}\Bigr) L, \quad F(u) = \frac{1 - e^{-u}}{u},

timed from the light's entry, later by :math:`(n_o - n_m)L/c` when the microwave is the faster, so that it is causal with the least
delay. Matched and lossless, :math:`|H| = |\sin x / x|` with :math:`x = \pi f (n_m - n_o) L / c`, whose 3 dB point is
:math:`1.3916\, c / (\pi |n_m - n_o| L)`; with :math:`n_m = n_o` it is flat. :math:`H(0) = 1`: :math:`V_\pi` is the voltage held
along the electrode. A measured EO S21 (driven from a matched source, per incident wave) is divided by the port's voltage
:math:`1 + \Gamma`, each relative to its first frequency.

**Per leg.** Impedances are per leg, as at the :doc:`network ports <networks>`, against ``z0_ohm``: the differential view doubles
every impedance and its reference alike, so the section's voltage ratios are those of the circuit with these values. For a
single-ended electrode they are its own values, with the driver's ``r_ohm`` its single-ended output resistance.

**The voltage form.** A modulator given a port with no section before it takes its drive as the port's voltage: an ideal driver
with no network. So today's form, a drive into the modulator behind one pole (``bandwidth_hz``), is an ideal driver into a
:class:`~linkelf.blocks.optical.LumpedElectrode` whose :math:`R_s C_j` puts the pole there, and the two give the same output.

Knobs
-----

None of these fields is a knob of the modulator: an electrode is a value of its ``input_port``, so a search changes it by giving the
modulator another one.

.. block-knobs: LumpedElectrode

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
     - The port's name, in a section's messages.
   * - ``r_termination_ohm``
     - ohm
     - ``inf``
     - above 0, per leg
     - A resistor across the port; ``inf``: none.
   * - ``r_series_ohm``
     - ohm
     - ``0.0``
     - finite, not negative, per leg
     - The junction's series resistance.
   * - ``c_junction_f``
     - F
     - ``0.0``
     - finite, not negative, per leg
     - The junction's capacitance; 0: no junction branch, and the curve takes the port's voltage.
   * - ``path``
     - —
     - ``None``
     - a ``.s1p`` file
     - The port's measured impedance, in place of ``r_termination_ohm``.
   * - ``z0_ohm``
     - ohm
     - ``50.0``
     - above 0
     - Single-ended reference, the section's.
   * - ``f_max_hz``
     - Hz
     - ``inf``
     - above 0
     - Keep a file's data up to the first frequency at or above this.
   * - ``s1p_as``
     - —
     - ``'single_ended'``
     - ``"single_ended"`` or ``"differential"``
     - What the file's port is: single-ended (renormalized to ``z0_ohm``) or one differential port (to 2 ``z0_ohm``).
   * - ``eo_s21``
     - —
     - ``None``
     - a :class:`~linkelf.core.types.Response` of kind ``"frequency"``
     - A measured EO S21 of the modulator alone, in place of the junction's divider.
   * - ``measured``
     - —
     - derived
     - —
     - A file's (f, Gamma) in the section's reference.

.. block-knobs: TravellingWaveElectrode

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
     - The port's name.
   * - ``length_m``
     - m
     - required
     - above 0
     - The electrode's length.
   * - ``z_line_ohm``
     - ohm
     - required
     - above 0, per leg
     - The line's impedance, real.
   * - ``microwave_index``
     - —
     - required
     - above 0
     - :math:`n_m`.
   * - ``optical_group_index``
     - —
     - required
     - above 0
     - :math:`n_o`, of the light under the electrode.
   * - ``loss_db_per_cm_sqrt_ghz``
     - dB/cm
     - ``0.0``
     - not negative
     - The line's loss at 1 GHz, growing as :math:`\sqrt{f}`, with its skin phase.
   * - ``termination_ohm``
     - ohm
     - ``None``
     - finite, above 0, per leg
     - The termination; ``None``: ``z_line_ohm``, matched.
   * - ``termination_c_f``
     - F
     - ``0.0``
     - finite, not negative, per leg
     - A capacitance across the termination.
   * - ``z0_ohm``
     - ohm
     - ``50.0``
     - above 0
     - Single-ended reference, the section's.
   * - ``eo_s21``
     - —
     - ``None``
     - a :class:`~linkelf.core.types.Response` of kind ``"frequency"``
     - A measured EO S21 of the modulator alone, in place of the closed form.
   * - ``measured_f_hz``
     - —
     - derived
     - —
     - None: the model takes any grid.

Noise
-----

None. The termination's thermal noise is not modelled.

Engine views
------------

**As a load.** :meth:`~linkelf.blocks.optical.LumpedElectrode.reflection` and :meth:`~linkelf.blocks.optical.LumpedElectrode.impedance`
close a section, voltage sensed, differential only: a section in both modes (``ports=4``) cannot end in one, and is refused with
the electrode named. A link finds the section by itself: the network blocks before a modulator with an ``input_port`` form one, from
the :class:`~linkelf.blocks.network.TxPort` at their head (or the ``output_port`` of the block before them) to the port.

**Time-domain engine.** The modulator runs the electrode's response as its electrical filter: a lumped junction as a single pole
(:class:`~linkelf.blocks.linear.RationalFilter`), a travelling-wave electrode or a measured response as an FIR
(:func:`~linkelf.core.signal.optical.electrodes.response_fir`). The FIR is the response on a grid of at most 10 MHz up to the Nyquist
frequency, tapered over the band's top quarter (exact below it), started as many samples early as its leading ringing needs (which
delays the run by them) and cut where its tail falls below 1e-6 of the peak; a skin loss's slow tail is part of the DC response, so a
3 mm silicon electrode of 0.8 dB/cm/sqrt(GHz) keeps 0.998 of it.

**Statistical engine.** The modulator's curve is not linear, so a link with it is taken by its symbol patterns
(:func:`~linkelf.engines.statistical.patterns.pattern_walk`), which run the section and the modulator in passes of the time-domain
engine. A network's skin loss gives the link a slow tail: a de Bruijn pass's slowly drifting local mean then widens each level by a
few per cent, which a long random pass (``method="sequence"``) does not.

Loop and modes
--------------

No loop. A termination that a calibration trims is a value given to the port.

Relation to the standard
------------------------

None: the 802.3 PMDs specify the transmitter at the fiber, not the modulator's port. The closed form of the walk-off is the
travelling-wave modulator's response of the literature (Alferness 1982; Gopalakrishnan et al. 1994, with the reflected wave), cited
at :mod:`linkelf.core.signal.optical.electrodes`.

Validation
----------

- Tests: the core functions. The junction's pole; a matched lossless line with no walk-off is flat; the
  walk-off's sinc and its 3 dB point; the closed form against a numeric average of the voltage along the electrode as the light sees
  it, with the loss and the reflected wave; the standing wave at the round-trip frequency; reciprocity, passivity and, lossless, the
  power kept; the skin phase makes the line causal; a measured EO S21 de-embedded gives the response back; the FIR.
- Tests: through the section and the blocks. A Thevenin source into a lumped RC load is one pole
  at 1/(2 pi R C); the voltage form equals an ideal driver into a lumped electrode with its pole at R_s C_j, for the three modulators; a
  link's network into the port is the single section of its blocks; the port's load equals the line cascaded as a two-port and
  closed by its termination; the closed form equals the voltage along the electrode from cascades of the section and the line in
  pieces, averaged; a lossless network carries the source's power to the termination; the modulator runs its electrode's FIR whatever
  the chunks; the pattern path and the time domain agree on a network-driven link; every refusal.

Not modelled
------------

The termination's noise; a common mode; an impedance or a response that moves with the bias or the swing; the change of
:math:`Z_0` with the skin loss and a dielectric loss beside it; an open or a shorted travelling-wave line; a measured S11 of a
travelling-wave electrode (a :class:`~linkelf.blocks.optical.LumpedElectrode` with a ``.s1p`` holds a measured port, with a divider);
a measured EO S21 with no phase (give it a phase, a minimum-phase one for example).

Example
-------

A 3 mm travelling-wave electrode, its line 40 ohm ended in 45 ohm, the light slower than the microwave, at the end of a bond wire and
a package from a 50 ohm driver:

>>> import numpy as np
>>> from linkelf.blocks import Link, MachZehnder, PackageNetwork, PamTransmitter, TravellingWaveElectrode, TxPort, series_l
>>> from linkelf.core.types import TimeBase
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
>>> tw = TravellingWaveElectrode("tw", length_m=3e-3, z_line_ohm=40.0, microwave_index=3.7, optical_group_index=3.9,
...                              loss_db_per_cm_sqrt_ghz=0.8, termination_ohm=45.0)
>>> round(tw.walk_off_bandwidth_hz / 1e9, 1), round(tw.round_trip_hz / 1e9, 2)
(221.3, 13.5)
>>> link = Link.chain(PamTransmitter("tx", tb), TxPort("drv", r_ohm=50.0), series_l("bond", 0.2e-9),
...                   PackageNetwork("pkg", 2.0, 90.0, [0.0, 1e-3, 1e-4], 0.006), MachZehnder("mzm", tb, input_port=tw))
>>> section = link.with_sections().blocks["drv..pkg"]
>>> section.load is tw, section.response.unit
(True, 'V/V')
>>> f = np.array([0.0, 26.5625e9])
>>> np.round(np.abs(section.linear(f).h * tw.response(f)), 3).tolist()          # the driver's waveform to the curve's voltage
[0.947, 0.809]
