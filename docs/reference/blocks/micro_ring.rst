MicroRing
=========

:class:`~linkelf.blocks.optical.MicroRing` is in ``linkelf.blocks.optical``.

What it models
--------------

A micro-ring modulator, the external modulator of a silicon-photonics transmitter: a ring resonator beside the bus
waveguide whose resonance a PN junction moves with the drive. It takes the drive (V) from the electrical chain and the carrier
(field) from a laser's side chain on its second input, ``"carrier"``, as a :doc:`MachZehnder <mach_zehnder>` does, and gives the
through port's field. Its photon lifetime gives it memory, so at 100 GBd and more it shapes the eye: it is a resonant filter that
moves with the drive, not a static curve.

Model and equations
-------------------

The drive passes the junction's response, :math:`v_j = h_j * v` (a single pole, or the junction of its electrical port), and moves
the resonance by the shift per volt :math:`s_v`;
the ring is one mode of amplitude :math:`a`, :math:`|a|^2` its stored energy, which obeys the coupled-mode equation in time on
the laser's envelope,

.. math::

   \frac{da}{dt} = \Bigl(j\omega_0(t) - \frac{1}{\tau}\Bigr) a + \kappa\, s_{in}, \qquad s_{out} = s_{in} - \kappa a, \qquad
   \kappa = \sqrt{2/\tau_e}, \qquad \omega_0 = 2\pi\bigl(\Delta f + s_v (v_j + V_{bias})\bigr),

:math:`\Delta f` the resonance's offset from the laser at 0 V, :math:`1/\tau = 1/\tau_e + 1/\tau_l` the amplitude's decay through
the coupling and the loss (:mod:`linkelf.core.signal.optical.microring`). From the geometry, :math:`1/\tau_e = -\ln r / T_{rt}` and
:math:`1/\tau_l = -\ln a / T_{rt}`, :math:`r = \sqrt{1 - \kappa^2}` the bus's self-coupling, :math:`a` the round trip's amplitude,
:math:`T_{rt} = n_g L / c` (:func:`~linkelf.core.signal.optical.microring.ring_rates`); with these its steady state is the all-pass ring
:math:`(r - a e^{-j\phi}) / (1 - r a e^{-j\phi})` near resonance to the square of :math:`T_{rt}/\tau`. From the data sheet,
:math:`1/\tau = \pi f_{res} / Q` and the depth :math:`10^{-ER/20}` split it (:func:`~linkelf.core.signal.optical.microring.ring_rates_from_q`). A
still drive settles to

.. math::

   t(\omega_0) = \frac{1/\tau_l - 1/\tau_e - j\omega_0}{1/\tau_l + 1/\tau_e - j\omega_0},

and a small drive moves the detected power through the junction's response times two poles at :math:`-1/\tau \pm j\omega_0`
(:func:`~linkelf.core.signal.optical.microring.ring_small_signal_response`): the photon lifetime sets the width (half the linewidth
:math:`f_{res}/Q` when critically coupled near resonance) and the detuning a peak. Over each sample the drive, the detuning and the
carrier are held, and the equation is linear there, so each step is its exact solution, stable for any step; the amplitude is
carried across chunks, and a run starts in the steady state of its first sample.

The junction's response takes one of three forms. ``bandwidth_hz``: a single pole on the drive, the voltage form. ``input_port``: the
ring's electrical port, :doc:`a lumped or travelling-wave electrode <modulator_electrodes>`, where a network section from the driver
ends (a :class:`~linkelf.blocks.network.TxPort` and the bond wire and package between): the section gives the voltage at the port, with
the driver's impedance, the reflections and the termination, and the block runs the electrode's own response on it (for a lumped electrode, the junction's divider 1 / (1 + j w R_s C_j)). ``eo_s21``:
a measured response of driver and ring characterized together, the drive straight in. The bias is added at the curve, as from a bias
tee at the device, so the network and the electrode carry the drive alone. With none of them the drive reaches the curve as it is.

Knobs
-----

.. block-knobs: MicroRing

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
   * - ``radius_m``
     - m
     - ``None``
     - above 0
     - The ring's radius; or ``round_trip_length_m``. Geometry form.
   * - ``round_trip_length_m``
     - m
     - ``None``
     - above 0
     - The round trip's length, in place of the radius.
   * - ``group_index``
     - —
     - ``4.2``
     - above 0
     - Of the ring's waveguide (a silicon strip waveguide's near 1310 nm).
   * - ``power_coupling``
     - —
     - ``None``
     - [0, 1)
     - :math:`\kappa^2`, the bus's power coupled in per pass. Geometry form; a knob.
   * - ``round_trip_loss_db``
     - dB
     - ``0.0``
     - 0 or more
     - Power lost per round trip. Geometry form; a knob.
   * - ``q_loaded``
     - —
     - ``None``
     - above 0
     - Loaded Q. Data-sheet form, with ``extinction_ratio_db``; a knob.
   * - ``extinction_ratio_db``
     - dB
     - ``None``
     - above 0, ``inf`` critical
     - Depth of the resonance. Data-sheet form; a knob.
   * - ``coupling``
     - —
     - ``'under'``
     - ``"under"`` or ``"over"``
     - Which ring of that depth, in the data-sheet form.
   * - ``detuning_hz``
     - Hz
     - ``0.0``
     - any
     - :math:`f_{res} - f_{laser}` at 0 V on the junction. A knob.
   * - ``resonance_shift_hz_per_v``
     - Hz/V
     - ``0.0``
     - any
     - How far a volt moves the resonance, with its sign. A knob.
   * - ``bias_v``
     - V
     - ``0.0``
     - any
     - Added to the drive after the junction's pole. A knob.
   * - ``bandwidth_hz``
     - Hz
     - ``None``
     - below fs / 2
     - The junction's pole, the voltage form; ``None``: none. A knob.
   * - ``te_only``
     - —
     - ``False``
     - flag
     - Modulates the first polarization component and blocks the second: polarization-dependent.
   * - ``input_port``
     - —
     - ``None``
     - a :class:`~linkelf.blocks.optical.LumpedElectrode`; keyword only
     - The ring's electrical port: the load a driver's network section ends in, and the junction's divider, which the block runs on
       the port's voltage; with no section before it, the drive is the port's voltage. Not with ``bandwidth_hz`` or ``eo_s21``.
   * - ``eo_s21``
     - V/V
     - ``None``
     - a :class:`~linkelf.core.types.Response` of kind ``"frequency"``; keyword only
     - A measured response of driver and ring characterized together: the curve's voltage per drive, the drive straight in. Not
       with ``bandwidth_hz`` or ``input_port``.
   * - ``junction``
     - —
     - derived
     - —
     - The junction's filter as the block runs it: a :class:`~linkelf.blocks.linear.RationalFilter` (a pole, a lumped junction), a
       :class:`~linkelf.blocks.linear.ConvolutionFIR` (a measured response), or None.

Noise
-----

None of its own; the carrier brings the laser's.

Engine views
------------

**Time-domain engine (process view).** A ``"waveform"`` chunk of the drive in, a ``"field"`` chunk out, with the carrier the
engine gives it as a :class:`~linkelf.core.types.SettingUpdate` named ``"carrier"``, as for the Mach-Zehnder. Its stages are the
junction's filter, its curve (the transmission a still drive settles to, declared) and the resonator (which runs and holds the
memory). It observes ``"power_w"``.

**Statistical engine.** Its output depends on the recent symbols through the ring's memory, and its curve (the steady
transmission it declares) is not linear, so a link with it is taken by its symbol patterns (:func:`~linkelf.engines.statistical.patterns.pattern_walk`): the block runs in a
noiseless pass of the time-domain engine, its memory in the window. The laser's noise rides on the carrier, and the resonator filters
its RIN and turns its phase noise into intensity noise; it moves with the drive, so it has no fixed response to carry the noise
through, but the ring is linear in the field for a given drive. The pass records the ring's drive and its carrier, and the pattern path
takes the laser's noise to each decision through the ring's own step, sample by sample at that pattern's junction voltage, run back from
the decision (the ring's propagator and its adjoint). At a drive held still over many photon lifetimes that is the ring as a
fixed filter at the drive. It is first order in the noise, as for any modulator. The linearized screen, which takes the laser's noise
at the mean field, takes the resonator at its mean drive: the ring's own step held at the junction's voltage averaged over its noiseless
pass, a fixed filter there.

**Which slope.** The transmission rises with the drive when the drive moves the resonance away from the laser: ``detuning_hz`` and
``resonance_shift_hz_per_v`` of one sign, while the swing does not carry the resonance across the laser. Of opposite signs the drive
pulls the resonance onto the laser, the transmission falls as the drive rises and so do the received levels: the link inverts, as a
:doc:`Mach-Zehnder <mach_zehnder>` on its falling slope does, and the receiver corrects the polarity in every engine and says so
(:doc:`DecisionFeedback <decision_feedback>`). Put the resonance on the other side of the laser, or invert the drive (a
negative ``amplitude_v`` on the transmitter), for a link that does not invert.

**Linear view.** None. ``small_signal_response()`` gives its small-signal response to the drive, and ``steady_transmission()`` the
curve a still drive settles to.

Loop and modes
--------------

No loop drives it yet; self-heating and the loop that locks the detuning come later. It cannot be
bypassed: it turns a drive and a carrier into a field.

Relation to the standard
------------------------

The 802.3 PMDs specify the transmitter at the fiber (OMA, extinction ratio, TDECQ), not the modulator; those are read from its
output's power (:mod:`linkelf.core.analysis.optical.measure`), and TDECQ comes in step O-D.

Validation
----------

- Tests: the coupled-mode ring against the analytic all-pass ring; Q and extinction and back; the
  small-signal response's DC value against the steady state's slope and its poles; one step against the exact solution; reads in
  pieces; stability for any step; through the engine, the electro-optic response against the closed form for a held drive within
  2e-3, and the 3 dB bandwidth against the photon lifetime and the junction's pole; a still drive gives the steady state; the
  refusals.
- Tests: against the recorded circulax ring modulator (conjugate envelope): the optical impulse
  response within 1e-4 of the 1 W field, by the core function and by the block; the small-signal response to its AC analysis
  within 1e-7 dB; the large-signal NRZ run, its voltage-dependent loss given to the core function, within 1e-5.
- Tests: the voltage form equals an ideal driver into a lumped electrode with its pole at
  R_s C_j, and the small-signal response takes its junction from the port.

Not modelled
------------

A loss that moves with the drive (the core function takes one; the block does not), the junction's nonlinear shift, self-heating
and the locking loop, the ring's other resonances, the drop port, light reflected back by the ring.

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import Chunk, SettingUpdate, TimeBase
>>> from linkelf.blocks import MicroRing
>>> tb = TimeBase(ui_s=1 / 106.25e9, samples_per_ui=8)
>>> ring = MicroRing("ring", tb, radius_m=5e-6, power_coupling=0.05, round_trip_loss_db=0.3, detuning_hz=-25e9,
...                  resonance_shift_hz_per_v=-4e9, bandwidth_hz=50e9)
>>> fig = ring.figures(229e12)
>>> round(fig.q_loaded), round(fig.linewidth_hz / 1e9, 1), round(fig.photon_lifetime_s * 1e12, 2)
(5260, 43.5, 3.66)
>>> carrier = Chunk(np.full(2000, np.sqrt(1e-3) + 0j), 0, tb, "field", "sqrt(W)", carrier_hz=229e12)
>>> drive = Chunk(np.r_[np.zeros(1000), np.full(1000, 0.5)], 0, tb, "waveform", "V")
>>> p = ring.process(drive, ring.init_state(tb, None), (SettingUpdate("carrier", carrier, 0),)).observables["power_w"] / 1e-3
>>> np.round([p[999], p[-1]], 4).tolist() == np.round(np.abs(ring.steady_transmission([0.0, 0.5])) ** 2, 4).tolist()
True
