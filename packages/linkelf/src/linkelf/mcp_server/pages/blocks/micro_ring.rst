MicroRing
=========

:class:`~linkelf.blocks.optical.MicroRing` is in ``linkelf.blocks.optical``.

What it models
--------------

A micro-ring modulator, the external modulator of a silicon-photonics transmitter: a ring resonator beside the bus
waveguide whose resonance a PN junction moves with the drive. It takes the drive (V) from the electrical chain and the carrier
(field) from a laser's side chain on its second input, ``"carrier"``, as a :doc:`MachZehnder <mach_zehnder>` does, and gives the
through port's field. Its photon lifetime gives it memory, so at 100 GBd and more it shapes the eye: it is a resonant filter that
moves with the drive, not a static curve. On a bus of several rings, another lane's ring is a through-port on this lane's light at its
offset: a side chain that carries that lane's symbols (:meth:`Link.add_feed <linkelf.blocks.link.Link.add_feed>` with ``symbols_of``)
runs it on that lane's own data.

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
the coupling and the loss (:mod:`linkelf.core.signal.optical.microring`). That is the linear law, ``shift_law="linear"``. A depletion
junction's shift follows its depletion width (``shift_law="abrupt"``, the law of
:func:`~linkelf.core.signal.optical.depletion.depletion_coordinate`): with :math:`V = v_j + V_{bias}` the junction's reverse voltage,
:math:`V_r` the reference voltage (``reference_v``, the bias the ring is built with unless given) and :math:`s_v` the slope there,

.. math::

   f_{res}(V) - f_{res}(V_r) = s_v\, 2\sqrt{V_{bi} + V_r}\,\bigl(\sqrt{V_{bi} + V} - \sqrt{V_{bi} + V_r}\bigr),

steeper toward 0 V (by :math:`\sqrt 3` at 0 V against 2 V for :math:`V_{bi} = V_r = 1` V); or a measured table of the shift against
the reverse voltage (``shift_law="table"``, a monotone cubic through it). The junction's carriers set its absorption as well as its
index, so the loss moves with the resonance (``loss_shift_ratio``, :math:`q`):

.. math::

   \frac{1}{\tau_l(V)} = \frac{1}{\tau_l(V_r)} + q\, 2\pi\bigl(f_{res}(V) - f_{res}(V_r)\bigr),

:math:`q > 0` where the loss falls as more reverse bias moves the resonance red (J. Muller et al., Sci. Rep. 4, 6310, 2014: 0.074
measured near 1587 nm; Soref and Bennett's coefficients give 0.04 to 0.12; :math:`q = \lambda\,\Delta\alpha / (4\pi\Delta n)`
scales about as the wavelength, so the design takes 0.06 at 1310 nm). The law and the loss are stated at
:math:`V_r`, which the ring keeps: a knob that moves ``bias_v`` moves the operating point on one junction, its slope and loss there
the law's, rather than building another junction. The recursion takes the loss per sample, the steady state at the loss its drive
gives, and the small-signal response its first-order term, which makes the two sides of the resonance differ (11 % in the static
slope at :math:`q = 0.06` and 0.6 half-widths, 14 % at 0.074, the laser on the steeper blue side of the resonance). From the geometry, :math:`1/\tau_e = -\ln r / T_{rt}` and
:math:`1/\tau_l = -\ln a / T_{rt}`, :math:`r = \sqrt{1 - \kappa^2}` the bus's self-coupling, :math:`a` the round trip's amplitude,
:math:`T_{rt} = n_g L / c` (:func:`~linkelf.core.signal.optical.microring.ring_rates`); with these its steady state is the all-pass ring
:math:`(r - a e^{-j\phi}) / (1 - r a e^{-j\phi})` near resonance to the square of :math:`T_{rt}/\tau`. From the data sheet,
:math:`1/\tau = \pi f_{res} / Q` and the depth :math:`10^{-ER/20}` split it (:func:`~linkelf.core.signal.optical.microring.ring_rates_from_q`).
The depth fits two rings, one under-coupled and one over-coupled, with one spectrum but not one response: the small-signal
response's zero lies at :math:`-2/\tau_l`, low for the over-coupled ring, which peaks, high for the under-coupled one. A spectrum does
not tell them apart, so with a finite extinction ratio the block takes ``coupling`` and refuses to guess; the
geometry form's regime is its own, and a ``coupling`` that contradicts it is refused, naming both. A still drive settles to

.. math::

   t(\omega_0) = \frac{1/\tau_l - 1/\tau_e - j\omega_0}{1/\tau_l + 1/\tau_e - j\omega_0},

and a small drive moves the detected power through the junction's response times two poles at :math:`-1/\tau \pm j\omega_0`
(:func:`~linkelf.core.signal.optical.microring.ring_small_signal_response`): the photon lifetime sets the width (half the linewidth
:math:`f_{res}/Q` when critically coupled near resonance) and the detuning a peak. Over each sample the drive, the detuning and the
carrier are held, and the equation is linear there, so each step is its exact solution, stable for any step. The output is read at
the middle of each sample's hold, :math:`s_k - \kappa\, a(t_k + \Delta t/2)` from the same exact step, where the held input sits on
average: read at the step's start, the ring's path ran half a sample behind the through path, and near resonance, where the output is a
near-cancellation of the two, the noise near the ring's width read high (7 % at 32 samples per UI on a 20 GHz ring at 50 GBd). A sample
stays the field at an instant, which the photodiode squares. Against a continuous ring driven by the band-limited input whose samples are
held, the error left is second order in the step: at a detuning held still the ring's path at angular frequency :math:`\omega` is the
continuous ring's times

.. math::

   \frac{v - u}{u}\left(\frac{\sinh(v/2)}{\sinh((v - u)/2)} - 1\right) = 1 + \frac{v (2v - u)}{24} + O(\Delta t^3),
   \qquad u = \lambda \Delta t,\; v = j\omega \Delta t,

larger for a wider ring, a larger detuning and a higher frequency. For example, on a ring of 5 µm radius, 5 % power coupling and 0.3 dB
round-trip loss (43.5 GHz full width), its resonance 21 GHz below the laser, at 53.125 GBd and 32 samples per UI the leading term is 0.14 % at 30 GHz, the laser's RIN and phase noise through
a 30 GHz receiver are within 0.02 % and 0.12 % of the continuous ring's, and a drive's edge within 0.03 % of its swing and its 50 %
crossing within 0.01 of a sample. At the same 32 samples per UI the phase noise, the largest term, is off by -0.49 % on the same ring at
26.56 GBd, -1.14 % with it 100 GHz from the laser and -0.52 % on an 80 GHz ring 60 GHz from it. The amplitude is carried across
chunks, and a run starts in the steady state of its first sample.

The junction's response takes one of three forms. ``bandwidth_hz``: a single pole on the drive, the voltage form. ``input_port``: the
ring's electrical port, :doc:`a lumped or travelling-wave electrode <modulator_electrodes>`, where a network section from the driver
ends (a :class:`~linkelf.blocks.network.TxPort` and the bond wire and package between): the section gives the voltage at the port, with
the driver's impedance, the reflections and the termination, and the block runs the electrode's own response on it (for a lumped electrode, the junction's divider 1 / (1 + j w R_s C_j)). ``eo_s21``:
a measured response of driver and ring characterized together, the drive straight in. The bias is added at the curve, as from a bias
tee at the device, so the network and the electrode carry the drive alone. With none of them the drive reaches the curve as it is.

*Reference:* the ring, W. Bogaerts et al., Laser Photonics Rev. 6(1), 2012; its response in time, B. E. Little et al., J. Lightwave Technol. 15(6), 1997, and W. D. Sacher and J. K. S. Poon, Opt. Express 16(20), 2008; the loss that moves with the bias, J. Muller et al., Sci. Rep. 4, 6310, 2014.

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
     - ``None``
     - ``"under"`` or ``"over"``
     - Which ring of that depth, in the data-sheet form: needed with a finite extinction ratio; not at critical
       coupling. With the geometry form, if given, the regime the geometry gives, or refused.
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
     - Added to the drive after the junction's pole. A knob: it moves the operating point on the junction, whose law and loss
       stay stated at ``reference_v``.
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
   * - ``loss_shift_ratio``
     - —
     - ``0.0``
     - finite; keyword only
     - :math:`q`: the loss rate moves by :math:`q` times the resonance's move from the reference voltage, in rad/s. 0: the loss
       held.
   * - ``shift_law``
     - —
     - ``'linear'``
     - ``"linear"``, ``"abrupt"`` or ``"table"``; keyword only
     - How the resonance follows the junction's voltage. ``"abrupt"`` takes ``resonance_shift_hz_per_v`` as the slope at
       ``reference_v`` and ``bias_v`` as the reverse bias; ``"table"`` a measured table.
   * - ``built_in_v``
     - V
     - ``None``
     - above 0; keyword only
     - :math:`V_{bi}`, for the abrupt law.
   * - ``shift_table``
     - (V, Hz)
     - ``None``
     - three pairs or more; keyword only
     - The resonance's shift against the reverse voltage, the shifts monotonic, the voltages spanning 0 V, the bias and
       ``reference_v``; the slope then comes from the table, so ``resonance_shift_hz_per_v`` stays 0.
   * - ``reference_v``
     - V
     - ``None``
     - finite, not past the built-in voltage forward; keyword only
     - :math:`V_r`, the reverse voltage at which the abrupt law's slope and the loss are stated. ``None``: the bias the ring is
       built with, kept from then on.
   * - ``thermal_tau_s``
     - s
     - ``None``
     - above 0; keyword only
     - The ring's thermal time constant: its own absorbed power moves its resonance through this one pole in time.
       ``None`` or ``inf``: no thermal state.
   * - ``self_heating_pm_per_mw``
     - pm/mW
     - ``0.0``
     - finite, 0 or more; keyword only
     - With ``thermal_tau_s``: the resonance's red shift per mW absorbed.
   * - ``mean_absorbed_w``
     - W
     - ``None``
     - finite, 0 or more; keyword only
     - With ``thermal_tau_s``: the absorbed power the heater's setting balances, the static operating point's
       (:func:`~linkelf.core.signal.optical.microring.ring_self_heating`'s ``absorbed_w`` for the drive's levels).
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
transmission it declares) is not linear, so the statistical engine refuses a link with it, its message naming the curved blocks and
the time-domain engine, which runs it (:doc:`/guide/time_domain`). There the laser's noise rides on the carrier, and
the resonator, which moves with the drive, filters its RIN and turns its phase noise into intensity noise sample by sample.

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

The light the ring absorbs heats it and moves its resonance red; a wavelength lock holds the ring where the design puts it. The
lock is far slower than the data (its tracking near 13 us), so it is a static set point:
:func:`~linkelf.core.signal.optical.microring.ring_self_heating` finds the heater's setting that holds the hot detuning, every state
there, its stability and the onset of bistability (a peak shift of :math:`8/(3\sqrt 3)` half-widths for a Lorentzian absorption),
and a design sets ``detuning_hz`` from it, with the lock's residual error as a corner.

The ring's own heat runs in the block when ``thermal_tau_s`` is given: with :math:`P(t) = 2|a|^2/\tau_l` the power
the ring absorbs, :math:`K` the shift per watt absorbed and :math:`\delta\theta` the resonance's fall from the heater's balance,

.. math::

   \frac{d\,\delta\theta}{dt} = \frac{K\,(P - \bar P) - \delta\theta}{\tau_{th}}, \qquad
   \omega_0(t) = 2\pi\bigl(f_{res}(V) - f_{laser} - \delta\theta\bigr),

:math:`\bar P` = ``mean_absorbed_w``, the power the lock's setting balances, so the mean detuning stays the set one
(:func:`~linkelf.core.signal.optical.microring.micro_ring_read_thermal`). Over each sample the ring is held at the shift of the
sample's middle and stepped exactly, its output read at the middle of the hold as without the thermal state,
:math:`P` is the step's own mean in closed form, and the shift follows its pole exactly for that mean. Where the heat moves slowly
against a block of samples (a time constant above about 0.13 us at 1.7 THz) these equations are solved a block at a time, the
shift's path over the block iterated until it meets them at every sample, to rounding; faster, sample by sample. A still drive settles to the static state at the heater's setting; about it a small change settles with
:math:`\tau_{th}/(1 + G)`, :math:`G` the static loop gain. For the design (136 pm/mW, 5.28 dBm at the ring, the loss held) a
run of 72 equal bits from the balance moves the resonance, closed form against the block: 30.0 pm open loop and 17.7 against 17.5 pm
closed (G 1.66) at :math:`\tau_{th}` = 1.6 ns, 1.75 times the lock's +-10 pm corner (an estimate the block confirms; 18.5 pm at
:math:`q = 0.06`); 6.7 and 6.0 pm at 10 ns; 0.14 pm at 0.5 us, where a pattern's runs move the absorbed power by 0.1 % rms over
the thermal time constant. No other loop runs in the block. It cannot be bypassed: it turns a drive and a carrier into a field.

Relation to the standard
------------------------

The 802.3 PMDs specify the transmitter at the fiber (OMA, extinction ratio, TDECQ), not the modulator; those are read from its
output's power (:mod:`linkelf.core.analysis.optical.measure`), and TDECQ is :mod:`linkelf.core.analysis.optical.tdecq`'s.

Validation
----------

- Tests: the coupled-mode ring against the analytic all-pass ring; Q and extinction and back; the
  small-signal response's DC value against the steady state's slope and its poles; one step against the exact solution, read at
  its middle; reads in pieces; stability for any step; through the engine, the electro-optic response against the closed form for a
  held drive within 2e-3; and the 3 dB bandwidth against the photon lifetime and the junction's pole; a still drive gives the steady
  state; the refusals.
- Tests: the read at the step's middle against a continuous ring at 4 to 64 samples per UI:
  the phase-to-intensity on the ring's side, the RIN and the phase noise at a link's decision, within the leading term's size at the
  link's 30 GHz photodiode pole (0.143 % at 32 samples per UI, times (32 / rate)\ :sup:`2`), and time-domain runs inside their bands;
  the error's exact form and leading term against the package's ring; a drive's edge against an ODE solution of the ring's equation.
- Tests: against the recorded circulax ring modulator (conjugate envelope): the optical impulse
  response within 5e-5 of the 1 W field, by the core function and by the block; the small-signal response to its AC analysis
  within 1e-7 dB; the large-signal NRZ run, its voltage-dependent loss given to the core function, within 1e-5.
- Tests: the voltage form equals an ideal driver into a lumped electrode with its pole at
  R_s C_j, and the small-signal response takes its junction from the port.
- a finite extinction ratio refused with no regime, the two regimes' one notch and
  different zeros, a geometry's contradicting regime refused; a ``bias_v`` knob moving the operating point on one junction (every
  law, the loss with it); ``loss_shift_ratio`` 0 the block to the bit, the recursion against an RK4 integration at 1/64 of the step within
  1e-12 of the swing, a small sine at five frequencies within 1e-6 dB of the closed form (both references read at the hold's middle), the static slope's 14 % asymmetry; the
  abrupt law's shifts and levels to 1e-12 of the closed form; a table read as its law; self-heating's onset to 1e-6, its peak and
  fold where each level has them (against a dense grid), and the design point's figures; the steepest slope at :math:`1/\sqrt 3`
  half-widths.
- the thermal state off, or held, today's block to the bit; a still drive
  settling to the static state within 1e-9 of a half-width; a small step's time constant within 0.2 % of
  :math:`\tau_{th}/(1 + G)` at 10 ns (1.5 % at 1 ns, the ring's own response time, which falls as :math:`1/\tau_{th}`); the
  72-bit run above; the stepping against an RK4 integration of both equations at 200 ps within 2e-4 of the power's swing and 2e-5
  of the shift's, the output read at the middle of each sample; reads in pieces; two polarization components heating together.
- each knob moved through a link gives the ring built with that value (the
  data sheet's and the geometry's, the bias on one junction); the statistical engine refuses the ring's curve, and
  in the time domain the ring's output on a minimal link is its own process of the drive and carrier the run gave it, to 1e-12,
  with its thermal state too; the map of the eight items to the files above.

Not modelled
------------

The lock's dynamics (the static set point above), and self-heating beyond one thermal pole; two-photon and free-carrier absorption at high power (roughly 1.4 dB/cm at 3.4 mW beside a doped ring's
93 dB/cm); the junction's carrier dynamics beyond its RC; backscatter's splitting of the resonance; a coupling that changes with
wavelength; polarization beyond the TE component; the ring's other resonances, a free spectral range away; the drop port (a passive
add-drop ring is :doc:`RingFilter <ring_filter>`); light reflected back by the ring.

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
