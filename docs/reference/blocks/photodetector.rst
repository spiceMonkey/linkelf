Photodetector
=============

:class:`~linkelf.blocks.optical.Photodetector` is in ``linkelf.blocks.optical``.

What it models
--------------

A PIN photodiode, the optical-to-electrical interface: field in, current (A) out, into the :doc:`Tia <tia>`. Its square law,
its bandwidth, its dark current and its shot noise; and, given its equivalent circuit, its capacitance and shunt
resistance as its output port, so that what follows it (a bond wire, a package, the TIA's input) loads it as it does.

Model and equations
-------------------

.. math::

   i(t) = h_{pd} * \Bigl(R \sum_p |E_p(t)|^2 + i_{shot}(t)\Bigr) + I_d,

the square law summing the power of every polarization component (:func:`~linkelf.core.signal.optical.photodetector.photocurrent_a`), a
response :math:`h_{pd}` on the photocurrent and on its shot noise, and the dark current.

**Two forms**. *Lumped*: ``bandwidth_hz`` is one pole, the diode's RC and transit time as one, before a port with
no capacitance. *Its circuit* (``c_pd_f``, and ``r_sh_ohm`` and ``r_pd_ohm``): the current source, C_PD and R_sh in parallel, R_PD
in series; :meth:`~linkelf.blocks.optical.Photodetector.output_circuit` gives them as the Norton port the section after it starts
from, so the RC is the network's and counted once. ``bandwidth_hz`` is then the diode's total, into ``bandwidth_load_ohm`` (50 ohm),
its RC included, as data sheets quote it, and the block keeps only the transit term, solved exactly from that total and the RC
(:func:`~linkelf.core.signal.optical.photodetector.transit_for_total_bandwidth`): a pole, :math:`1/(1 + j f/f_t)`, or the uniform
generation's :math:`2(u - 1 + e^{-u})/u^2`, :math:`u = j \omega \tau` (``transit_form="uniform"``; its -3 dB at
:math:`f\tau = 0.5533`, its magnitude falling monotonically with no nulls; run as an FIR whose taps are the triangle under a
linear-interpolation kernel, so its mean delay is the analog's :math:`\tau/3` exactly and it adds no phase of its own); or ``transit_time_s`` given in its place. The 100G pluggable's 40 fF and 10 kohm into 50 ohm give an RC
of 79.6 GHz, so a 50 GHz total leaves a transit pole at 75.55 GHz. Shot noise is drawn per sample from the
instantaneous noiseless current of the junction, :math:`i_j = R \sum_p |E_p|^2 + I_d`, before the pole: Gaussian with variance
:math:`2 q i_j B`, :math:`B = f_s/2` the band of the samples
(:func:`~linkelf.core.noise.optical.shot.shot_noise_density_a2_per_hz`), so the higher levels carry more. The junction's shot
current passes the diode's response as the signal does, so at the output its one-sided density is
:math:`2 q i_j |H_{pd}(f)|^2`.

**From a device.** The figures above can come from a diode's geometry in place of a data sheet:

- light along a waveguide: the germanium diodes of :mod:`linkelf.core.signal.optical.waveguide_photodiode`;
- light through the face, as from a fiber or a VCSEL: :class:`~linkelf.core.signal.optical.pin_photodiode.SurfacePin`. Its absorber's
  thickness d and its diameter D give everything: the responsivity
  :math:`(q\lambda/hc)(1 - e^{-\alpha d})`, twice through with a reflecting contact; the capacitance
  :math:`\varepsilon \pi D^2 / 4d` with its edge's; and the transit response, each photon's electron and hole drifting from where the
  light was absorbed. A thicker absorber takes more light and holds less charge, and its carriers take longer, so into a load the
  bandwidth has a best thickness. :meth:`~linkelf.core.signal.optical.pin_photodiode.SurfacePin.from_response` takes the thickest
  absorber that meets a bandwidth at the diameter a spot needs, or says why none does;
- blue light in a standard process's own silicon, as from a :doc:`micro-LED <micro_led>`: :class:`~linkelf.core.signal.optical.lateral_photodiode.LateralPin`, thin p and n fingers side by side. Silicon takes blue light within 0.2 to
  0.3 um of its surface, so its films set the light it takes, the gap between the fingers the carriers' path, and the capacitance is that of thin lines, a few femtofarads where a plate's would be tens.
  :meth:`~linkelf.core.signal.optical.lateral_photodiode.LateralPin.from_response` takes the widest gap that meets a bandwidth.

All give the block with ``photodetector(name, timebase, r_sh_ohm=...)``. :mod:`linkelf.profiles.photodiode` holds published
surface-illuminated diodes, each value marked by where it comes from. The model against them, from the layers and diameters printed but
where the table says a layer is derived:

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * - Device
     - Published
     - Model
   * - 1060 nm InGaAs, 52 fF and 30 GHz (2027 abstract; its layers derived from these two)
     - about 0.6 A/W, an estimate
     - 0.57 A/W; 0.34 to 0.67 over what is not published (below)
   * - 850 nm GaAs, 0.75 um, 20 um across, coated (2018)
     - 26 GHz, about 0.3 A/W
     - 27.9 GHz, 0.34 A/W; its capacitance's slope against area gives 0.74 um
   * - 850 nm GaAs, layers printed (2001)
     - 10 um: 31 to 34 GHz; 20 um: 19 to 23; 40 um: 14 to 16; 60 um: 9 to 12
     - 33.9, 31.9, 20.6 and 11.5 GHz
   * - 1.85 um of InGaAs, 143 fF (1995)
     - above 14.8 GHz
     - 13.0 GHz; its transit alone 17.1
   * - 2.5 um of InGaAs on GaAs, 60 um, 0.5 pF (2006)
     - 8 GHz, 0.6 A/W
     - 5.4 GHz; 0.99 A/W coated, 0.68 bare

It holds where a device is limited by its transit alone or by its capacitance alone. Between the two, on the 2001 device's 20 to 50 um
sizes, it is 28 to 52 % fast: that paper gives neither its pads' capacitance nor its series resistance, and the model has neither, which could
explain the larger sizes but not the 20 um one. On the 2006 device it is a third slow. So a bandwidth from the layers alone can be off by half, and a
measured capacitance or bandwidth should replace it where there is one.

The 1060 nm device's series resistance, its holes' velocity and its alloy are not published. Over 0 to 25 ohm, 4.0 to 4.8e4 m/s (its mean field, 52
kV/cm, lies at the low end of the measured range) and 1.0 to 2.0e6 /m of absorption: with its published 52 fF and 30 GHz held, 0.34 to 0.67
A/W; with the catalogue's layers held, 24 to 33 GHz into 50 ohm and 0.43 to 0.65 A/W. The velocities quoted for GaAs hold above 100
kV/cm, twice the field of the devices here: electrons are faster there and holes slower.
:meth:`~linkelf.core.signal.optical.pin_photodiode.SurfacePin.check` says so for each.

Of the lateral diodes, one is published with figures: a 30 um square with 2.5 um gaps in 130 nm of silicon over a buried oxide, below 10 fF and about 50 % efficient at 420 nm (B. Pezeshki et al., paper F3A.1, OFC 2021). The model gives 7.8 fF; and 37 % under a quarter wave of oxide or 26 % bare,
since what covers the silicon is not printed, with nothing collected from under the fingers (52 % with all of it); its carriers' transit alone is 11 GHz at an assumed 3 V.

Of the 15 um one, 2.5 um gaps in the substrate of a 130 nm process (B. Pezeshki, CS MANTECH 2022), the model gives 0.21 A/W. The paper says about 1 uA with no attenuation, and its error ratios end at 9.3 uW: 0.11 A/W, if that is the same light and it was measured at the photodiode. Assumed in both, as neither source prints it: 3 V of bias, the
built-in voltage, the silicon's doping, a quarter wave of oxide over it, every carrier made between the fingers collected (``quantum_efficiency`` 1) and none from under them; in the 15 um one its fingers' 1 um too.

*Reference:* G. P. Agrawal, *Fiber-Optic Communication Systems*, 4th ed.; E. Säckinger, *Broadband Circuits for Optical Fiber Communication*. The published photodiodes of the catalogue, each value with its own source: :mod:`linkelf.profiles.photodiode`.

Knobs
-----

.. block-knobs: Photodetector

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
   * - ``responsivity_a_per_w``
     - A/W
     - ``1.0``
     - 0 or more
     - R; :func:`~linkelf.core.signal.optical.photodetector.quantum_responsivity_a_per_w` gives it from a quantum efficiency. A knob.
   * - ``bandwidth_hz``
     - Hz
     - ``None``
     - below fs / 2
     - Lumped: the diode's pole (RC and transit time as one); ``None``: none. With ``c_pd_f``: its total into
       ``bandwidth_load_ohm``, its RC included, from which its transit term is solved. A knob. Before a TIA built from
       its circuit at the summing node, which holds the diode's capacitance, only its transit time and series resistance.
   * - ``dark_current_a``
     - A
     - ``0.0``
     - 0 or more
     - I_d, which carries shot noise as the photocurrent does. A knob.
   * - ``shot_noise``
     - —
     - ``True``
     - flag
     - Whether its shot noise is realized. A knob.
   * - ``c_pd_f``
     - F
     - ``None``
     - 0 or more
     - C_PD, its circuit's capacitance: the block keeps the transit term, and its port carries the RC.
   * - ``r_sh_ohm``
     - ohm
     - ``inf``
     - above 0
     - R_sh, its shunt resistance, with ``c_pd_f``.
   * - ``r_pd_ohm``
     - ohm
     - ``0.0``
     - 0 or more
     - R_PD, its series resistance, with ``c_pd_f``: a per-leg series part after its port.
   * - ``transit_time_s``
     - s
     - ``None``
     - above 0
     - Its transit time, given in place of ``bandwidth_hz``.
   * - ``transit_form``
     - —
     - ``'pole'``
     - ``"pole"``, ``"uniform"``
     - The transit term: one pole, or uniform generation over the depletion region.
   * - ``bandwidth_load_ohm``
     - ohm
     - ``50.0``
     - above 0
     - The load ``bandwidth_hz`` is quoted into, with ``c_pd_f``.
   * - ``pole``
     - —
     - derived
     - —
     - The pole's :class:`~linkelf.blocks.linear.RationalFilter` (lumped, or the transit pole), or None.
   * - ``transit_hz``
     - Hz
     - derived
     - —
     - The transit pole's frequency where it has one: the uniform form's equal-delay pole, 3 / (2 pi tau), for the uniform form.

Noise
-----

Shot noise, declared once in its :class:`~linkelf.blocks.stages.Source` stage as an
:class:`~linkelf.blocks.optical.OpticalNoise` (``<name>.shot``, quantity ``"current"``, level 2q per ampere, signal-dependent)
and realized by its own code from a white stream seeded from the run, so it does not depend on the chunk size. It is drawn
per sample from the junction's own current, the square law's with the dark current, and added before the diode's pole, which
filters it with the photocurrent: at the block's output its one-sided density is 2 q i \|H_pd(f)\|\ :sup:`2`, and its
variance 2 q i times the integral of \|H_pd\|\ :sup:`2` from 0 to f_s / 2.
With no pole it is white to f_s / 2. The
pole is the run's sampled one, so the variance is the sampled pole's, a little below the analog pole's 2 q i (pi / 2) f_3dB:
with a 40 GHz pole at 53.125 GBd, 0.77 of it at 8 samples per UI, 0.87 at 16, 0.93 at 32 and 0.96 at 64 (the sampled pole
falls to 0 at f_s / 2, where the analog one still passes; a run's own figure is 2 q i (f_s / 2) times the sum of the pole's
squared impulse response). What
follows, the TIA, shapes it further as it shapes the signal; the TIA's own noise is declared on the TIA.

Engine views
------------

**Time-domain engine (process view).** A ``"field"`` chunk in, a ``"waveform"`` chunk of unit ``"A"`` out. Its
:class:`~linkelf.blocks.stages.TransferCurve` holds the square law and runs.

**Statistical engine.** Square-law detection has no pulse response: the current for two symbols together is not the sum of the
currents for each, so the statistical engine refuses a link with it, its message naming the curved blocks and the time-domain
engine, which runs it (:doc:`/guide/time_domain`). There its shot noise 2 q (i + I_d) follows the current itself.

**Linear view.** None: the square law is nonlinear.

Loop and modes
--------------

No loop drives it. It cannot be bypassed: it turns a field into a current.

Relation to the standard
------------------------

The 802.3 PMDs specify the receiver by its stressed sensitivity, an observable of a whole receiver
(:mod:`linkelf.system.stressed_rx`).

Validation
----------

- Tests: the square law summed over the components with the dark current, the pole on the
  current, shot-noise variance 2qiB per sample on two levels, chunk independence, its declaration, no noise on no current.
- Tests: after a pole, the shot noise's variance against 2 q i times the integral of
  the pole's squared response, its spectrum the pole's, level by level from the unfiltered current.
- Tests: through the engine, shot-noise variance 2qiB per sample and its rise with the level,
  the current into a TIA and a decision.
- Tests: the whole front end, the photodiode's port, a bond and a TIA referred to its pin,
  against a nodal solve, and the warnings where a front end is given twice.

- Tests: the lateral silicon device, alone: its films against the reflections' recursion, its fingers' capacitance against a solved field, its transit against carriers drawn, a bandwidth's
  gap and back, its refusals, the block it gives, and the published devices.
- Tests: the surface-illuminated device below, alone: its transit response against every carrier's
  induced current, by quadrature and followed in time; its edge capacitance against an exact solve; the geometry from a response and
  back; its refusals; the block it gives; and the published devices.

Not modelled
------------

An APD's gain and excess noise, saturation, a responsivity that varies with the wavelength, a series inductance of its own
(its bond is a part of the section), the slow tail of carriers generated outside the depletion region, and a capacitance that moves
with the bias (D11 of the check). A :doc:`Tia <tia>` built from its circuit at the summing node takes the
capacitance in its :math:`C_T`: before it the diode should hold only its transit time (``transit_time_s``); a section between them
that is not a high-impedance current source is refused. Referred to its pin, the TIA takes any
section.

Where a front end is given twice the link warns (:class:`~linkelf.blocks.optical.FrontEndDoubleCountWarning`), once per link and
photodiode however often the link is built again on the way to a run: a lumped ``bandwidth_hz`` before a port that holds a
capacitance; a circuit with no port, or another port (its capacitance or its R_sh another), after it; a circuit TIA holding C_pd
behind one, or behind a lumped diode (its RC in its pole); a TIA's quoted source beside a modelled one, or a lumped diode driving it
directly.

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import Photodetector
>>> tb = TimeBase(ui_s=1 / 106.25e9, samples_per_ui=4)
>>> pd = Photodetector("pd", tb, responsivity_a_per_w=0.8, dark_current_a=1e-8, shot_noise=False)
>>> x = Chunk(np.full((2, 3), np.sqrt(0.5e-3) + 0j), 0, tb, "field", "sqrt(W)", carrier_hz=229e12)
>>> out = pd.process(x, pd.init_state(tb, np.random.default_rng(1))).out
>>> out.unit, np.round(out.values * 1e3, 9).tolist()
('A', [0.80001, 0.80001, 0.80001])

From a device: a 1060 nm diode for 25 GHz into 50 ohm with a 10 fF pad, its spot 14 um across.

>>> from linkelf.core.signal.optical.pin_photodiode import SurfacePin
>>> d = SurfacePin.from_response(bandwidth_hz=25e9, spot_m=14e-6, load_ohm=50.0, c_extra_f=10e-15, bias_v=4.0)
>>> round(d.absorber_m * 1e6, 2), round(d.diameter_m * 1e6, 1), round(d.responsivity_a_per_w, 2), round(d.c_pd_f * 1e15, 1)
(0.93, 21.2, 0.65, 49.3)
>>> d.photodetector("pd", tb, r_sh_ohm=1e6).c_pd_f == d.c_pd_f
True
