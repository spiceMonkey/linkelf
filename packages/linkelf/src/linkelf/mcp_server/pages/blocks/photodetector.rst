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
