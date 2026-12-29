Vcsel
=====

:class:`~linkelf.blocks.optical.Vcsel` is in ``linkelf.blocks.optical``.

What it models
--------------

A vertical-cavity surface-emitting laser modulated directly, the single electrical-to-optical block: a drive current, or the
voltage of a driver with its own impedance, in; field out. The laser is a device model: its carriers, its photons, its heat and its
junction's voltage are solved together in time, so its bandwidth, its ringing, its uneven edges, its turn-on delay, its rollover and its
noise follow from its physical values at whatever bias, temperature and driver it meets. No bandwidth and no noise level is typed in.

Model and equations
-------------------

A *law* holds the physics (:mod:`linkelf.core.signal.optical.vcsel`). There are two, behind one contract.

**The rate equations, built from figures** (:class:`~linkelf.core.signal.optical.vcsel.RateEquationLaw`). Carriers :math:`N`, photons
:math:`S` and temperature :math:`T`:

.. math::

   \frac{dN}{dt} = \frac{\eta (I - I_l(T))}{q} - R(N) - G S, \qquad
   \frac{dS}{dt} = \Big(G - \frac{1}{\tau_p}\Big) S + \beta R(N), \qquad
   \tau_{th} \frac{dT}{dt} = T_a - T + R_{th} (V I - P),

with the gain :math:`G = g (N - N_{tr}) - e S`. Papers print a laser's figures, not these coefficients, and
:meth:`~linkelf.core.signal.optical.vcsel.RateEquationLaw.from_figures` turns one into the other in closed form. The threshold and the slope give
the light; the D-factor, :math:`f_r = D \sqrt{I - I_{th}}`, gives :math:`g = (2\pi D)^2 q / \eta`; the damping
:math:`\gamma = K f_r^2 + \gamma_0` gives the rest. The K-factor is two effects, the photons' lifetime and the compression of the gain by
the light, and no small-signal figure says how it splits: ``photon_lifetime_share`` is a parameter of its own, assumed 0.7. The law gives its figures back
exactly at every current above threshold, but for the spontaneous light (``spontaneous_fraction``). It refuses figures no such laser can have,
and says why: too steep a slope for one photon per carrier, or a threshold too low for the gain its D-factor implies.

Heat moves the threshold, :math:`I_l = I_{th} ((T - T_{ref}) / T_w)^2`, and one figure, the current where the light rolls over, sets
:math:`T_w` in closed form. Where a measured bandwidth holds up at high current, ``gain_scale_k`` lets the gain steepen less with the carriers as the
laser heats, which slows the resonance and leaves the threshold and the slope alone. It is a fit to bandwidths and says nothing of the hot laser's transparency; the noise keeps the cool
laser's inversion, which a hot one, if anything, exceeds.

The law puts all the heat's cost into the threshold, none into the slope, since the L-I curve does not say which. It matters for a large swing: on the 4 um device below, 1 V into 50 ohm gives a static
extinction ratio of 9.5 dB with the heat in the threshold and 7.8 dB with it in the slope. A device with no rollover in range, as the 3 um one, has no such choice to make.

**The quantum-well circuit** (:class:`~linkelf.core.signal.optical.vcsel.QuantumWellLaw`). The five coupled circuits of A. Grabowski et al.,
J. Lightwave Technol. 39(10), 2021: the pad and the mesa, the junction's voltage from the quasi-Fermi levels, carriers above the barriers and in the wells,
photons and heat, every coefficient with its temperature terms. It exists to check the equations and the solver on a device whose every value is published.

**The driver is part of the laser.** The laser's voltage is not a linear function of its current, and its capacitance discharges through the
driver's resistance. So ``drive_port``, a :class:`~linkelf.blocks.network.TxPort` of R and C, goes into the laser's own equations. A parasitic pole measured
from 50 ohm gives the capacitance, and another driver then gives another pole. With no port the input is the current of an ideal source. The bias
comes apart from the modulation, through an ideal bias tee (``bias_a``), since it sets the steady state the run starts from, heat included. A driver built as a circuit is :doc:`LaserDriver <laser_driver>`.

**The package** between them, a flip-chip bump or a bond wire (:func:`~linkelf.profiles.vcsel.laser_package`), is a pad at the driver's end, a series resistance and inductance, and a capacitance at the laser's. With 10 pH between
some tens of femtofarads it rings at hundreds of gigahertz, far faster than the light. Its linear part, the junction's slope at the bias in it, is therefore stepped exactly, and only what the junction's curve adds is integrated, twice as finely as the
carriers. It costs a run about 1.4 times the bare laser's time. A laser's published response was measured at its own pads, so the capacitance fitted to it holds the pad already: a package adds what lies beyond.

**The chirp.** :math:`d\varphi/dt = (\alpha/2)\, g (N - N_{bias})`, the carriers' gain against its value at the bias: the transient part,
:math:`(\alpha/2)\, d(\ln P)/dt`, and the adiabatic part, a frequency that follows the light. :math:`\alpha > 0` raises the frequency as the light rises.

**In time.** The drive is held over each sample, the light read at its middle, and each sample stepped in two substeps or more, their number set
from the fastest rate at the bias. A sample whose light or whose settled current is faster is split further, by the state before it and its own drive alone, so the result does not depend on the chunks, to the last
bit. A drive that takes the laser out of its law's range is refused with the sample's number. A run of 100,000 symbols at 32 samples each takes about 13 s with the law from figures and 45 s with the
quantum-well circuit on a desktop computer.

**Published devices.** :mod:`linkelf.profiles.vcsel` holds four entries for three devices, every value marked given, read, derived, fitted, assumed or corrected:

.. list-table::
   :header-rows: 1
   :widths: 20 40 40

   * - Name
     - Device
     - What rests on assumption
   * - ``micro_1060nm_3um``
     - 1060 nm, backside emission, 3 um aperture, for a multicore fiber (W. Zhang, M. Hu, 2026)
     - its noise, chirp factor, capacitance, thermal resistance and photon lifetime: the paper gives its L-I and V-I curves and its response, the response's dB read here as optical. How its damping splits between K and
       :math:`\gamma_0` is a choice: the figure barely tells them apart
   * - ``micro_1060nm_3um_electrical``
     - the same device with the response's dB read as electrical
     - the same; the paper does not say which it plots. The optical reading fits better (0.51 dB rms against 0.76). This page and the example use it; a link is best shown with both
   * - ``sm_1060nm_4um``
     - 1060 nm, single mode, 4 um aperture (E. Simpanen et al., 2019)
     - its injection efficiency, photon lifetime and recombination order; :math:`\gamma_0` and ``gain_scale_k`` are fitted
   * - ``mm_850nm_7um``
     - 850 nm, multimode, 7 um aperture (A. Grabowski et al., 2021)
     - nothing assumed in the circuit but what "room temperature" is; two printed values corrected

**The two corrections.** As printed, the 850 nm device's tables do not give its paper's own simulated curves. The cladding's band gap is printed as growing with
temperature; with the sign its other two gaps have, the light follows the paper's curves to 0.03 mW rms, not 0.8. Two of the three mesa capacitances look exchanged; exchanged back, the
response at 4 mA follows to 0.15 and 0.24 dB rms, not 2. The first is all but certain. The second is an inference: changing the third capacitance alone fits as well.
Its spontaneous light is taken from Einstein's relation, as the authors' later paper on its noise does.
Its Auger coefficient is negative, which is unphysical, and is used as printed because the paper's curves need it. ``vcsel_law("mm_850nm_7um", printed=True)`` gives the printed set.

*Reference:* the circuit and its noise, A. Grabowski et al., J. Lightwave Technol. 39(10), 2021, and 2022; the rate equations, L. A. Coldren, S. W. Corzine and M. L. Masanovic, *Diode Lasers and Photonic Integrated Circuits*. The published lasers of the catalogue, each value with its own source: :mod:`linkelf.profiles.vcsel`.

Knobs
-----

.. block-knobs: Vcsel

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
   * - ``law``
     - —
     - ``None``
     - a :class:`~linkelf.core.signal.optical.vcsel.RateEquationLaw` or a :class:`~linkelf.core.signal.optical.vcsel.QuantumWellLaw`; required
     - The laser's physics; a published device's from :func:`~linkelf.profiles.vcsel.vcsel_law`.
   * - ``bias_a``
     - A
     - ``0.0``
     - above 0; required
     - The bias current. A knob.
   * - ``chirp_alpha``
     - —
     - ``0.0``
     - any
     - The linewidth enhancement factor. A knob.
   * - ``ambient_c``
     - C
     - ``None``
     - any
     - Ambient temperature; ``None``: the law's. A knob.
   * - ``langevin``
     - —
     - ``False``
     - ``True`` or ``False``
     - Draw the laser's own noise, from its law.
   * - ``rin_db_per_hz``
     - dB/Hz
     - ``None``
     - as :doc:`CwLaser <cw_laser>`
     - Or a stated RIN on the light. With ``langevin`` too the noise is counted twice, and the block warns. A knob.
   * - ``polarizations``
     - —
     - ``None``
     - 1, 2 or ``None``
     - Components it gives; ``None``: as :func:`~linkelf.system.config.configure` chooses.
   * - ``drive_port``
     - —
     - ``None``
     - a :class:`~linkelf.blocks.network.TxPort` with ``r_ohm`` above 0 and ``c_f``; keyword only
     - The driver's output. A Thevenin port takes V, half its open-circuit voltage; a Norton port its source current in A. ``None``: an ideal current source, in A.
   * - ``package``
     - —
     - ``None``
     - a :class:`~linkelf.core.signal.analog.laser_driver_contract.LaserPackage`; keyword only
     - What joins the driver to the laser; ``None``: nothing.
   * - ``peaking_h``
     - H
     - ``0.0``
     - 0 or more; keyword only
     - A shunt-peaking coil in series with ``drive_port``'s resistance.
   * - ``substeps``
     - —
     - ``None``
     - even, 2 or more; keyword only
     - Substeps per sample; ``None``: from the fastest rate at the bias.

Noise
-----

``langevin`` draws the forces on the carriers and the photons, each process a Poisson process and the two forces correlated through the light they share
(:mod:`linkelf.core.noise.optical.vcsel`). The RIN they give peaks at the resonance and falls with the bias.

**The light inside and the light that leaves** do not have the same noise. A photon that leaves is one lost from the cavity, so the randomness of the leaving, shot noise outside, also moves the light inside, with the
opposite sign, and part of the two cancel. :meth:`~linkelf.core.signal.optical.vcsel.VcselLaw.rin` gives the leaving light's RIN less its shot noise, which is what a measurement quotes; it can be below 0 at some frequencies, where the light
is quieter than shot noise, so a level in dB is taken of a band's average or of the sum with :func:`~linkelf.core.noise.optical.vcsel.shot_rin`. With ``cavity=True`` it gives the light's inside. **A run draws the noise of the light
inside**, and the block declares that one, since a photodiode after it adds its full shot noise and cannot know what was lost between. A run is therefore too noisy, by:

.. list-table:: RIN averaged over 0.1 to 25 GHz, dB/Hz, and what the detected noise, shot noise with it, is too high by
   :header-rows: 1
   :widths: 40 20 20 20

   * - Device and bias
     - Leaving
     - Drawn
     - Detected, too high by
   * - ``sm_1060nm_4um``, 4 mA
     - -154.9
     - -151.4
     - 2.4 dB
   * - ``micro_1060nm_3um``, 5 and 7 mA
     - -151.0, -155.7
     - -149.7, -153.4
     - 1.2, 1.8 dB
   * - ``micro_1060nm_3um_electrical``, 5 and 7 mA
     - -156.1, -163.5
     - -152.9, -156.9
     - 2.4, 3.5 dB
   * - ``mm_850nm_7um``, 5 and 9 mA
     - -141.8, -149.2
     - -141.5, -148.7
     - 0.2, 0.5 dB

That is for every photon caught; light lost on the way brings the true noise up toward the run's.

Through the chirp factor the carriers' noise is phase noise as well, correlated with the RIN. A measured RIN can be stated in its place. The drive's own noise is the driver's and the shot
noise of detection the :doc:`Photodetector <photodetector>`'s.

Engine views
------------

**Time-domain engine (process view).** A ``"waveform"`` chunk of the drive in, a ``"field"`` chunk out.

**Statistical engine.** The laser is not linear, so the statistical engine refuses a link with it and names it (:doc:`/guide/time_domain`).

**Linear view.** None; :meth:`~linkelf.blocks.optical.Vcsel.small_signal_response` and :meth:`~linkelf.blocks.optical.Vcsel.bandwidth_hz` give the response about the bias.

Loop and modes
--------------

No loop drives it. It cannot be bypassed: it turns a drive into a field.

Relation to the standard
------------------------

As for :doc:`MachZehnder <mach_zehnder>`: the 802.3 PMDs specify the transmitter at the fiber.

Validation
----------

- Tests: the figures a law is built from come back to 1e-9; the response, the electrical divider and the RIN against closed forms;
  the stream's small signal and noise against the linearization; the energy balance; turn-on from below threshold; the chirp's two parts; a record cut anywhere is the record to the bit.
- Tests: the block alone, its settings, noises and refusals, and a minimal link in both engines.
- Tests: three published devices, each check against a criterion written beside the published curves. The first
  run, whose noise and eyes were computed blind, stays as it was written, its misses with it.

What agrees:

- the 850 nm device's light, voltage, temperature, wavelength, response and reflection with its paper's simulated curves;
- its RIN at nine operating points, blind: every peak within 1.2 dB and 5 % in frequency. All nine lie high, by 0.7 to 1.2 dB, a bias no one has explained. The paper plots a power that follows the photon number, so this is the light inside;
- its eyes, after a review found the first run's drive too large. The paper's own noiseless eye, in milliwatts, settles at 2.42 and 4.45 mW, which 380 mV at the laser's terminals gives (2.43 and 4.46) and 380 mV into 50 ohm does not (1.91 and
  4.98). The flat parts of the paper's eyes are thick at the laser's output already, but only for the longer pattern: a slow wander, as a bias tee with a low corner gives. The paper calls its bias tee ideal, so the corner is an inference: 12 MHz, fitted to
  one eye's opening, puts the fifteen other figures of the four eyes within 0.03 of the published ones, and widens the laser's own eye from the short pattern to the long by 0.24 mW where the paper's widens by 0.20;
- the 1060 nm single-mode device's light within 0.01 mW rms, its bandwidth at 4 mA (22.5 GHz against 22.1), and its average RIN at 4 mA (-154.9 dB/Hz against -157).

What does not:

- without that corner the 850 nm eyes are 0.50 to 0.81 of their height open against 0.40 to 0.60; and with or without it the light overshoots to 5.07 mW where the paper's reaches 4.87;
- the 1060 nm single-mode device at its paper's 1 V peak to peak, which the paper does not place. Into 50 ohm its extinction ratio is 10.7 dB and its chirp +15 and -14 GHz; at the laser's terminals 5.5 dB and +9 and -9 GHz. The published 6.8 dB, +8 and
  -15 GHz lie between or beside them, and neither reading gives all three;
- that device's voltage, 0.10 V rms, most of it at and below 0.5 mA where the fitted junction bends too softly; from 1 to 6.5 mA it is within 0.05 V.

Not modelled
------------

Transverse modes and mode partition noise, spatial hole burning, heat's effect on the slope, light reflected back into the laser, polarization switching, aging, the wavelength's drift with heat within a run, and spontaneous
emission's own share of the linewidth. One laser is modelled: an array's spread from laser to laser and the crosstalk between its lasers, electrical or thermal, are not covered.

Example
-------

>>> import numpy as np
>>> from linkelf.blocks import TxPort, Vcsel
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.profiles.vcsel import vcsel_law
>>> tb = TimeBase(ui_s=1 / 32e9, samples_per_ui=32)
>>> v = Vcsel("vcsel", tb, vcsel_law("sm_1060nm_4um"), bias_a=4e-3, drive_port=TxPort("drv", r_ohm=50.0))
>>> round(v.bias_point().power_w * 1e3, 2), round(v.bandwidth_hz() / 1e9, 1)            # published: 1.7 mW, 22.1 GHz
(1.72, 22.5)
>>> out = v.process(Chunk(np.zeros(64), 0, tb, "waveform", "V"), v.init_state(tb, np.random.default_rng(1))).out
>>> round(float(np.abs(out.values[-1]) ** 2) * 1e3, 2)
1.72
