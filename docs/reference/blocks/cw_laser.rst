CwLaser
=======

:class:`~linkelf.blocks.optical.CwLaser` is in ``linkelf.blocks.optical``.

What it models
--------------

A continuous-wave laser, the source of light of the external-laser architecture: a DFB laser whose
field reaches an external modulator through a :doc:`Coupler <coupler>`. It takes no input. It is the first block of a
side chain that feeds a modulator's second input, ``"carrier"``
(:meth:`Link.add_feed <linkelf.blocks.link.Link.add_feed>`), and a link refuses it anywhere else: on the through path, after
an electrical block, or inside a side chain.

Model and equations
-------------------

The complex envelope of the field, in √W (convention of :mod:`linkelf.core.signal.optical.field`):

.. math::

   E(t) = \sqrt{P_0\,(1 + n(t))}\; e^{j\phi(t)},

with :math:`P_0` the average power, :math:`\phi` a Wiener process whose change over a time :math:`\tau` has variance
:math:`2\pi\Delta\nu|\tau|` (:math:`\Delta\nu` the Lorentzian full linewidth), and :math:`n` the relative intensity noise, a
Gaussian process whose one-sided PSD is the RIN. The carrier frequency :math:`c/\lambda` travels with every chunk. The field
is :func:`~linkelf.core.signal.optical.laser.cw_laser_new` read chunk by chunk (:func:`~linkelf.core.signal.optical.laser.cw_laser_read`), which is the
field :func:`~linkelf.core.signal.optical.laser.cw_laser_field` gives on the whole run. With two polarization components the light is in the
first.

**Each noise as a number or a spectrum** (:doc:`/guide/laser_noise`). The RIN is a level in dB/Hz, a table
``(f_hz, dB/Hz)`` (read as a profile of the same points; from a first point at 0 Hz straight against frequency up to
the second), a callable, or a
:class:`~linkelf.core.noise.optical.laser.RinProfile`, the RIN spectrum type: one-sided, straight in dB against log frequency between its
points, so that a relaxation-oscillation peak given by a few points keeps its shape, with its integrated RIN over a band in closed
form. A table is held flat beyond its ends inside the run's band, 0 to :math:`f_s/2`, and the block warns when a held part, above
its last point or below its first, gives more than a tenth of the RIN's variance there, with that share
(:class:`~linkelf.core.noise.optical.laser.RinTableRangeWarning`). The run's shaper samples the RIN at :math:`k f_s/4096`, so it
resolves nothing below :math:`f_s/4096`. A RIN given as a string is refused, one that reads as a number too;
a table's frequencies increase. The phase noise is a linewidth, or ``phase_noise``, a
:class:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile` on the optical carrier built from a linewidth or from a frequency-noise
spectrum :math:`S_\nu(f)` in Hz²/Hz, :math:`S_\phi = S_\nu/f^2`, :math:`\mathcal{L} = S_\phi/2`, so a linewidth
:math:`\Delta\nu` is :math:`S_\nu = \Delta\nu/\pi` and :math:`\mathcal{L}(f) = (\Delta\nu/\pi)/(2f^2)`, -68.0 dBc/Hz at 1 MHz for 1
MHz. Beyond its points the profile is white frequency noise, :math:`\mathcal{L}` falling 20 dB a decade (``beyond="white_fm"``):
held flat below its first point it would drop the slow frequency noise that a ring or an echo turns into intensity noise. The
phase is the running sum of the frequency noise, :math:`\phi[k] = \phi[k-1] + 2\pi\,\delta\nu[k]/f_s`, the noise drawn by a
multirate stream (:func:`~linkelf.core.noise.streams.multirate_noise_new`) from :math:`f_{min}` (``phase_noise_f_min_hz``,
:math:`f_s/2^{24}` by default) to :math:`f_s/2`; below that the frequency noise is left out, a carrier offset a run cannot tell from
a fixed one, and the stream reports the variance it leaves out. A profile that is white frequency noise at every offset draws the
linewidth's Wiener phase. Where the frequency noise rises to low frequencies (flicker, :math:`1/f`), the phase's change over a delay
grows with the band's reach, :math:`\ln(1/(f_{min}\tau))`, and :func:`~linkelf.core.noise.optical.laser.phase_noise_variance_rad2`
gives it over a stated band. The block warns when the part below :math:`f_{min}` gives more than a tenth of the phase's change over
the line's coherence delay, the delay over which that change reaches 1 rad²
(:class:`~linkelf.core.noise.optical.laser.FrequencyNoiseBandWarning`), and when the profile's table, held as white frequency noise
beyond its points, ends inside the band or starts above :math:`f_{min}` and that held part gives more than a tenth
(:class:`~linkelf.core.noise.optical.laser.FrequencyNoiseTableRangeWarning`).

*Reference:* the linewidth, C. H. Henry, IEEE J. Quantum Electron. 18(2), 1982; intensity noise, G. P. Agrawal, *Fiber-Optic Communication Systems*, 4th ed., chapter 3.

Knobs
-----

.. block-knobs: CwLaser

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
   * - ``power_dbm``
     - dBm
     - ``0.0``
     - any
     - Average power. A knob.
   * - ``wavelength_nm``
     - nm
     - ``1310.0``
     - above 0
     - Vacuum wavelength of the carrier. A knob.
   * - ``linewidth_hz``
     - Hz
     - ``0.0``
     - 0 or more
     - Lorentzian full width at half maximum; 0 holds the phase. A knob.
   * - ``rin_db_per_hz``
     - dB/Hz
     - ``None``
     - a level, a table ``(f_hz, dB/Hz)``, a callable or a :class:`~linkelf.core.noise.optical.laser.RinProfile`
     - One-sided relative intensity noise; ``None``: none. A knob.
   * - ``polarizations``
     - —
     - ``None``
     - 1, 2 or ``None``
     - Components of the field it gives. ``None``: as :func:`~linkelf.system.config.configure` chooses for the link.
   * - ``phase0_rad``
     - rad
     - ``0.0``
     - any
     - Phase of the first sample.
   * - ``phase_noise``
     - dBc/Hz
     - ``None``
     - a :class:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile` with ``beyond="white_fm"`` and no spurs; keyword only
     - The phase noise as a profile on the optical carrier, in place of ``linewidth_hz``; not with a linewidth above
       0. ``None``: the linewidth.
   * - ``phase_noise_f_min_hz``
     - Hz
     - ``None``
     - :math:`f_s/2^{48}` to :math:`f_s/4096`, with a profile not white at every offset; keyword only
     - The lowest frequency of the profile's frequency noise a run draws; ``None``: :math:`f_s/2^{24}`. Lower draws more of a
       flicker's slow wander, for a few more of the stream's slower bands.

Noise
-----

Its RIN and its phase noise are declared once, in its :class:`~linkelf.blocks.stages.Source` stage, as
:class:`~linkelf.blocks.optical.OpticalNoise` (``<name>.rin``, quantity ``"intensity"``; ``<name>.phase``, quantity
``"phase"``), and realized by its own code from the generator the engine spawns for the block from the run's seed, so a run
is reproducible from (seed, link) and does not depend on the chunk size. A phase-noise profile is declared the same way, its level
the profile (unit ``"dBc/Hz"``).

Engine views
------------

**Time-domain engine (process view).** Each time the modulator it feeds takes a chunk, the engine runs the side chain first:
the laser is stepped with a chunk of the samples the drive holds (its values unused) and gives a ``"field"`` chunk of the
same start and length.

**Statistical engine.** An optical link's curves are not linear (the modulator's, the photodiode's square law), so the statistical
engine refuses it, its message naming the curved blocks and the time-domain engine, which runs it (:doc:`/guide/time_domain`). There the laser's RIN, given as a number, a table or a function alike, and its phase noise ride on its
field through the modulator, its optical filter and every block after it, as they act on the field. A RIN spectrum and a
phase-noise profile are drawn there too.

**Linear view.** None: it is a source.

Loop and modes
--------------

No loop drives it. Its settings are held for a run.

Relation to the standard
------------------------

The IEEE 802.3 optical PMDs specify RIN referred to OMA at the transmitter; that observable comes. No number
here is checked against a clause's text.

Validation
----------

- Tests: the block is :func:`~linkelf.core.signal.optical.laser.cw_laser_field` whatever the chunks, a
  stream read in pieces is the one-read field, two components hold the light in the first, its declarations, its refusals.
- Tests: through the engine, the phase-noise variance against the linewidth per sample and
  over a lag, the RIN's level, a run reproducible from its seed, the side chain over the drive's samples whatever the chunks.
- each RIN form (a level, a table, a callable, a profile)
  realizes its closed-form variance over 0 to :math:`f_s/2` and its density; a level and a table draw the field they drew before,
  sample for sample; a profile's log-frequency interpolation against a Lorentzian, its integrated RIN against the closed form of its
  power laws; the warning and its held share; a white profile draws the linewidth's phase; the stream draws a white spectrum as the
  linewidth does, the Lorentzian width read back from the field, and a :math:`1/f` frequency noise's phase change over a window
  against its closed form; RIN_xOMA of a shaped RIN against its density averaged over the method's band; the refusals.
- the block alone, and the EML's, for each form of each noise against
  its closed form; the refusals and the three warnings; a level, a table and a callable drawing the field the primitives drew before,
  sample for sample; a link of the laser alone through the time-domain engine against the same closed forms; the pattern walk's
  linewidth from a white profile.

Not modelled
------------

A relaxation-oscillation peak beyond what a RIN table or profile states, wavelength drift and chirp of the laser itself, light
reflected back into the cavity (optical feedback, which no laser block models, the directly modulated :doc:`Vcsel <vcsel>` included). The RIN and the phase noise are
drawn independently: where dispersion, a ring or a reflection turns the phase noise into intensity noise, the cross
term of a real laser's correlated noise is missing.

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import CwLaser
>>> tb = TimeBase(ui_s=1 / 106.25e9, samples_per_ui=4)
>>> laser = CwLaser("laser", tb, power_dbm=10.0, wavelength_nm=1271.0, linewidth_hz=1e6)
>>> out = laser.process(Chunk(np.zeros(8), 0, tb, "waveform", ""), laser.init_state(tb, np.random.default_rng(1))).out
>>> out.kind, out.n, round(float(np.mean(np.abs(out.values) ** 2)) * 1e3, 6)
('field', 8, 10.0)
>>> [d.source_id for d in laser.stages()[0].declares]
['laser.phase']
