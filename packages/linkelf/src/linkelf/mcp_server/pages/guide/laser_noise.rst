Give a laser's noise as a number or a spectrum
==============================================

A laser's relative intensity noise (RIN) and its phase noise are each given as a number or as a spectrum, on the laser blocks
(:doc:`CwLaser </blocks/cw_laser>`, :doc:`Eml </blocks/eml>`) and in a design profile. A number is what a
data sheet quotes: a flat RIN in dB/Hz, a linewidth in Hz. A spectrum is what a measurement shows: a RIN that peaks at the laser's
relaxation oscillation, a frequency noise that rises toward low frequencies. The example
(:ref:`sphx_glr_auto_examples_guide_plot_guide_laser_noise.py`) gives one laser numbers and another spectra, draws both fields and
reads each noise back from them. The function pages are :doc:`/api/core.noise.optical.laser`, :doc:`/api/core.noise.phase_noise`,
:doc:`/api/core.signal.optical.laser` and :doc:`/api/profiles.laser_noise`.

.. raw:: html

   <pre class="mermaid">
   flowchart LR
     N1["RIN: dB/Hz"] --> L["laser&lt;br/&gt;rin_db_per_hz"]
     S1["RIN spectrum&lt;br/&gt;RinProfile"] --> L
     N2["linewidth: Hz"] --> W["Wiener phase&lt;br/&gt;2 pi Delta_nu tau"]
     S2["frequency noise&lt;br/&gt;S_nu in Hz²/Hz"] --> P["PhaseNoiseProfile&lt;br/&gt;on c / lambda"]
     P -->|"white at every offset"| W
     P -->|"shaped"| F["frequency stream&lt;br/&gt;fs / 2^24 to fs / 2,&lt;br/&gt;summed into the phase"]
     W --> E["field&lt;br/&gt;sqrt(P0 (1 + n)) e^(j phi)"]
     F --> E
     L --> E
   </pre>

The RIN
-------

``rin_db_per_hz`` takes four forms. A level in dB/Hz is white RIN over 0 to f_s / 2. A table ``(f_hz, dB/Hz)`` is read as a
profile of the same points, straight in dB against log frequency, and is held beyond its ends (before it, a table ran
straight against linear frequency, 40 % less noise between -155 dB/Hz at 1 GHz and -140 at 15 GHz). From a first point at 0 Hz it
runs straight against frequency up to the second. A callable ``f_hz -> dB/Hz`` is read on
the run's grid. A :class:`~linkelf.core.noise.optical.laser.RinProfile` is the RIN spectrum type. It is one-sided in dB/Hz, the same
number as dBc/Hz, and it runs straight in dB against log frequency between its points, as a phase-noise profile does, so a
relaxation-oscillation peak given by a few points keeps its shape and each segment is a power law. Its integrated RIN over a band,
the variance of delta P / P_0 there, is in closed form (:meth:`~linkelf.core.noise.optical.laser.RinProfile.variance`,
:meth:`~linkelf.core.noise.optical.laser.RinProfile.integrated_db`). A profile is built from points or read from a two-column table,
text or JSON (:meth:`~linkelf.core.noise.optical.laser.RinProfile.from_file`). A level draws the field it always drew, sample for
sample.

.. code-block:: python

   numbers = CwLaser("numbers", tb, power_dbm=3.0, wavelength_nm=1310.0, rin_db_per_hz=-145.0, linewidth_hz=2e6)
   spectra = CwLaser("spectra", tb, power_dbm=3.0, wavelength_nm=1310.0, rin_db_per_hz=rin_profile("dfb_1310_ro15ghz"),
                     phase_noise=laser_phase_noise("dfb_1310_ro15ghz"), phase_noise_f_min_hz=1e3)
   r = spectra.rin_db_per_hz
   print(f"RIN peak {float(r.rin_db(15e9)):.1f} dB/Hz at 15 GHz over {float(r.rin_db(1e6)):.1f} dB/Hz at 1 MHz")
   for band in ((0.0, 50e9), (0.0, fs / 2)):
       print(f"integrated RIN {band[0] / 1e9:.0f} to {band[1] / 1e9:.0f} GHz: spectrum {r.integrated_db(*band):.1f} dB, "
             f"-145 dB/Hz flat {10 * np.log10(10 ** -14.5 * (band[1] - band[0])):.1f} dB")
   print(f"L(1 MHz) of a 1 MHz linewidth: {float(PhaseNoiseProfile.from_linewidth(1e6, 228.85e12).l_dbc_hz(1e6)):.2f} dBc/Hz")

A table that ends inside the run's band is held flat at its last level up to f_s / 2, and at 32 samples per UI that band reaches far
past a measurement's: 850 GHz at 53.125 GBd. Below its first point it is held at its first level down to 0 Hz. Where either held part
gives more than a tenth of the RIN's variance over the band, as a clock's left-out jitter is reported, the laser warns when a run
starts it (:class:`~linkelf.core.noise.optical.laser.RinTableRangeWarning`), with where the table ends or starts, the level it holds
and the share of the RIN's variance that the held part gives. :func:`~linkelf.core.noise.optical.laser.rin_table_note` gives the same
text without a run. Give the table over 0 to f_s / 2, or end it with points that say what lies beyond. The run's shaper samples the
density at k f_s / n_fft (n_fft = 4096), so it resolves nothing below f_s / n_fft, 415 MHz at 1.7 THz. A string is refused, one
that reads as a number too; a profile's named spectrum is read by :func:`~linkelf.profiles.laser_noise.rin_setting`:

.. code-block:: python

   short = RinProfile.from_points([(1e9, -155.0), (15e9, -140.0), (50e9, -160.0)])
   with warnings.catch_warnings(record=True) as caught:
       warnings.simplefilter("always", RinTableRangeWarning)
       CwLaser("short", tb, rin_db_per_hz=short).init_state(tb, np.random.default_rng(0))
   print(caught[0].category.__name__, ":", caught[0].message)

The phase noise
---------------

``linewidth_hz`` is white frequency noise of Delta_nu / pi Hz²/Hz, a Wiener phase whose change over a time tau has variance
2 pi Delta_nu tau. ``phase_noise`` takes a :class:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile` on the optical carrier c / lambda
in its place, the class a PLL's output uses, with two constructors for a laser:
:meth:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile.from_linewidth`, L(f) = (Delta_nu / pi) / (2 f²), -68.0 dBc/Hz at 1 MHz
for 1 MHz, and :meth:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile.from_frequency_noise`, from S_nu in Hz²/Hz with
S_phi = S_nu / f² and L = S_phi / 2. A file in Hz²/Hz is read by :meth:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile.from_file`
with ``unit="Hz2/Hz"``. :meth:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile.frequency_noise` gives S_nu back. The laser takes
S_phi as the phase of its field: no conversion to UI, which is a clock's business.

Beyond its points a laser's profile is white frequency noise, L falling 20 dB a decade (``beyond="white_fm"``), and the laser refuses
any other rule. A flat L below the first point would say the frequency noise vanishes toward DC, and drop the slow frequency noise
that a ring or an echo turns into intensity noise. A profile that is white frequency noise at every offset
(:attr:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile.white_fm_linewidth_hz`) draws the linewidth's Wiener phase, the same field
as ``linewidth_hz`` to the rounding of the level's logarithm. A shaped one draws its frequency noise as a multirate stream
(:func:`~linkelf.core.noise.streams.multirate_noise_new`) from f_min = f_s / 2^24 to f_s / 2, and sums it into the phase,
phi[k] = phi[k - 1] + 2 pi delta_nu[k] / f_s. Below f_min the frequency noise is a carrier offset that a run of f_s / f_min samples
cannot tell from a fixed one. The stream leaves it out and reports what it left out (``frequency.omitted_variance``, in Hz²). The
band matters where the frequency noise rises toward low frequencies. Over a delay tau a flicker frequency noise h / f moves the phase
by a variance that grows as the band reaches down, about 4 pi² tau² h log(1 / (f_min tau)), so a figure for it states its band:
:func:`~linkelf.core.noise.optical.laser.phase_noise_variance_rad2` takes a profile, a delay and the band, and refuses a band from 0 Hz
where the variance is not finite there (a laser's profile, white below its first point, is finite from 0 Hz).

A run says when the band matters. Over the line's coherence delay, the delay over which the phase's change reaches 1 rad², an echo
is still coherent enough for a slow phase to set its beat; where the frequency noise below f_min holds more than a tenth of the
phase's change over that delay, the laser warns
(:class:`~linkelf.core.noise.optical.laser.FrequencyNoiseBandWarning`), and ``phase_noise_f_min_hz`` on the block moves f_min down,
to f_s / 2^48 at the lowest, for a few more of the stream's slower bands. The named DFB below has flicker under 1 MHz: at 1.7 THz
(f_min 101 kHz) it leaves out 18 % of the phase's change over its 46 ns coherence delay, so the example draws it from 1 kHz. A
profile's table held as white frequency noise above its last point inside the band, or below a first point that lies above f_min, is
reported as a RIN table is (:class:`~linkelf.core.noise.optical.laser.FrequencyNoiseTableRangeWarning`):
:func:`~linkelf.core.noise.optical.laser.frequency_noise_table_note` and
:func:`~linkelf.core.noise.optical.laser.frequency_noise_band_note` give the texts without a run.

.. code-block:: python

   n, seg = 1 << 20, 1 << 13
   read = {}
   for laser in (numbers, spectra):
       e, _ = cw_laser_read(laser.init_state(tb, np.random.default_rng(1)), n)
       p = np.abs(e) ** 2
       f, rin = psd_estimate(p / p.mean() - 1.0, fs, seg)
       _, fm = psd_estimate(np.angle(e[1:] * np.conj(e[:-1])) * fs / (2 * np.pi), fs, seg)
       read[laser.name] = (f, rin, fm)
       print(f"{laser.name}: variance of n {np.var(p / p.mean() - 1):.3e}, given {rin_variance(laser.rin_db_per_hz, fs):.3e}")

In a design profile
-------------------

A design's RIN parameter (``eml_rin_db_per_hz``, ``laser_rin_db_per_hz``) takes a number or the name of a RIN spectrum, and its
linewidth parameter (``eml_linewidth_hz``, ``laser_linewidth_hz``) a number or the name of a frequency-noise spectrum, from
:mod:`linkelf.profiles.laser_noise` (:func:`~linkelf.profiles.laser_noise.rin_setting`,
:func:`~linkelf.profiles.laser_noise.phase_noise_setting`). A named spectrum's phase noise goes on the design's own wavelength. The
three optical designs give numbers, so they build as they did:

.. code-block:: python

   tx = build_link(pam4_pluggable_profile(eml_rin_db_per_hz="dfb_1310_ro15ghz", eml_linewidth_hz="dfb_1310_ro15ghz"), part="transmitter")
   eml = tx.blocks["eml"]
   print(f"EML: RIN {type(eml.rin_db_per_hz).__name__}, linewidth {eml.linewidth_hz}, phase noise on "
         f"{eml.phase_noise.carrier_hz / 1e12:.2f} THz ({eml.wavelength_nm} nm)")

The named spectra live in ``packages/linkelf/src/linkelf/profiles/data/example_laser_noise.json``. Today there is one, a DFB at 1310 nm
with its relaxation oscillation at 15 GHz. Its RIN is -155 dB/Hz at low frequency and peaks about 15 dB higher. Its frequency noise
is a 2 MHz linewidth with alpha = 3: it rises to the same peak, falls above it by 1 + alpha² to the part alpha does not enhance, and
has flicker below 1 MHz. Its form is the rate equations' (Agrawal, chapter 3): the linewidth's 1 + alpha² from C. H. Henry, IEEE J.
Quantum Electron. 18(2), 1982, and its shape through the relaxation oscillation's response, \|H(f)\|², from C. H. Henry, IEEE J. Quantum
Electron. 19(9), 1983. Every point is the form the file states, at assumed values, and is marked as an assumption. It is
illustrative, no laser's measurement.

Not modelled
------------

The RIN and the phase noise are drawn independently. A semiconductor laser's two are correlated through its linewidth
enhancement factor, so where dispersion, a ring or a reflection turns the phase noise into intensity noise, the cross term of the
correlated noise is missing.
