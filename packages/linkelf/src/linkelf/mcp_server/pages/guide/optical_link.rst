An optical link
===============

An optical link is built from the same kind of blocks as an electrical one, with an optical field between the modulator and the
photodiode, and run by the same entry points. The example (:ref:`sphx_glr_auto_examples_guide_plot_guide_optical_link.py`) is an
IM-DD PAM4 link at 53.125 GBd: a driver into a Mach-Zehnder modulator fed by a laser, 2 km of single-mode fiber, an attenuator, a
photodiode, a TIA, a sampler and a slicer, run in the time domain; then the transmitter alone against a TDECQ profile. An optical
link's curves are not linear, so it runs in the time domain (:doc:`time_domain`).

The link
--------

The modulator's carrier is a side chain, ``feeds={"mzm.carrier": [laser]}``; an
:class:`~linkelf.blocks.optical.Eml` holds its own laser instead. Every block says what it takes and gives, a voltage, a current or a
field, and a link refuses a connection across domains when it is built. The TIA's input noise is a declaration that
:func:`~linkelf.system.config.configure` places:

.. code-block:: python

   def transmitter(tb, *receiver):
       """The driver into the Mach-Zehnder, with its laser on the carrier's side chain, and a receiver's blocks after it."""
       return Link.chain(PamTransmitter("tx", tb, n_levels=4, amplitude_v=0.5),
                         MachZehnder("mzm", tb, v_pi_v=2.0, bias_v=-1.0, insertion_loss_db=4.0, bandwidth_hz=40e9), *receiver,
                         feeds={"mzm.carrier": [CwLaser("laser", tb, power_dbm=7.0, wavelength_nm=1311.0, linewidth_hz=1e6,
                                                        rin_db_per_hz=-150.0)]})


   def link_of(phase, levels=None):
       """The whole link at a sampling phase; with ``levels``, a slicer at them."""
       rx = [SingleModeFiber("smf", tb, length_m=2e3, attenuation_db_per_km=0.35), OpticalAttenuator("voa", loss_db=9.0),
             Photodetector("pd", tb, responsivity_a_per_w=0.8, bandwidth_hz=40e9, dark_current_a=1e-8), tia,
             Sampler("smp", tb, phase_samples=phase, jitter_rj_ui=0.01)]
       rx += [] if levels is None else [DecisionFeedback("dfe", np.asarray(levels), tb)]
       return configure(transmitter(tb, *rx), PAM4, noise=NS.NoiseSet(blocks=(tia.block_noise(),)),
                        noise_options={"transfers": {tia.name: tia.transfer}})

The modulator is biased at -V_pi / 2 (``bias_v=-1.0`` with V_pi 2 V), the quadrature on the rising slope of its transmission, so the
received levels rise with the symbol. Its default bias, V_pi / 2, is the quadrature on the falling slope: the link then inverts, its
levels falling as the symbol rises, and the receiver corrects the polarity, as a receiver with link training does:
the run's warnings say so, the figure is that of the link biased on the rising slope, and the levels a run reports
are those the slicer sees, rising, which a slicer or an equalizer's adaptation takes. This bias, or the drive inverted (a negative
``amplitude_v``), gives a link that does not invert, with nothing to correct. A ring modulator inverts when its drive pulls the
resonance onto the laser, and an EML when its curve falls with the voltage (:doc:`/blocks/mach_zehnder`, :doc:`/blocks/micro_ring`,
:doc:`/blocks/eml`, :doc:`/blocks/decision_feedback`).

Every optical block observes ``"power_w"``, the power at its optical port, from which :mod:`linkelf.core.analysis.optical.measure`
reads the OMA, the extinction ratio, the average power, the eye and RIN referred to OMA.

The time domain
---------------

The modulator's cosine and the photodiode's square law are transfer curves that are not linear, so the link has no pulse response:
``StatisticalEngine().run(conf)`` refuses it (``NotImplementedError``), naming the curved blocks and the time-domain engine.
The time-domain engine runs it: the driver's waveform through the modulator's filter and its cosine on the laser's field,
the fiber's dispersion on the field, the photodiode's square law and its shot noise from its own current, the TIA's response with its
input noise referred to its output, then the sampler and the slicer, and counts the errors against the symbols sent, with their 99 %
interval (:doc:`time_domain`). The example finds the sampling phase and the slicer's levels from a short run, then counts:

.. code-block:: python

   run = td.run(conf, Stimulus("random"), 100_000, seed=3, record=("dfe",))
   e = run.values["errors"]
   lo, hi = clustered_interval(e.bit_errors, e.n_bits, count_dispersion(run.values), 0.99)
   print(f"time domain: {e.bit_errors} errors in {e.n_bits:,} bits, BER {e.ber:.3g} (99 %: {lo:.3g} to {hi:.3g}); "
         f"SER {run.values['ser']:.3g}")

The laser's RIN and phase noise ride on its field and pass the modulator's own optical filter and the blocks after it as they act on
the field: dispersion, or a chirped field through a filter, turns the phase noise into intensity noise, on each polarization
component when the link carries two, and through a ring modulator's resonator along its own drive (:doc:`/blocks/cw_laser`,
:doc:`/blocks/micro_ring`).

Here a fixed sampling phase, found by a short run, stands for a clock recovery. A :class:`~linkelf.blocks.clock.digital.DigitalCdr`
routed to the sampler runs in closed-loop mode on the same link (:ref:`sphx_glr_auto_examples_optics_plot_optical_cdr.py`): its lock
and its jitter come from the run itself. The receiver's sensitivity and the power margin of an optical link are counted the same
way (:func:`~linkelf.system.link_analysis.optical_sensitivity`).

TDECQ
-----

:func:`~linkelf.system.tdecq.run_tdecq` takes the transmitter alone and a TDECQ profile (:mod:`linkelf.profiles.tdecq`: the single-mode
PAM4 PMDs of IEEE Std 802.3-2022 and of P802.3dj, a draft) and builds each capture's link from blocks: the transmitter, the profile's
compliance channel at each dispersion corner, a photodetector and the reference receiver. It scores the captures with the profile's
reference equalizer and judges what it measures (TDECQ, the outer OMA, the extinction ratio, the average power and the rest) against
the clause's transmit table, each with its limit and margin:

.. code-block:: python

   tdecq = run_tdecq(transmitter(tb), "802.3-2022-140-100GBASE-DR", tx_profiles=(PAM4,))
   rep = tdecq.values["tdecq"]
   print(f"100GBASE-DR transmitter: {rep.verdict}")
   for c in rep.checks:
       print(f"  {c.quantity:22s} {c.bound:3s} {c.limit:7.2f}  measured {c.measured:7.3f}  margin {c.margin:+.3f}")

A run at fewer samples per UI than the clause's windows need says so in its provenance warnings. The other optical builders are the
transmitter checks (:func:`~linkelf.system.optical_tx.run_transmitter_checks`, :func:`~linkelf.system.optical_tx.run_rin_check`), the
stressed receiver test and its conformance signal (:mod:`linkelf.system.stressed_rx`), the receiver sensitivity
(:mod:`linkelf.system.rx_sensitivity`) and the fiber cabling and link budget (:mod:`linkelf.system.optical_channel`); a compliance
report gathers them as for an electrical PMD (:doc:`judge_pmd`).

TDEC of an NRZ transmitter
--------------------------

An NRZ transmitter is judged by TDEC, IEEE Std 802.3-2022 95.8.5's eye closure, which has no equalizer and one threshold, at the
average power: :func:`~linkelf.core.analysis.optical.tdec.tdec` reads a capture (from the waveform after the reference receiver, as
:func:`~linkelf.core.analysis.optical.tdecq.capture` aligns it) at four 0.04 UI histograms, above and below the average power, at
two times after the eye's mean crossing; for each time it solves the Gaussian noise at which the histograms' errors average the
target, takes the lesser, adds the instrument's noise back and gives TDEC = 10 log10(OMA / (2 Q_t R)). The measurement's settings
come from a TDEC profile (:mod:`linkelf.profiles.tdec`, :func:`~linkelf.profiles.tdec.tdec_method`): the OCI MSA's 200G line
interface, NRZ at 53.125 GBd, sets a fourth-order Bessel-Thomson receiver of 26.5625 GHz, histograms 0.4 and 0.6 UI after the
crossing and the pre-FEC error ratio 2.4e-4 (Q_t 3.4917), and judges TDEC on SSPR (OIF-CEI-04.0 Annex 2.D.2's short stress
pattern, :func:`~linkelf.core.signal.sources.symbols.sspr`, ``Stimulus("SSPR")`` in the time domain). That receiver alone closes an
ideal NRZ eye by 0.60 dB, the floor of any transmitter's TDEC on it.

Further
-------

- Function pages: :doc:`/api/blocks.optical`, :doc:`/api/engines.timedomain.engine`, :doc:`/api/system.tdecq`,
  :doc:`/api/profiles.tdecq`, :doc:`/api/core.analysis.optical.tdecq`, :doc:`/api/core.analysis.optical.measure`,
  :doc:`/api/profiles.tdec`, :doc:`/api/core.analysis.optical.tdec`, :doc:`/api/profiles.mrm_cpo_nrz`.
- Examples: :ref:`sphx_glr_auto_examples_guide_plot_guide_optical_link.py`,
  :ref:`sphx_glr_auto_examples_guide_plot_guide_time_domain.py` (one block's filter, then its curve),
  :ref:`sphx_glr_auto_examples_optics_plot_optical_cdr.py` (a clock recovery on an optical link in closed-loop mode),
  :ref:`sphx_glr_auto_examples_optics_plot_optical_link.py` (the eye and the dispersion notch),
  :ref:`sphx_glr_auto_examples_optics_plot_tdecq_compliance.py` (TDECQ of an EML against two profiles),
  :ref:`sphx_glr_auto_examples_optics_plot_compliance_optical.py` (an optical PMD's compliance report).
- The optical blocks: :doc:`/blocks/cw_laser`, :doc:`/blocks/mach_zehnder`, :doc:`/blocks/eml`, :doc:`/blocks/single_mode_fiber`,
  :doc:`/blocks/photodetector`, :doc:`/blocks/tia`.
