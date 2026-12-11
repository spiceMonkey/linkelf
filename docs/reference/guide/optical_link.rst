An optical link
===============

An optical link is built from the same kind of blocks as an electrical one, with an optical field between the modulator and the
photodiode, and run by the same entry points. The example (:ref:`sphx_glr_auto_examples_guide_plot_guide_optical_link.py`) is an
IM-DD PAM4 link at 53.125 GBd: a driver into a Mach-Zehnder modulator fed by a laser, 2 km of single-mode fiber, an attenuator, a
photodiode, a TIA, a sampler and a slicer; then the transmitter alone against a TDECQ profile.

The link
--------

The modulator's carrier is a side chain, ``feeds={"mzm.carrier": [laser]}``; an
:class:`~linkelf.blocks.optical.Eml` holds its own laser instead. Every block says what it takes and gives, a voltage, a current or a
field, and a link refuses a connection across domains when it is built. The TIA's input noise is a declaration that
:func:`~linkelf.system.config.configure` places:

.. literalinclude:: ../examples/guide/plot_guide_optical_link.py
   :language: python
   :start-at: def transmitter(
   :end-before: # %%

The modulator is biased at -V_pi / 2 (``bias_v=-1.0`` with V_pi 2 V), the quadrature on the rising slope of its transmission, so the
received levels rise with the symbol. Its default bias, V_pi / 2, is the quadrature on the falling slope: the link then inverts, its
levels falling as the symbol rises, and the receiver corrects the polarity in every engine, as a receiver with link training does:
the run's warnings say so, the figure is that of the link biased on the rising slope, and the levels a run reports
are those the slicer sees, rising, which a slicer or an equalizer's adaptation takes. This bias, or the drive inverted (a negative
``amplitude_v``), gives a link that does not invert, with nothing to correct. A ring modulator inverts when its drive pulls the
resonance onto the laser, and an EML when its curve falls with the voltage (:doc:`/blocks/mach_zehnder`, :doc:`/blocks/micro_ring`,
:doc:`/blocks/eml`, :doc:`/blocks/decision_feedback`).

Every optical block observes ``"power_w"``, the power at its optical port, from which :mod:`linkelf.core.analysis.optical.measure`
reads the OMA, the extinction ratio, the average power, the eye and RIN referred to OMA.

The pattern path and the time domain
------------------------------------

The modulator's cosine and the photodiode's square law are transfer curves that are not linear, so ``StatisticalEngine().run(conf)``
takes the link by its symbol patterns (:func:`~linkelf.engines.statistical.patterns.pattern_walk`): one noiseless pass of the blocks in
the time-domain engine over every pattern of a window, then each pattern's own noise (shot noise from its current, the laser's RIN
and phase noise riding on its field, the TIA's thermal noise, the jitter through its slope), mixed into one PDF per level. The result
gives the symbol and bit error ratios and each level's PDF; ``nonlinear="linearized"`` gives the small-signal screen instead, labelled
approximate. The time-domain engine runs the same link with its noise drawn and counts the errors:

.. literalinclude:: ../examples/guide/plot_guide_optical_link.py
   :language: python
   :start-at: pat = stat.run(conf)
   :end-before: # %%

The laser's RIN and phase noise are taken to first order on each pattern's own field, where the time domain puts them: through the
modulator's own optical filter and the blocks after it as they act on the field (dispersion, or a chirped field through a filter, turns
the phase noise into intensity noise), on each polarization component when the link carries two, and through a ring modulator's
resonator along that pattern's own drive (:doc:`/blocks/cw_laser`, :doc:`/blocks/micro_ring`). The linearized screen takes the RIN and
the phase noise at one field, a carrier at the mean power, through the same blocks (a ring at its mean drive, a Jones block per
component), so every level gets one width.

Here a fixed sampling phase, found by a short time-domain probe, stands for a clock recovery. The pattern path also takes a
:class:`~linkelf.blocks.receiver.ClockRecovery` wired to the sampler as the time-domain engine runs it: it reads the
loop's lock and its detector's gain from the noiseless pass (a bang-bang detector's on each window's own decisions, which err with
the window's noise), reads every decision at the lock and puts the sampler's jitter through
the loop, at its gains times that gain over ``pd_gain`` as the time domain runs it (:ref:`sphx_glr_auto_examples_optics_plot_optical_cdr.py`). The pattern path is checked against the time domain's
histograms and counts on three optical links,
and its clock recovery against closed-loop runs.

TDECQ
-----

:func:`~linkelf.system.tdecq.run_tdecq` takes the transmitter alone and a TDECQ profile (:mod:`linkelf.profiles.tdecq`: the single-mode
PAM4 PMDs of IEEE Std 802.3-2022 and of P802.3dj, a draft) and builds each capture's link from blocks: the transmitter, the profile's
compliance channel at each dispersion corner, a photodetector and the reference receiver. It scores the captures with the profile's
reference equalizer and judges what it measures (TDECQ, the outer OMA, the extinction ratio, the average power and the rest) against
the clause's transmit table, each with its limit and margin:

.. literalinclude:: ../examples/guide/plot_guide_optical_link.py
   :language: python
   :start-at: run = run_tdecq(
   :end-before: fig, ax =

A run at fewer samples per UI than the clause's windows need says so in its provenance warnings. The other optical builders are the
transmitter checks (:func:`~linkelf.system.optical_tx.run_transmitter_checks`, :func:`~linkelf.system.optical_tx.run_rin_check`), the
stressed receiver test and its conformance signal (:mod:`linkelf.system.stressed_rx`), the receiver sensitivity
(:mod:`linkelf.system.rx_sensitivity`) and the fiber cabling and link budget (:mod:`linkelf.system.optical_channel`); a compliance
report gathers them as for an electrical PMD (:doc:`judge_pmd`).

Further
-------

- Function pages: :doc:`/api/blocks.optical`, :doc:`/api/engines.statistical.patterns`, :doc:`/api/system.tdecq`,
  :doc:`/api/profiles.tdecq`, :doc:`/api/core.analysis.optical.tdecq`, :doc:`/api/core.analysis.optical.measure`.
- Examples: :ref:`sphx_glr_auto_examples_guide_plot_guide_optical_link.py`,
  :ref:`sphx_glr_auto_examples_optics_plot_optical_patterns.py` (the pattern path against the time domain's histogram),
  :ref:`sphx_glr_auto_examples_optics_plot_optical_cdr.py` (a clock recovery's lock from the patterns),
  :ref:`sphx_glr_auto_examples_optics_plot_optical_link.py` (the eye and the dispersion notch),
  :ref:`sphx_glr_auto_examples_optics_plot_tdecq_compliance.py` (TDECQ of an EML against two profiles),
  :ref:`sphx_glr_auto_examples_optics_plot_compliance_optical.py` (an optical PMD's compliance report).
- The optical blocks: :doc:`/blocks/cw_laser`, :doc:`/blocks/mach_zehnder`, :doc:`/blocks/eml`, :doc:`/blocks/single_mode_fiber`,
  :doc:`/blocks/photodetector`, :doc:`/blocks/tia`.
