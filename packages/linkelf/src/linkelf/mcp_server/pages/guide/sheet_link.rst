A standard's sheet as a link
============================

A standard's config sheet (the COM sheet a task force publishes as an ``.xlsx``, or a ``.csv`` or ``.mat`` of the same cells) holds a
clause's reference values: the transmitter's and the receiver's, the device packages, the noise and the target. With the channel's
files, four-port Touchstone, it describes the standard's reference link, which LinkElf builds from blocks and runs like any other
link. The sheet is read as the standard says, the run searches the reference receiver's settings over every point the sheet permits,
and the link at the settings found is read like any other: the distribution at the slicer, its bathtub, the eye and the error ratio
(:ref:`tutorial 1 <sphx_glr_auto_examples_tutorials_plot_tutorial_1_reference_link.py>`). The run's figure is ``margin_db``, the
slicer margin at the detector error ratio, by the method of Annex 93A or 178A. A user who holds a COM figure for the same sheet and
channel compares the two themselves; LinkElf has no function for that comparison.

The steps
---------

#. **A standard profile from the sheet.** :func:`~linkelf.profiles.catalog.catalog_profile` takes a catalog name and the sheet, and
   gives a profile whose every value has its sheet and cell as its source. The catalog entry adds the annex the standard invokes
   (Annex 93A, 93A with 802.3ck, or Annex 178A), which selects the named methods where the standards differ.
   ``catalog_profile(..., values="table")`` takes the values of the clause's parameter table instead, the sheet supplying only what
   the table leaves out (:mod:`linkelf.profiles.com_tables`).
#. **The sheet's link.** :func:`~linkelf.system.reference.reference_link` builds the link the sheet describes on the channel files
   (:class:`~linkelf.system.reference.ChannelFiles`: the through file, then one file per far-end and near-end crosstalk path): a
   transmitter, a :doc:`PackagedChannel </blocks/packaged_channel>` with the sheet's boards and packages, an aggressor path per
   crosstalk file, the CTLE, a sampler, an Rx FFE where the sheet has one, and a DFE, every setting a search would choose left neutral.
#. **Configure.** ``configure(link, profile)`` finds no conflict, since the blocks carry the sheet's values; a design profile applied
   over the standard's narrows what the search may try (:ref:`sphx_glr_auto_examples_profiles_plot_standard_and_design_profile.py`).
#. **Run.** :func:`~linkelf.system.run.run_system` with the statistical engine and :class:`~linkelf.engines.base.GridSearch` with no
   knobs listed runs every point the sheet permits and keeps the best by the sheet's figure of merit: the search of IEEE 802.3
   93A.1.6. With no optimizer the run evaluates the neutral settings the link holds, which is not the standard's figure.

From the example (:ref:`sphx_glr_auto_examples_guide_plot_guide_sheet_link.py`, a cut-down sheet for IEEE Std 802.3ck-2022 Clause 163
and a made-up channel, both written to a temporary directory):

.. code-block:: python

   thru = write_channel_s4p(trace, work / "thru.s4p", 60e9)
   fext = write_channel_s4p(S2pNetwork("fext", f, S2p(none, coupled, coupled, none)), work / "fext.s4p", 60e9)

The channel's files are written by :func:`~linkelf.system.rx_interference.write_channel_s4p`, which writes a two-port network block
as the four-port file a sheet's run reads: two uncoupled lines in the sheets' port order, each the network's differential response,
so the file's SDD is the network and nothing converts mode. Any other network, a measured four-port with its coupling and its mode
conversion among them, is written as it is by :func:`~linkelf.io.touchstone.write_touchstone`, the inverse of
:func:`~linkelf.io.touchstone.read_touchstone`: any number of ports, in RI, MA or DB, a file that reads back as the network. Then the
four steps:

.. code-block:: python

   profile = catalog_profile("802.3ck-KR", sheet)
   link = reference_link(profile, ChannelFiles(thru, fext=[fext]))
   conf = configure(link, profile)
   print("through path:", " -> ".join(link.through), "; crosstalk:", [p.name for p in link.aggressors])

   res = run_system(conf, StatisticalEngine(), optimizer=GridSearch(), workers=1)
   print(f"slicer margin {res.values['margin_db'][0]:.3f} dB from {res.provenance.search.evaluated} settings; "
         f"Tx FFE {np.round(res.settings['tx.ffe_taps'], 3).tolist()}, CTLE index {res.settings['ctle.index']}")

The result
----------

``values["margin_db"]`` holds the slicer margin per package case, ``values["reports"]`` the figures of each (the figure of merit and the
companion figures, ERL, ICN, VEO, eye width and the rest; :func:`~linkelf.engines.statistical.report.fill_report`), and ``budget``
the noise terms at the slicer of the worst case. ``settings`` is what the search chose, as the link's own settings (the Tx FFE taps,
the CTLE's index, the sampling phase), and ``link`` is the link at them, ready for the time-domain engine. ``provenance.search`` names
the optimizer and how many points it evaluated. Where a clause sets a channel's requirement in COM, a run of its sheet is evidence for
the PMD's channel row, labelled as the clause labels it, through :func:`~linkelf.system.compliance.margin_run` or
:func:`~linkelf.system.compliance.check_compliance` (:doc:`judge_pmd`).

The distribution at the slicer at the settings found, its bathtub and the eye are read by walking ``result.link`` with the sheet's
parameters and noise, ``walk_sheet_link(result.link)`` (:func:`~linkelf.system.sheet_run.walk_sheet_link`), which gives the run's figure
to the bit (the example holds it) with the pulse, the PDF and the noise terms it was read from; the eye at the target is
:func:`~linkelf.engines.statistical.eye.eye_width` of that walk. Tutorial 1 does both.

The sheet's link at settings of your own
----------------------------------------

A sheet gives its transmitter noise (``SNR_TX``) and receiver noise (``eta_0``) as definitions its annex applies, not as values of a
block, so an engine given the configured link alone runs it without them. :func:`~linkelf.system.sheet_run.run_sheet_link` runs a sheet's
link with them at the settings its blocks hold, in either engine, and searches nothing: in the statistical engine the search's margin at
the settings the search found, in the time domain a count with the same noise at the slicer (Annex 93A) or where it enters the link (Annex
178A). A count does not hold the sheet's level mismatch, its quantization noise or its sequence detector, and the result's warnings
name those the sheet has. A link edited since (a block added or taken out, a transmitter or a receiver block given a noise of its own) is
run with both noises where they enter it, beside its own, and its warnings say so.

The direct way in
-----------------

Without a link, :func:`~linkelf.engines.statistical.setup.sheet_setup` reads a run's input straight from the sheet and the files, given
as the sheet's command line gives them (the sheet, the counts of far-end and near-end files, then the files); a setup holds ranges, not
settings, so its run needs an optimizer. The example holds that it gives the same figure as the run of the sheet's link:

.. code-block:: python

   setup = sheet_setup(str(sheet), 1, 0, str(thru), str(fext), workers=1)
   direct = StatisticalEngine().run(setup, optimizer=GridSearch())
   assert direct.values["margin_db"] == res.values["margin_db"]
   print(f"sheet_setup: slicer margin {direct.values['margin_db'][0]:.3f} dB")

A link is the way to anything beyond the sheet: the chosen settings on blocks the time domain runs (``result.link``), and the walk of
a link that holds a design's own blocks, which the sheet's run refuses, naming each (:func:`~linkelf.system.lower.lower`).

Further
-------

- Function pages: :doc:`/api/profiles.catalog`, :doc:`/api/system.reference`, :doc:`/api/system.config`, :doc:`/api/system.run`,
  :doc:`/api/system.sheet_run`, :doc:`/api/system.lower`, :doc:`/api/engines.statistical.setup`, :doc:`/api/profiles.com_tables`, the sheet readers
  :doc:`/api/io.com_config` and :doc:`/api/io.com_params`, and the Touchstone reader and writer :doc:`/api/io.touchstone`.
- Examples: :ref:`sphx_glr_auto_examples_guide_plot_guide_sheet_link.py`,
  :ref:`sphx_glr_auto_examples_profiles_plot_standard_and_design_profile.py`.
- The block pages of the sheet's link: :doc:`/blocks/packaged_channel`, :doc:`/blocks/ctle`, :doc:`/blocks/decision_feedback`.
