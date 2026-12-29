Run the micro-VCSEL lane
========================

One 32 Gb/s NRZ lane of a parallel near-package or co-packaged optical link, for exploration: a 1060 nm micro-VCSEL driven directly, 50 m of multimode fiber made
for 1060 nm, a surface-illuminated photodiode and a shunt-feedback TIA, with no equalizer and no error correction, against a bit error ratio of 1e-12. No standard
fits such a lane, so nothing is judged for compliance. The example (:ref:`sphx_glr_auto_examples_optics_plot_vcsel_lane.py`) reads the lane and draws its eye at the slicer.

.. raw:: html

   <pre class="mermaid">
   flowchart LR
     TX["32 Gb/s NRZ&lt;br/&gt;its jitter"] --> DRV["laser driver&lt;br/&gt;push-pull or steering"] --> PKG["bump&lt;br/&gt;or bond wire"] --> L["micro-VCSEL&lt;br/&gt;its own noise"]
     L --> F["50 m multimode&lt;br/&gt;or single-mode"] --> PD["photodiode"] --> P2["pillar"] --> TIA["TIA"] --> AC["mean taken out"] --> S["sampler, slicer&lt;br/&gt;ideal clock, stated jitter"]
   </pre>

Every device is a device model
------------------------------

Nothing in the lane is a typed bandwidth or a typed noise level but where a row of the profile says so:

- the **laser** is an entry of :mod:`linkelf.profiles.vcsel`, its carriers, photons, heat and junction solved in time with what drives them (:doc:`/blocks/vcsel`), its noise drawn from its own rates;
- the **driver** is a circuit derived from the swing asked on that laser through its package (:doc:`/blocks/laser_driver`), a current-steering stage or a push-pull one, or refused with the reason;
- the **fiber** is an index profile and a glass (:doc:`/blocks/multimode_fiber`);
- the **photodiode** is its layers (:doc:`/blocks/photodetector`);
- the **TIA** is a circuit sized from a device table on that photodiode's capacitance through its pillar, the least noisy of its sizes (:doc:`tia_circuit`).

Its profile
-----------

:func:`~linkelf.profiles.vcsel_npo.vcsel_npo_profile` holds each value with its status and its source (:data:`~linkelf.profiles.vcsel_npo.DESIGN`), and takes any of them changed by name.

**The default lane** is a push-pull driver through a bump, with the laser at 5 mA and 3.4 mA peak to peak: 4.0 dB of extinction ratio, 0.4 dBm of received OMA, 8.4 dB of margin at 1e-12, simulated, and 0.85 pJ/bit from the laser to the slicers.
Its bias and swing are a choice, for its margin against slowness (below). The least energy that a search finds with 3 dB in hand is 4.5 mA and 2.3 mA, the corner ``least_energy``: 0.70 pJ/bit and 5.4 dB.

The other corners of :func:`~linkelf.system.build.build_link`: the default through a bond wire; a current-steering driver at the default's bias and swing (``steering_same_drive``: 9.5 dB, for 1.35 pJ/bit), and at its own least-energy point (``steering_bump``, ``steering_wire``);
the default with a slow drive (``slow_drive``); the other reading of the laser's published response; a single-mode fiber; and, as the wrong choice, a fiber made for 850 nm.

.. code-block:: python

   p = vcsel_npo_profile()
   lane = run_system(configure(build_link(p), p), TimeDomainEngine(), n_symbols=2000, check=False, progress=False)
   r = lane.values["reading"]
   print(f"extinction ratio {r['extinction_db']:.1f} dB, received OMA {r['rx_oma_dbm']:.1f} dBm, sensitivity {r['sensitivity_oma_dbm']:.1f} dBm, margin {r['margin_db']:.1f} dB")
   print("pJ/bit: " + ", ".join(f"{k} {v:.2f}" for k, v in r["pj_per_bit"].items()))
   print("noise at the slicer, mV RMS: " + ", ".join(f"{k} {v * 1e3:.2f}" for k, v in r["noise_here_v"].items()))

The clock
---------

Such links send a clock on a lane of its own. One lane has none, so its sampler's clock is ideal but for a random jitter (``rx_clock_rj_ui``), and no clock recovery and no clock lane is in its figures or in its energy.

How 1e-12 is read
-----------------

No count reaches 1e-12. The run reads it, and the verdict is the reading's:

- **the reading**, bit by bit. A PRBS15 is run once with no noise, which gives each bit's value at the slicer with its neighbours' interference. It is run again with one group of noises on at a time, which gives each bit's own variance: the laser's is larger at its
  bright level, and a jitter counts only where there is an edge. Bounded jitter is kept bounded. The error ratio at any received light is then the mean over the bits of a Gaussian's tail. It assumes that the rest of each bit's noise is Gaussian and that the receiver is
  linear;
- **counts** check it. The run counts errors in the full time domain, every noise drawn, at the two received powers where the reading gives 1e-3 and 3e-4: 650,000 bits, a few minutes, each told on stderr as it goes. A count that does not bear the reading out leaves
  the verdict "not proven", as does a margin within 0.2 dB of nothing. Counts come out at 0.7 to 0.9 of the reading's ratio: the run's grid holds 0.957 of the TIA's noise, the reading all of it. ``check=False`` leaves them out;
- **the straight line** of Q against the received light through counted points, the other designs' way (:doc:`nrz_optical_link`), is a comparison only, with ``extrapolate=True``. It counts at 1e-4 as well, 2.2 million bits in all, ten minutes or more. It leaves out the
  noise that grows with the light, so it promises more than the reading, by half a decibel at the default point and over a decibel at a slower one, and can call a lane that fails a pass.
  :func:`~linkelf.system.link_analysis.optical_sensitivity` reads by that line: for this lane take ``values["reading"]`` instead.

How far to trust its margin
---------------------------

Not far. Against published 1060 nm links the models meet 10 of 18 comparisons, and each of the 8 misses is in the models' favour: real set-ups were slower, or noisier, than their papers say. The 40 Gb/s eye of one of them (E. Simpanen et al., 2019) has slow edges that a further pole of
12 to 15 GHz in the drive gives and jitter does not. The corner ``slow_drive`` puts 12 GHz there, as a stand-in: the default lane then keeps 5.3 of its 8.4 dB, and the least-energy point under one of its 5.4, which is why it is not the default. Take the lane as plausible and its margin as not shown; what two drivers do
at one operating point is firmer.

Where the optical models come from
----------------------------------

The source of every value is in the profile, beside it. In short:

.. list-table::
   :header-rows: 1
   :widths: 20 42 38

   * - Model
     - Published source
     - Fitted or assumed
   * - VCSEL
     - W. Zhang and M. Hu, OCP Global Summit, 2026, a 3 um device at 1060 nm: its light, its voltage and its response against the current
     - fitted: the law's figures, to those curves; assumed: its noise's inputs, chirp, capacitance, 40 fF, and thermal resistance, 2,000 K/W
   * - Multimode fiber
     - T. Kise et al., a technical review, no. 46 (2015): a 50 um fiber made for 1060 nm, its bandwidth and its loss
     - fitted: the delays' scatter, to that bandwidth; assumed: the laser's launch spot
   * - Photodiode
     - H. Hu et al., SPIE Photonics West (2027), the abstract: 52 fF, 30 GHz and 1 nA; S. Adachi, J. Appl. Phys. 66 (1989): the absorption
     - derived from the first two: its thickness and diameter, which are not published; assumed: its series resistance and its coating

What it does not hold
---------------------

Crosstalk between lanes, the spread from lane to lane, skew, the clock's lane, mode partition noise, light reflected into the laser, aging, what is left of a slicer's offset (``slicer_offset_v``, 0 here), and what heat does to this laser's threshold, for which it has no published figure. A bond wire's peaking helps one lane; what
the wire costs an array is not here.

See also :doc:`/api/profiles.vcsel_npo`, :doc:`/api/profiles.vcsel` and :doc:`/api/system.run`.
