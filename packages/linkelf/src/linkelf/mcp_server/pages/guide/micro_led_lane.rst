Run the micro-LED lane
======================

One 4 Gb/s NRZ lane of a wide, slow optical link, for exploration: a blue micro-LED driven directly, 10 m of multimode fiber of its own, a lateral silicon photodiode behind a lens with its TIA beside it, and no equalizer. It is shown twice, with no error correction and with a light code across the channels, and takes
0.93 pJ a bit and 0.77 pJ a bit of payload. **These are a model's estimates, not a measured link's.** Several of their values no source prints, and one of those changed at a time moves them over about 0.6 to 1.7 and 0.5 to 1.3 pJ, and further with no lens at the photodiode or with the published kind of fiber. One published receiver needs far more light than the one here (below).

Hundreds of such lanes side by side make a link; one is simulated. No standard fits it, so nothing is judged for compliance. The example (:ref:`sphx_glr_auto_examples_optics_plot_micro_led_lane.py`) reads the lane and draws its eye at the slicer.

.. raw:: html

   <pre class="mermaid">
   flowchart LR
     ENC["light code&lt;br/&gt;40 channels to 46"] -.-> TX["4 Gb/s NRZ&lt;br/&gt;its jitter"] --> DRV["driver&lt;br/&gt;push-pull or steering"] --> L["micro-LED&lt;br/&gt;430 nm, 20 nm wide"]
     L --> F["10 m multimode fiber&lt;br/&gt;every colour its delay"] --> PD["lens, lateral&lt;br/&gt;silicon photodiode"] --> TIA["TIA"] --> AC["mean taken out"] --> S["sampler, slicer&lt;br/&gt;ideal clock, stated jitter"] -.-> DEC["decoder"]
     style ENC stroke-dasharray: 5 5
     style DEC stroke-dasharray: 5 5
   </pre>

The code is dashed: it is a threshold here, not a block.

Every device is a device model
------------------------------

- the **diode** is an entry of :mod:`linkelf.profiles.micro_led` made 10 um across, a 2025-class one fitted to one published slide's picture of its response, its carriers and junction solved in time with what drives them (:doc:`/blocks/micro_led`);
- the **driver** is a circuit derived from the swing asked on that diode (:doc:`/blocks/laser_driver`): a CMOS stage in voltage mode, or a steered current;
- the **launch** is held to what optics allow: no lens makes light brighter, so a graded core takes at most so much of a diode's light, and a lane that asks for more is refused (:meth:`~linkelf.core.signal.optical.multimode.GradedIndexFiber.most_launched`);
- the **fiber** is a standard 50 um graded-index one sold for 850 nm, every mode filled alike, and gives every colour in every mode group its own delay (:doc:`/blocks/multimode_fiber`);
- the **photodiode** is silicon fingers, as wide as a lens of aperture 0.5 makes the core's light, 21 um, on the TIA's own chip: 2 fF of wire joins them, which no bump between two chips leaves room for (:doc:`/blocks/photodetector`);
- the **TIA** is a circuit sized from a device table on that photodiode, the least noisy of its sizes (:doc:`tia_circuit`).

Over 10 m the fiber passes 2.3 GHz, and that is the diode's 20 nm of colour: 82 ps rms, where the modes add 9, though the fiber's profile is wrong for blue light.

Its profile
-----------

:func:`~linkelf.profiles.micro_led_npo.micro_led_npo_profile` holds each value with its status and its source (:data:`~linkelf.profiles.micro_led_npo.DESIGN`), and takes any of them changed by name. The corners of :func:`~linkelf.system.build.build_link` are the lane for a bit error ratio of 1e-12; the lane under the light code (``light_fec``); the lane for
a host whose error correction takes 2e-4 (``corrected``); and the steered driver, and an illumination fiber in place of the standard one, each at the first two. Every figure is for a diode at 25 C: nothing is published of this one at another temperature.

.. code-block:: python

   p = micro_led_npo_profile()
   lane = run_system(configure(build_link(p), p), TimeDomainEngine(), n_symbols=2000)
   r = lane.values["reading"]
   print(f"extinction ratio {r['extinction_db']:.1f} dB, received OMA {r['rx_oma_dbm']:.1f} dBm, sensitivity {r['sensitivity_oma_dbm']:.1f} dBm, margin {r['margin_db']:.1f} dB")
   print("pJ/bit: " + ", ".join(f"{k} {v:.2f}" for k, v in r["pj_per_bit"].items()))
   print("noise at the slicer at the target, mV RMS: " + ", ".join(f"{k} {v * 1e3:.2f}" for k, v in r["noise_at_target_v"].items()))

   q = micro_led_npo_profile(**corner_values("light_fec"))                # the same lane under a light code across the channels
   light = run_system(configure(build_link(q), q), TimeDomainEngine(), n_symbols=2000).values["reading"]
   print(f"under the light code: {light['target']:.2g} at the slicer, margin {light['margin_db']:.1f} dB, {light['pj_per_bit']['total']:.2f} pJ/bit, {light['pj_per_bit']['total'] * (1 + LIGHT_CODE['parity'] / LIGHT_CODE['data']):.2f} for a bit of payload")

Its error ratio is read bit by bit as the micro-VCSEL lane's is (:doc:`vcsel_lane`), and checked against counted errors where they can be counted: 172 errors in 60,000 bits where the reading says 180. The run's verdict is the reading's, by its margin, unless the errors counted prove a fail; a run at settings given to it reads nothing, and its verdict is its count's. The clock is ideal but for a stated random jitter, as such links forward it on a channel of its own.

The light code
--------------

A Hamming code over 40 channels of data and 6 of parity corrects one wrong bit in 46. What is left after it goes as the square of what goes in: 1.3e-7 at the slicer leaves 1e-12 (:func:`~linkelf.core.analysis.error_ratio.ber_for_hamming_ber`). A bit of payload costs 46/40 of a lane's. The logic of the code is not counted.

A published link has such a code to cover a failed channel, on top of its host's own, and gives no threshold for it; taking it alone to relax the slicer is LinkElf's step, and it takes two things for granted:

- **every channel is alive.** The code does one thing or the other. With one data channel dead every other error is one it cannot mend, and what comes out is 1.4 times what goes in: 1.8e-7 here, not 1e-12;
- **errors do not come together.** Its bits come from different channels, whose noise is taken as independent. If 3 % of the noise's power were common to them all, by a supply or a clock, two errors at once would come 2.3 times as often, and so would what is left.

What it gives
-------------

For each target the search takes the diode's size and bias and the TIA's transimpedance of least energy with 2 dB of light in hand by the model. No result sits on an end of what was searched. Voltage mode, 10 m, 25 C:

.. list-table::
   :header-rows: 1
   :widths: 30 24 12 17 17

   * - Error ratio at the slicer
     - Diode and its mean current
     - In hand, by the model
     - Energy a bit
     - Of it the diode
   * - 1e-12, **no code**
     - 10 um, 0.95 mA
     - 2.5 dB
     - 0.93 pJ
     - 0.75 pJ
   * - 1.3e-7, **the light code**
     - 9 um, 0.64 mA
     - 2.5 dB
     - 0.67 pJ, 0.77 for a bit of payload
     - 0.49 pJ
   * - 1e-6, as a link that asks again takes
     - 8 um, 0.55 mA
     - 2.4 dB
     - 0.60 pJ
     - 0.43 pJ
   * - 2e-4, a host's own code
     - 6 um, 0.38 mA
     - 2.5 dB
     - 0.46 pJ
     - 0.30 pJ

**Two readings of one slide.** The lane's launch comes from a published 3 uW, taken as measured before any fiber. That same reading makes the receiver here 2.6 to 2.9 dB better than the slide's own error ratios, which is all the lane has in hand. The slide does not say what the light had crossed. Each reading held through, launch and receiver
together, beside the lane as it stands, which mixes the two:

.. list-table::
   :header-rows: 1
   :widths: 52 16 32

   * - The 3 uW were measured
     - No code
     - Light code, a bit of payload
   * - before any fiber, and the receiver is the model's: **as it stands**
     - 0.93 pJ
     - 0.77 pJ
   * - before any fiber, and the receiver is no better than the slide's
     - 1.67 pJ
     - 1.22 pJ
   * - after 10 m of such fiber, where the model's receiver and the slide's agree
     - 0.72 pJ
     - 0.61 pJ

**What it rests on.** Each row changes one value and has its own best design, in pJ a bit of the lane (46/40 of it for a bit of the code's payload). The last column is what the two lanes would keep of their 2.5 dB with their diode and its current as they are and the best TIA there:

.. list-table::
   :header-rows: 1
   :widths: 52 12 12 24

   * - In place of the lane's
     - No code
     - Light code
     - The lanes would keep
   * - as it stands: 20 nm of light, 10 m at 0.14 dB/m, 8.7 dB at the launch, a lens of aperture 0.5 before the photodiode, 0.21 A/W, 2 fF of wire to the TIA, a slicer with no offset
     - 0.93
     - 0.67
     - 2.5 and 2.5 dB
   * - a receiver that needs as much more light as the published one, the 3 uW taken before any fiber
     - 1.67
     - 1.06
     - -0.4 and 0 dB
   * - the published 3 uW after 10 m of fiber, a launch of 7.3 dB
     - 0.72
     - 0.53
     - 3.9 and 3.9 dB
   * - a photodiode of 0.11 A/W, as a published one may have (:doc:`/blocks/photodetector`)
     - 1.67
     - 1.16
     - -0.4 and -0.4 dB
   * - 25 nm of light
     - 1.32
     - 0.92
     - 0.5 and 0.7 dB
   * - 12 m
     - 1.32
     - 0.89
     - 0.7 and 0.8 dB
   * - a photodiode half as wide again, 31 um, for its lens and its alignment
     - 1.34
     - 0.94
     - 0.8 and 0.7 dB
   * - 10 fF more at the TIA, a bump to a photodiode on another chip
     - 1.11
     - 0.78
     - 1.6 and 1.5 dB
   * - a slicer 5 mV off
     - 1.06
     - 0.81
     - 1.7 and 1.5 dB
   * - 0.04 dB/m in the fiber, Rayleigh's scattering alone
     - 0.78
     - 0.56
     - 3.5 and 3.5 dB
   * - a launch of 6 dB, by a lens of aperture 0.5
     - 0.57
     - 0.43
     - 5.2 and 5.2 dB
   * - no lens at the photodiode, 50 um of it
     - 2.19
     - 1.55
     - -1.7 and -1.8 dB
   * - an illumination fiber, step index, up to 0.55 dB/m
     - 7.91
     - 4.09
     - -6.7 and -5.4 dB
   * - a steered current
     - 1.41
     - 0.96
     - 1.1 and 1.1 dB

The energy holds the diode, its driver, the photodiode, the TIA and the slicer with its clock. It leaves out the clock's channel, the alignment of the channels' bits to each other, the serializer, the host's interface and any code.
**By the slides' own figures** the same currents cost more: their transmitter takes 3.6 V times its current near 0.95 mA where this one takes 3.2, and their receiver about 0.35 pJ where this one takes 0.16. With both in place of the model's the two lanes would be 1.21 and 1.00 pJ.

**The fiber is LinkElf's choice.** The published cable is of illumination fibers, one of 50 um to a beam. By the data sheet of one sold for that use the lane costs several times more: it loses up to 5.5 dB in 10 m where the standard one is taken to lose 1.4, and its glass, which the sheet does not name, spreads the colours more. The colours' spreading decides
in either: against the penalties a 2021 paper measured over 1 to 3 m of an imaging fiber at 10 Gb/s this model of it is low, 0.4, 1.0 and 1.8 dB for 1.0, 2.0 and 2.7 (:doc:`/blocks/imaging_fiber`), so 20 nm and 10 m are on the kind side.

**The launch.** Its 8.7 dB are one lens of aperture 0.37 at the diode, and it loses no more with any diode up to 14 um (:meth:`~linkelf.core.signal.optical.multimode.GradedIndexFiber.launched_by_lens`). Were the lens set for a diode of 4 um and left there, the two lanes would take 0.97 and 0.69 pJ. Were the loss to grow with the diode's area, neither would
have its 2 dB. From 6 to 14 um the size itself matters little.

**Heat.** Were the diode to lose at 85 C the 1.6 dB of light another published wafer loses, 0.9 dB of the 2.5 would be left in either lane, by its light alone; how its speed moves is not known.

Against what is published
-------------------------

**The receiver: a miss of 12 to 16 dB against one published array, on the model's side.** Slide 14 of the 2025 slides has 64 channels that take 16 to 19 uA of mean photocurrent for 1e-11 to 1e-12, and 12 to 14 for 1e-7. The receiver here needs 0.3 to 1.0 uA. That receiver is not described, nor its rate; the eye beside it is at 3.3 Gb/s.
The same maker's receiver of 2022, with its photodiode on the TIA's chip as here, is nearer: 1e-12 at -21 dBm and 2 Gb/s, half the rate, which at 0.11 A/W is some 0.85 uA.

**A 4 Gb/s link of the same slides**, slide 17, eight error ratios against its diode's current, is nearer. Only the coupling that gives its 3 uW at 250 uA is taken from it. With the light received straight, the receiver here needs 1.4 to 3.0 dB less than those error ratios say, 2.5 dB at 3e-7 and 3.0 at 1e-13, and one of the eight lies within the 1.5 dB written
down first. With 10 m of this fiber before it, all eight do, 0.1 to 0.8 dB on the other side. The slide does not say which it was, so neither is a confirmation. Its receiver is called an advanced detector, and an earlier slide offers avalanche detectors for 10 to 15 dB more margin: it may have gain, which the one here has not. That is an inference.

**An announcement of 2025**: 4 Gb/s at 1e-12 with no code from 100 uA in the diode, at 80 fJ a bit there. Its reach and its loss are not given. The diode here takes 76 fJ at that current, and this lane does not reach it: it is 7.8 dB short. Of that 3.2 are the fiber's spreading, 1.1 the diode's slowness and 1.3 noise above the receiver's least; 2.2 dB are left with all three gone.
With no fiber to spread it the model reads 1e-12 at 7.6 dB of loss in all, where the lane has 12.1. By this one the lane is too pessimistic, by the array above far too kind; nothing printed joins the two.

**The diode.** Its response is fitted at 1 to 10 kA/cm\ :sup:`2`; at the slide's 300 A/cm\ :sup:`2`, near the lane's dark level, it is 0.5 dB rms off. A published 10 Gb/s eye and the slides' voltage are missed (:doc:`/blocks/micro_led`). The slides' life data, 8 kA/cm\ :sup:`2` at 80 C, end near 7,100 hours; the lanes' mean is 1.0 to 1.2.

Where the optical models come from
----------------------------------

The source of every value is in the profile, beside it. In short:

.. list-table::
   :header-rows: 1
   :widths: 20 42 38

   * - Model
     - Published source
     - Fitted or assumed
   * - Micro-LED
     - slides on micro-LED interconnects, workshop at Hot Interconnects, August 2025; its layers from B. Pezeshki et al., paper F3A.1, OFC 2021
     - fitted to one published slide, a picture of its response; its size there, its light and its resistance are not on the slide and are the 2021 wafer's or assumed
   * - Multimode fiber
     - the grade's guidance for its two bandwidths; the glasses, I. H. Malitson (1965) and J. W. Fleming (1984); 50 um to a beam, the slides of 2025; 10 m, B. Pezeshki, CS MANTECH 2022
     - the fiber itself is LinkElf's choice; assumed: its loss at 430 nm and every mode filled alike
   * - Launch and lenses
     - 3 uW from 250 uA, the slides of 2025
     - assumed: that no fiber was before it, the lens's aperture at the photodiode, 2 dB of coupling there
   * - Photodiode
     - fingers 2.5 um apart in a 130 nm process, with its TIA on the same chip, B. Pezeshki, CS MANTECH 2022
     - assumed: its bias, doping, fingers' width, what covers it and every carrier collected; made as wide as the light
   * - Illumination fiber
     - a maker's data sheet of 2021: step index, 50 um, aperture 0.55, at most 0.55 dB/m at 450 nm
     - assumed: its glass, as a crown of index 1.62

The light code is K. Benyahya et al., MOSAIC, SIGCOMM 2025, section 4.1; its threshold is worked out here.

What it does not hold
---------------------

Crosstalk between channels, the spread from channel to channel, the lenses, for which a loss and the size of the light stand, the clock's channel, skew between channels, aging, and heat in the diode.

Three earlier records of this step had an imaging fiber, many small cores to a channel (:doc:`/blocks/imaging_fiber`), and a fourth, on this fiber, fewer rows; they stand as they were written.

See also :doc:`/api/profiles.micro_led_npo`, :doc:`/api/profiles.micro_led`, :doc:`/api/profiles.multimode_fiber` and :doc:`/api/system.run`.
