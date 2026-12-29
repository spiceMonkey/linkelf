Run the 200G PAM4 silicon-photonics pluggable
=============================================

The 200G PAM4 silicon-photonics pluggable is a reference design of one lane of an 800GBASE-DR4 module: PAM4 at 106.25 GBd at 1311 nm
over 500 m of single-mode fiber, judged against IEEE P802.3dj D3.3 Clause 180. The module retimes: its DSP
drives a silicon Mach-Zehnder modulator directly, at 1.8 Vppd, through its package, the module's board trace and a flip-chip bump,
90 ohm differential from end to end; one 100 mW laser is shared by the module's four lanes; the module's
photodiode and TIA drive the DSP's receiver, an FFE and a DFE. The host's electrical interface is not in it. Two
setups judge it: the transmitter by TDECQ through Clause 180's reference receiver with the clause's limits, and the link end to end
in the time-domain engine by its bit error ratio against the target, 2.281e-4 (the clause's), its received OMA, its receiver's
sensitivity and its power margin. The example (:ref:`sphx_glr_auto_examples_optics_plot_siph_pluggable.py`) runs both.

.. raw:: html

   <pre class="mermaid">
   flowchart LR
     subgraph DSPT["module DSP, transmit"]
       TX["tx&lt;br/&gt;level table, Tx FFE,&lt;br/&gt;DAC, jitter"]
     end
     subgraph PIC["silicon photonics"]
       LAS["laser 100 mW&lt;br/&gt;1:4 share"] --> MZM
       MZM["depletion MZM&lt;br/&gt;2.75 mm, V_pi 5.45 V"] --> FC["edge coupler"]
     end
     subgraph RX["module receive"]
       PD["photodiode"] --> TIA["TIA"]
     end
     subgraph DSPR["module DSP, receive"]
       AC["AC coupling"] --> CTLE["CTLE"] --> S["sampler&lt;br/&gt;clock jitter"] --> ADC["ADC"] --> FFE["Rx FFE"] --> DFE["DFE"]
     end
     TX -->|"package, trace, bump&lt;br/&gt;90 ohm, 1.8 Vppd"| MZM
     FC -->|"500 m fiber"| PD
     TIA --> AC
     FC -.->|"TDECQ: Clause 180&lt;br/&gt;reference receiver"| REF["TDECQ"]
   </pre>

The figures
-----------

As the 100G pluggable's (:doc:`pam4_pluggable`), all simulated from the block models in the
time-domain engine: the modulator's curve and the photodiode's square law are not linear, so the statistical engine refuses the link.

- **the bit error ratio** at the design point, against the target of 2.281e-4, Clause 180's: the count, its two-sided 99 % interval
  and its statement (``values["statement"]``; with no error, the bound the count gives);
- **the received power** at the photodiode (``values["power"]``): the laser's power less its 1:4 share, the splitter's excess and the
  coupling into the chip, the modulator's curve at the level table's drive, the chip's routing and its edge coupler, less the fiber's
  attenuation; the received OMA (outer) and the average power;
- **the receiver's sensitivity** and **the power margin** (:func:`~linkelf.system.link_analysis.optical_sensitivity`): the extra
  optical loss before the photodiode at which the counted bit error ratio is the target, with its interval, and the received OMA
  there;
- **TDECQ** and the transmitter's other Clause 180 checks (:func:`~linkelf.system.tdecq.run_tdecq` and
  :func:`~linkelf.system.optical_tx.run_transmitter_checks` on ``build_link(profile, part="transmitter")``).

Second, beside them, **the COM-style margin** (the slicer's, at 1e-4; ``values["margin_db"]``), read from the design point's samples at
the slicer as the 100G pluggable's.

Its profile
-----------

:func:`~linkelf.profiles.siph_pluggable.siph_pluggable_profile` is a design profile in which every value carries its status and its
source (:data:`~linkelf.profiles.siph_pluggable.DESIGN`): ``measured``, ``commercial`` (a commercial device's published figure),
``derived``, ``fitted`` (fitted to a commercial device's figures), ``inferred`` (estimated from cited values through premises no
source states, each named), ``assumption``, ``standard`` or ``design``. The values come from a
survey of commercial silicon depletion modulators and 800G DR modules:

- **the modulator** (:doc:`DepletionMachZehnder </blocks/depletion_mach_zehnder>`): two abrupt PN junctions of 6.7e17 cm^-3 in
  series push-pull, biased at 2.5 V, V_pi L 1.5 V cm, 1.3 dB/mm of loss at the bias with its slope of -0.084 dB/mm/V (the free
  carriers' index-to-absorption ratio at 1.31 um by Soref and Bennett's 1.3 um coefficients), 0.57 dB of passive loss
  and 25 dB of static extinction, the couplers' weaker weight on the arm a positive drive depletes more (the conservative side for
  the chirp; the other is the falling slope with the drive inverted). At the commercial 2.25 mm these give V_pi 6.7 V and 3.5 dB of on-chip loss; the
  design is 2.75 mm, V_pi 5.45 V, for direct drive from the DSP, longer than every published commercial
  device (about 2.5 mm at most), which the length sweep below weighs;
- **its electrode**, a travelling-wave line its junctions load (:doc:`/blocks/modulator_electrodes`): 0.198 fF/um and 2.79 ohm mm per
  junction, the unloaded line 155.5 ohm differential and an index of 2.239, fitted so that the loaded line is 90 ohm with an index of
  3.9 at f_b / 2 and a 2.25 mm modulator reaches the commercial 55 GHz from a matched 90 ohm source, its skin loss a series term,
  ended in 90 ohm on chip; its signal strips' DC resistance, 2.0 ohm per leg, turns the series term
  into a flat conductor's internal impedance, an inferred value (at DC, 3 um of aluminium at 0.011 ohm/sq over a strip 15.1 um
  wide, neither published for a commercial modulator; the slab that also gives the line's own skin loss is about 21.8 um by 2.08 um
  of aluminium, its corner 7.74 GHz), which moves no static level (the driver's source equals the termination);
- **the drive**: the DSP's driver at 45 ohm per leg, its fourth-order Bessel-Thomson at 65 GHz and its compression (2 % THD at its
  3.0 Vppd full swing), at 1.8 Vppd in its linear range, and its own noise, 14.8 nV/rtHz into a matched load, drawn at its output
  after its response and its compression; a DSP package of
  4 mm with no die pad of its own (the driver's 65 GHz is quoted port to port, its pad inside it), a 5 mm board trace
  whose loss carries its own phase (it is causal), a 50 pH flip-chip bump and the modulator's 30 fF pad (the figures below
  were read with earlier transmit-side values; as built, the design counts 1 error at its
  point (5.0e-7), a power margin of 10.61 dB (10.40 to 10.64 dB), a sensitivity of -8.48 dBm of OMA, a COM-style margin of 2.42 dB
  and TDECQ 2.66 dB);
- **the light path**: 100 mW at 1311 nm shared by four lanes (0.5 dB of splitter excess), 1.5 dB into the chip, 1.5 dB of routing and
  taps after the modulator, and the edge coupler's measured 0.82 dB to the fiber, so that the launch reaches the
  commercial modules' 2.5 to 4.0 dBm of average power per lane (with 1.5 dB there, every loss of the path an assumption, the outer
  OMA falls short of Clause 180's OMA_outer limit; the record keeps the choices);
- **the receiver**: a photodiode of 0.9 A/W and 70 GHz (its total into 50 ohm, its RC carried by its port), a TIA from its
  shunt-feedback circuit referred to its pin, its output buffer's pole at 1.5 times its 60 GHz, its noise the
  circuit's own calibrated to 16 pA/rtHz averaged through the whole response with its quoted source, AC
  coupling at 5 MHz, a CTLE of g_DC 0 to -12 dB with its
  zero and first pole at f_b / 4, a sampler on a clock of 0.02 UI RMS of jitter, a 5.5-bit ADC, an FFE and a DFE.

The corners are the laser at the end of its life (``"low_laser"``, 70 mW), a less efficient phase shifter (``"low_efficiency"``,
V_pi L 1.6 V cm) and a slower junction (``"slow_junction"``, r_j 3.43 ohm mm, fitted with the line held to the
slowest commercial EO bandwidth cited, 47 GHz at 2.5 mm; at the design's 2.75 mm the modulator alone reaches 44.7 GHz and the chain
from the driver 36.9 GHz). Each piece of the electrical chain can be given as Touchstone files in place of its model, by the profile's
``<piece>_sparams`` values (:doc:`sparameter_sections`).

.. code-block:: python

   profile = siph_pluggable_profile()
   #: three of the CTLE's settings about where the full search lands
   GDC_LIMITS = (-6.0, -4.0)
   tx = build_link(profile, part="transmitter")                  # the transmitter to the module's fiber, its settings solved by the builder
   mzm = tx.blocks["mzm"]
   print(f"modulator {mzm.length_m * 1e3:.2f} mm, V_pi {mzm.v_pi_v:.2f} V, on-chip loss {mzm.on_chip_loss_db:.2f} dB at the bias")
   print("Tx FFE c(-2)..c(6):", np.round(tx.blocks["tx"].ffe_taps, 3).tolist())
   print("level table:", np.round(tx.blocks["tx"].levels, 4).tolist())

The transmitter by TDECQ
------------------------

``build_link(profile, part="transmitter")`` builds the transmitter alone, to the module's fiber, on the profile's TDECQ grid of 64 samples per UI, its Tx FFE
zero-forced at the driver's output (two pre-cursor and six post-cursor taps), the driver's gain set for its 1.8 Vppd, and a level
table that makes the light's four levels equal through the driver's compression and the modulator's curve.
:func:`~linkelf.system.tdecq.run_tdecq` runs it against the TDECQ profile ``"P802.3dj-D3.3-180-DR2-DR4-DR8"``: SSPRQ through the
compliance channels' dispersion and the reference receiver, with Clause 180's limits.

On the design TDECQ is 2.76 dB (TECQ 2.72 dB) against the limit of 3.4 dB, with the transmitter moving its edges,
on the profile's TDECQ grid of 64 samples per UI (at 32 the measurement's window shift reaches 0.031 UI of its 0.05 UI
and a window holds one column, and TDECQ reads 2.87 dB; at 128, before the device values, 2.74 dB), with 2.08 dBm of
outer OMA and 4.26 dB of extinction, and every check passes (before its loss slope and its conductor's DC resistance,
2.77 dB, the loss slope moving it 0.0005 dB and the DC resistance 0.011 dB).

**The corners**, under the same model: the laser at the end of its life fails Clause 180's OMA_outer minimum, 0.58
dBm against 1.76 dBm (TDECQ 2.76 dB, as the nominal's, since the light's power scales out of it); the less efficient phase shifter
fails it too, by 0.0042 dB: 1.822 dBm against 1.826 dBm, its TDECQ 2.83 dB and its extinction 3.97 dB. With the design's earlier
device values it is short by 0.0034 dB, so the present ones deepen it by 0.0008 dB. It turned between the record and the rerun, which changed the jitter to edge mode and TDECQ's grid to 64 samples per UI; which of the two is not
separated (at the nominal the finer grid alone lowers TDECQ, and with it the OMA_outer limit, which would help this check). It is
the corner's recorded result, with no change to the design. The slower junction passes, TDECQ 2.97 dB with 2.08 dBm of outer OMA.
End to end, on an earlier receive front end (the corners have not been run again on the present one), every corner's design point
passes the target: 3 errors for the low laser (a power margin of 6.97 dB), 12 for the less efficient phase shifter (8.19 dB), 4 for
the slower junction (8.32 dB).

The studies that follow were run with the transmitter moving whole pulses at 32 samples per UI, under which the design reads
2.57 dB (TECQ 2.56 dB; 2.54 dB at 64), with 2.10 dBm of outer OMA against the 1.57 dBm the clause asks at that TDECQ, 4.27 dB of
extinction (at least 3.5), 2.50 dBm of average power, 4.8 % overshoot and 4.3 % undershoot; every check passes, and so do the
transmitter's own (:func:`~linkelf.system.optical_tx.run_transmitter_checks`: a 7.37 ps transition time against 8 ps, the
wavelength and the side-mode suppression). Taken out one at a time, the transmitter's jitter costs 0.27 dB of TDECQ, the DSP's
package 0.26 dB, the laser's noise 0.23 dB and the DAC 0.08 dB; the driver's noise, the bump and pad, the loss modulation, the
Tx FFE, the level table and the driver's compression each under 0.04 dB. The pieces the published values leave open move it
most: a 150 pH bump in place of 50 pH, 0.26 dB; a 200 pH wire bond in place of the flip chip, 0.53 dB; a 10 mm trace in place of
5 mm, 0.11 dB. The modulator's bias 10 degrees either side of quadrature gives 2.51 and 2.73 dB (its RLM 0.88, extinction 5.1
and 3.6 dB), still passing. Of the corners, in that study, the less efficient phase shifter passed (2.59 dB, 3.98 dB of
extinction; it now fails by 0.0042 dB, above, the cause not separated), and the laser at the end of its life did not: 70 mW left
0.60 dBm of outer OMA, short of its 1.57 dBm, a finding the design keeps. With 1.5 dB assumed at the fiber in place of the
measured 0.82 dB the outer OMA is 1.42 dBm, 0.15 dB short of the limit, which is why the measured value is taken.

.. code-block:: python

   tdecq = run_tdecq(tx, "P802.3dj-D3.3-180-DR2-DR4-DR8")

The modulator's length trades the swing it needs against its bandwidth. From 2.25 to 4 mm TDECQ rises from 2.48 to 2.80 dB (2.51,
2.57, 2.60, 2.63, 2.69 and 2.75 dB between), the same at 1.0 and 1.3 dB/mm, since the loss per millimetre scales the light alone; the
shortest is 0.10 dB below the design's. At 2.25 mm the extinction ratio, 3.46 dB, falls short of the clause's 3.5 dB at either loss;
from 2.5 mm up every check passes at both losses, the outer OMA highest near 3.5 mm (3.1 dBm at 1.0 dB/mm, 2.1 dBm at 1.3 dB/mm) and the
extinction growing to 6.5 dB at 4 mm. With 1.5 dB at the fiber every length at 1.3 dB/mm falls short of the outer OMA's limit, and from
2.5 mm every length at 1.0 dB/mm passes. An electrode longer than about 2.5 mm is past every published commercial device, so the
sweep's longer modulators are the model's, not a product's.

The link end to end
-------------------

``build_link(profile)`` adds 500 m of fiber at 1311 nm (its ``dispersion`` variant ``"min"`` or ``"max"`` puts the compliance
channels' dispersion on it), the photodiode, its bond and the TIA, then the DSP's receiver. At each of the CTLE's settings the FFE
and the DFE are solved by minimum mean-square error for the link's small-signal pulse and the noise at the sampler, as the 100G
pluggable's, and the search counts each setting at one stressed point and keeps the one with the fewest errors, a tie going to the
lower peaking (:doc:`pam4_pluggable`). The sampler is placed with the transmitter's delay (its jittered hold, half a UI), as the 100G
pluggable's.

The receiver's numbers of taps, one pre-cursor and six post-cursor FFE taps with one DFE tap, are the design's own, from a study of
the slicer's margin against them (up to six pre-cursor taps, twelve post-cursor taps and two DFE taps; of the sets beyond which more
taps add under 0.1 dB, the one with the fewest). The residual inter-symbol interference after the transmitter's FFE is small, so the receiver's equalizer
has little to do.

.. code-block:: python

   narrow = profile.apply(design_profile("three CTLE settings", limits={"g_DC": GDC_LIMITS}))
   conf = configure(build_link(narrow), narrow)
   try:
       StatisticalEngine().run(conf)
   except NotImplementedError as refused:
       print("statistical engine:", str(refused)[:150], "...")
   run = optical_sensitivity(conf)
   v, w, s = run.values, run.values["power"], run.values["sensitivity"]

On the design, at 32 samples per UI with the transmitter moving its edges, the device values and
the receive front end, the stressed point is 10.36 dB of extra loss, where the setting nearest -6 dB of DC gain
counts the target; the search counts every setting there and keeps g_DC 0 dB, the CTLE's setting with no peaking. The pick is made
where the link is short of light, a choice for the receiver's sensitivity. Then:

- the design point counts 2 errors in 1,999,966 bits, BER 1.0e-6 (99 %: 5.2e-8 to 4.6e-6), against the target of 2.281e-4, a pass;
- the received OMA is +2.13 dBm; the receiver's sensitivity is -8.25 dBm of OMA, a power margin of 10.38 dB (10.23 to 10.48 dB, an
  approximate interval from the counts of the trial at the target and of its neighbour);
- TDECQ is 2.76 dB (above);
- beside them, the COM-style margin (the slicer's, at 1e-4) is 1.71 dB, the worst side the lower side of the top level: the outer levels'
  tails are the widest.

The receive front end moved these figures: before it the stressed point was 8.34 dB, the
search kept g_DC -2 dB, the design point counted 7 errors (3.5e-6), the sensitivity was -6.36 dBm of OMA, the power margin 8.49 dB
and the COM-style margin 1.82 dB. The power margin rose 1.89 dB, most of it because the TIA's noise is now its circuit's own, the
amplifier's noise calibrated to the averaged 16 pA/rtHz: at the CTLE setting (g_DC -5 dB) that change adds 2.11 dB and the TIA's
output buffer pole takes back 0.16 dB; the TIA's circuit at its pin (-0.84 dB) and the photodiode's RC
counted once (+0.42 dB) move it less, and the search's own pick on the new front end adds about 0.4 dB.

The design point's errors come with the transmitter's edges. In a study at earlier device values, the transmitter's
jitter alone puts 1.66 % of the outer levels'
distance as noise at the slicer under edges and 1.33 % under whole pulses (1.24 times); counted over about 8 million bits at 32
samples per UI, the design point holds 7 errors under edges (8.8e-7, 99 %: 2.5e-7 to 2.1e-6) and none under whole pulses (below
5.8e-7), and the same at the CTLE setting g_DC -3 dB (5 errors and none), and at 16 samples per UI (21 and 10 errors under edges, none
under whole pulses). Every count lies some two decades below the target.

The search takes about a minute and a half at 32 samples per UI, the run with its sensitivity some two minutes.

Where the optical models come from
----------------------------------

The source of every value is in the profile, beside it. In short:

.. list-table::
   :header-rows: 1
   :widths: 20 42 38

   * - Model
     - Published source
     - Fitted or assumed
   * - Silicon Mach-Zehnder
     - Liu et al., arXiv 2611.35453 (2026): the doping and the bias; commercial modulators' data: V_pi L and the EO bandwidth
     - fitted: the junction's resistance and the unloaded line; assumed: the phase shifter's loss and the static extinction; the length is the design's
   * - Laser
     - uncooled 1311 nm DFB data sheets: its power; J. Johnson, ITU-T workshop, July 2026: an industry model's RIN and linewidth
     - assumed: its coupling into the chip
   * - Fiber
     - IEEE P802.3dj D3.3 Clause 180: the reach
     - the design's: a nominal fiber's loss and dispersion
   * - Germanium photodiode
     - a waveguide photodiode at 1310 nm published in 2025: its responsivity; Khairi et al. (2024): its bandwidth
     - the design's: its capacitance and shunt resistance

What it leaves out
------------------

The host's electrical interface and its C2M channel; MLSE; a common mode; reflections into the laser;
a junction capacitance that follows the swing; the heater's control loop.
