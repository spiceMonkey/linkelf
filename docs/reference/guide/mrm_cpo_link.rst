Run the micro-ring co-packaged NRZ link
=======================================

The micro-ring co-packaged NRZ link is a reference design of one lane of an optical compute interconnect of the OCI type: NRZ at
53.125 GBd on a wavelength grid of four lanes near 1310 nm, over 500 m of single-mode fiber, judged against the OCI's bit error
ratio target, 2.4e-4, and its transmitter and receiver rows. An external laser source feeds the module; a micro-ring
modulator on that light, driven by a CMOS driver through the package's crossing, makes the lane; the receiver takes its wavelength out of
the group with a drop ring, then a photodiode, a TIA, a CTLE, a slicer and a digital bang-bang clock recovery. The group's other three
lanes are built too, each its own laser, ring and transmitter, and reach the same photodiode through the drop ring's leak. Two setups
judge it: the transmitter by TDEC at TP2 through the OCI's reference receiver with the OCI's limits, and the link end to end in the
time-domain engine. The example (:ref:`sphx_glr_auto_examples_optics_plot_mrm_cpo_nrz.py`) shows the ring's operating point and
the transmitter's eye.

.. raw:: html

   <pre class="mermaid">
   flowchart LR
     subgraph ELS["external laser source"]
       L["laser 17 dBm&lt;br/&gt;1310.28 nm"] --> SPL["1:4 split&lt;br/&gt;and routing"]
     end
     subgraph TXM["module, transmit"]
       DRV["CMOS driver&lt;br/&gt;2 Vpp, 50 ohm"] --> PAD["crossing&lt;br/&gt;2.5D interposer"] --> RING["micro-ring&lt;br/&gt;Q_L 4,000"]
       SPL --> RING
       RING --> TXP["bus, coupler,&lt;br/&gt;pigtail"]
     end
     subgraph RXM["module, receive"]
       RXP["pigtail, coupler,&lt;br/&gt;splitter-rotator"] --> DROP["drop ring&lt;br/&gt;57.2 GHz"] --> PD["photodiode"] --> XR["crossing"] --> TIA["TIA"]
       TIA --> AC["AC coupling"] --> CTLE["CTLE"] --> S["sampler"] --> D["slicer"]
       D --> CDR["bang-bang&lt;br/&gt;clock recovery"] --> S
     end
     N["three neighbour lanes&lt;br/&gt;each its own laser and ring"] -.->|"through the drop ring's leak,&lt;br/&gt;as current, with its shot noise"| PD
     N -.->|"their rings on the bus,&lt;br/&gt;on their own data"| RING
     TXP -->|"TP2: 500 m fiber, 2.5 dB,&lt;br/&gt;its reflections"| RXP
     TXP -.->|"TDEC: OCI's reference&lt;br/&gt;receiver"| REF["TDEC"]
   </pre>

The figures
-----------

As the pluggables' (:doc:`pam4_pluggable`, :doc:`siph_pluggable`), all simulated from the block models in the time-domain engine:
the ring's transmission moves with the drive and the photodiode squares the field, so the statistical engine refuses the link.

- **the bit error ratio** at the design point, on PRBS31 (the OCI's sensitivity pattern), against 2.4e-4: the count, its two-sided
  99 % interval and its statement;
- **the received power** at TP3 and at the photodiode (``values["power"]``): the laser's power less its path to the ring, the ring's
  two levels, then each loss in closed form;
- **the receiver's sensitivity** and **the power margin** (:func:`~linkelf.system.link_analysis.optical_sensitivity`): the extra
  loss in the plant (every lane's, as an attenuator in the fiber moves them together) at which the counted bit error ratio is the
  target, with its interval, and the received OMA there, at TP3, judged against the OCI's limit, the larger of -8.2 dBm and TDEC
  less 9.6 dB;
- **TDEC** and the transmitter's other OCI rows at TP2: OMA, OMA less TDEC, average power, extinction ratio, transition time,
  overshoot and RIN_OMA.

Second, **the COM-style margin** (the slicer's, at 1e-4; ``values["margin_db"]``) from the design point's samples at the slicer.

Its profile
-----------

:func:`~linkelf.profiles.mrm_cpo_nrz.mrm_cpo_nrz_profile` is a design profile in which every value carries its status and its source
(:data:`~linkelf.profiles.mrm_cpo_nrz.DESIGN`). The OCI's own values (the rate, the target, the wavelength grid, the plant's loss,
multipath penalty and dispersion, the laser source's RIN and linewidth) come from its TDEC profile, ``tdec_profile("OCI-1.0-200G-NRZ")``.

- **the light**: 17 dBm from the laser source, 11.72 dB to the ring (its polarization-maintaining fiber, connector, 1:4 split and
  routing), 5.28 dBm at the ring; the laser's RIN the OCI's -144 dB/Hz held to 60 GHz, then falling 40 dB a decade (an assumption: a
  RIN given white would run to half the sample rate);
- **the ring** (:doc:`MicroRing </blocks/micro_ring>`): 6 um radius, group index 4.0, loaded Q 4,000 and intrinsic Q 9,000, over-coupled,
  19.1 dB deep; at its bias of 1 V of reverse bias its resonance sits 0.6 of its half-width red of the laser, and its abrupt
  junction moves it 29 pm/V at the bias on the square-root law, the loss moving with it by q 0.06; it heats by
  136 pm/mW of absorbed power, its heater's lock holding the mean: by default the ring is held at that balance and the wander the
  data's light adds about it (0.15 pm rms, at most 0.5 pm) is counted in the lock's 10 pm; with ``thermal=True``
  it runs in time through a one-pole thermal state of 0.5 us; the
  driver puts 2 Vpp across the junction (0 V and 2 V) through the package's crossing (below);
- **to TP2**: 2.8 dB of bus, coupler and pigtail. The levels in closed form give -3.71 dBm of OMA and -3.38 dBm of average power
  at TP2, an extinction of 4.36 dB;
- **the plant**: 500 m of fiber, its dispersion at the lane's wavelength (or the OCI's extremes), 2.5 dB of loss and its
  reflections, to TP3;
- **the receiver**: 3.1 dB to the drop ring (pigtail, coupler, splitter-rotator and waveguides), a drop ring of 57.2 GHz (0.92 dB
  at its peak, 22.3 dB of isolation at the 400 GHz neighbours), the photodiode realized with the front end (below; 0.92 A/W on 2.5D,
  0.94 A/W on 3D) as its equivalent circuit, the package's crossing, the TIA from its response and its loading over the shunt-feedback circuit (:doc:`tia_circuit`;
  2 kohm through its buffer, 35 GHz), its offset loop taken as an AC coupling, a CTLE of 0 to -7 dB of DC gain (0 to 5.3 dB of
  peaking), a slicer
  of four interleaved comparator groups with their offsets drawn and trimmed, and a digital bang-bang clock recovery
  of 4 MHz, updated every 16 UI through an interpolator of 64 steps per UI.

**The package's crossing** (row ``integration``). The electrical die and the photonic die meet through the package:

- ``"2p5d"``, the default: a 2.5D silicon interposer. On each side the electrical die's pad and ESD (its clamp 20 fF), its
  microbump (10 pH, 0.03 ohm, :class:`~linkelf.blocks.SeriesImpedance`), the interposer's land (12 fF with the bump), its
  redistribution line (:class:`~linkelf.blocks.RlgcLine` from its per-millimetre R, L and C, its skin corner and its loss tangent),
  the photonic die's land, microbump and pad (6 fF). Each crossing has its own line: the receive line is 0.35 mm of a 2 um strip
  (``rx_rdl_length_mm`` and the ``rx_rdl_`` rows: 107 fF/mm, 0.418 nH/mm, 10.18 ohm/mm at DC), the transmit line 0.5 mm of a 4 um
  strip (the ``rdl_`` rows: 137 fF/mm). These are values surveyed from published 2.5D packages (one bump and
  one clamp on both crossings). The driver's response through
  it to the junction falls 3 dB at 78.3 GHz with the clamp lumped (73.4 GHz at the study's rows);
- ``"3d"``: hybrid bonding, the dies face to face: each side's pad and ESD, the bond (1 fF), the other die's pad; 86.4 GHz;
- ``"recorded"``: the pad and bond the design was first built with (47.7 GHz), its photodiode's port 25 fF, its TIA as designed.

**The receive crossing's on-chip traces**. Each die's own wiring on the receive side is a distributed line
(:class:`~linkelf.blocks.RlgcLine`, one leg's): ``rx_pic_trace``, the photonic die's top metal from the photodiode's anode to its
bump or bond pad (its via stack in the pad's figure), first in the crossing; ``rx_eic_trace``, the electronic die's route from the pad
past the ESD clamp's tap to the TIA's input device, last. Each is 50 um on the interposer (``pic_trace_2p5d_m``,
``eic_trace_2p5d_m``) and 5 um bonded (``pic_trace_3d_m``, ``eic_trace_3d_m``), of a shielded top-metal line: 150 fF/mm, 0.42 nH/mm,
5 ohm/mm at DC with a skin corner at 2.9 GHz (the ``trace_`` rows, a field calculation of on-chip routes). ``rx_trace_corner``
takes ``"low"`` (each length at its ``_min`` row, a lone narrow wire's law) or ``"high"`` (each at its ``_max`` row, a line close
over a plane). A trace of length 0 is no block. The two add 15 fF to the node on the interposer and 1.5 fF bonded.

Each capacitance is counted once at the TIA's input: the TIA's own 20 fF holds its pad, so the receive side adds no pad of the
electrical die's (its ESD stays), and the photodiode's 15 fF is its own (the recorded port's 25 fF held its bond and pad, now the
crossing's). The source at the TIA's input is 117.45 fF on the interposer and 22.6 fF bonded, 137.45 and 42.6 fF with the TIA's
own. Without the traces the interposer's is 122.45 fF with the TIA's own.
**The pads' ESD networks**. Every high-speed pad of the electronic die carries an ESD network
(:class:`~linkelf.blocks.EsdNetwork`, :doc:`/blocks/networks`): its clamp the die's (``eic_esd_c_f`` on the interposer,
``hb_esd_c_f`` bonded), the network around it by ``tx_esd_topology`` and ``rx_esd_topology``. The photonic die's photodiode and ring
carry none. The topologies, each from its closed form
(:mod:`~linkelf.core.signal.analog.esd_circuit`):

- ``"tcoil"``, the transmit pad's default: a bridged T-coil with the clamp at its centre tap (Galal and Razavi, 2003), its coils and bridge
  capacitance set by the capacitance it compensates and the resistance it is designed against. That resistance is the driver's
  output resistance on the transmit side and the TIA's input resistance on the receive side. On the transmit side it is
  ``driver_ohm`` at the system level, with ``esd_damping`` sqrt(3)/2 (a coupling of 1/2, a flat group delay). With the driver as
  its circuit (``tx_driver_model="circuit"``) the T-coil and the driver are solved as one network: the T-coil's damping, the
  capacitance it compensates and the resistance it is designed against are chosen with the driver's width, within the bounds the
  T-coil states, so the step at the junction, through the driver's own switch-level circuit, meets ``driver_edge_s`` (12.3 ps on
  the interposer, 10 ps bonded unless given: below) and, seen through the OCI's reference receiver (the fourth-order Bessel-Thomson
  response TP2 is read through), settles to 1 % of its final value by 2 UI past its crossing, at the least energy per bit; the
  junction's own ringing is reported beside it. The peaking coil and the distributed line are designed against the circuit's own
  output resistance and drains, at the fixed point where the circuit sized on the network gives them back;
- ``"peaking"``: a series coil after the clamp;
- ``"distributed"``, the receive pad's default at both crossings: the clamp in ``esd_sections`` parts along a
  line of the termination's impedance (in the co-design the resistance it is designed against is a free variable);
- ``"lumped"``: the clamp alone, the build before the decision.

The coils' loss is their Q, ``esd_coil_q`` at ``esd_coil_q_f_hz``, and their resistance grows with frequency.

**The receive front end** (row ``tia_build``). The TIA is solved on the exact network at its input pin. That
network is the photodiode, the crossing and the ESD network reduced to their Norton equivalent at the pin
(:func:`~linkelf.blocks.network_norton`), not a capacitance summed. Its noise is integrated through the same network: the feedback
resistor, the amplifier's voltage noise through the node's admittance, the gain stages, the network's own thermal noise and the
photodiode's dark current. The four builds:

- ``"codesigned"``, the default. The photodiode, the receive ESD network and the TIA are realized together as one group
  (``rx_groups``) for the least output noise referred to the optical input (``rx_group_objective``). Each member meets
  its own system level: the ESD network its clamp, the TIA its response (35 GHz and its transimpedance), a photodiode by its
  geometry its bandwidth.
  The TIA is a shunt-feedback loop and gain stages (:class:`~linkelf.core.signal.analog.tia_circuit.MultiStageTia`) built from the
  last stage back on the die's device figures (from its device table, the design's ``oci_design_rx``: f_T, the capacitance ratios,
  the noise coefficient and the intrinsic gain; V* and the supply stay the design's rows ``die_v_star_v`` and ``die_vdd_v``).
  Its free variables are the input capacitance (``tia_c_in_min_f`` to ``tia_c_in_max_f``; its pad's ``tia_c_fixed_f`` included),
  the stages' gain and count, and their pole. The input devices' g_m follows from the die's f_T and their gate. The amplifier's
  noise comes from the die: e_n² C_in = X 4 k T γ_n / ω_T, with γ_n and ω_T the die's (its table's ``gamma_n`` and ``omega_T``) and C_in
  the TIA's whole input. X (``tia_noise_excess``, 3.75) is a calibration to published TIAs, stated as one factor. It puts
  f_T / (γ_n X) at 80 GHz, the middle of what they show. The devices' power is held within
  ``tia_power_max_w``.
  A loop's response has two designs. Both give the same R_T, f0, Q and A0 f_A. The larger root has the larger R_F,
  the lower A0 and the higher f_A. The smaller root has the smaller R_F, the higher A0 and the lower f_A. The smaller root is a
  circuit only where R_T w0 C_T is below Q (0.707 for a Butterworth loop). Where both are circuits, the TIA keeps the quieter one
  that meets its bounds. On this design's nodes R_T w0 C_T is 2.6 to 88, so only the larger root is a circuit.
  The solve (:func:`~linkelf.system.realize.realize_group`) runs Powell's method from 6 starts and polishes the best. The starts
  are taken by rank, each skipped that lies within ``START_SPACING`` of one already taken on the variables' [0, 1] map, so they
  spread across basins: the design's grid of starts shares the ESD network's seed values, and the best few by rank alone crowd one
  basin (on the 3D rungs a basin 6 to 13 % noisier than the best). The spacing is set by a rule, half the root mean square
  distance of two random points of the map (0.204). Each fresh solve ranks 512 Sobol points on the bonded crossing and 256 on the
  interposer. The co-design takes a caller's ``seeds`` (other designs' solutions), clipped into its bounds, on a budget of their
  own: up to 6 more searches after the group's own, spread the same way, so a seed adds a search and never displaces one. It runs
  in stages: first with the photodiode's geometry (and the line's width) held at their rows, then releasing them one at a time.
  Each stage keeps the better of a fresh solve and a run on from the last stage's point, so releasing a member never ends worse
  than holding it, nor than a solve with it free from the start. One solve can still end a few percent noisier than the best
  design known at the same rows, and where it ends moves with the spacing. The values stored by integration in
  ``rx_front_values`` are therefore a seeded solve at the reference design's rows: the defaults step solved
  each crossing once, seeded with the two designs the ladder found for it (its distributed clamp's
  and its T-coil's), with the power bound. The link is built at them, each member checked against its own system level there. Stored values that do not name exactly the profile's free variables are not
  used: the group is solved again on the build.
- ``"rebuilt"``: the TIA alone, rebuilt from its response on the exact network, within its amplifier's bounds (``tia_a0_max``,
  ``tia_gbp_max_hz``). Where its core's gain-bandwidth passes the die's f_T it warns
  (:class:`~linkelf.core.signal.analog.tia_circuit.AmplifierBeyondProcessWarning`).
- ``"summed"``: the earlier build, the TIA from its response at the node's capacitance summed. Its amplifier's voltage noise is
  held, so its circuit values and noise follow the capacitance: on the interposer 528 ohm of feedback, a gain-bandwidth of 1.1 THz
  and 34.3 pA/rtHz averaged with the crossing; bonded, 611 ohm, 255 GHz and 14.0 pA/rtHz. At the published package study's own
  counting (its receive-side pad added to the TIA's), this TIA reads that study's feedback resistor, gain and gain-bandwidth, its
  bandwidth within 0.5 % and its averaged noise within 1 %. The microbumps' 0.03 ohm is the difference.
- ``"designed"``: the recorded TIA behind any crossing.

**At the defaults**. The stored fronts are solved at the rows above with
the receive crossing's traces and the distributed clamp at both crossings, then counted in the time domain (the
CTLE and a one-tap DFE at its system level, the clock recovery locked, 2.0M bits at the design point):

.. list-table::
   :header-rows: 1

   * - crossing
     - noise at the optical input (uW RMS)
     - photodiode (um)
     - TIA stages, R_F (ohm), power (mW)
     - sensitivity (dBm OMA)
     - power margin (dB, 99 %)
   * - 2.5D, before (T-coil, the published package study's rows)
     - 3.368
     - 24.3
     - 4, 251, 9.61
     - -11.18
     - 4.97 (4.88 to 5.05)
   * - 2.5D, the defaults with every carrier collected
     - 2.922
     - 30.4
     - 4, 243, 9.77
     - -11.75
     - 5.54 (5.44 to 5.62)
   * - 2.5D, the defaults (90 % collected)
     - 3.060
     - 12.5
     - 4, 338, 8.20
     - -11.51
     - 5.30 (5.18 to 5.38)
   * - 3D, before (T-coil)
     - 1.419
     - 14.2
     - 5, 1115, 4.48
     - -14.88
     - 8.67 (8.64 to 8.81)
   * - 3D, the defaults with every carrier collected
     - 1.360
     - 20.2
     - 2, 945, 2.44
     - -15.07
     - 8.86 (8.79 to 8.94)
   * - 3D, the defaults (90 % collected)
     - 1.441
     - 18.0
     - 2, 936, 2.37
     - -14.77
     - 8.56 (8.48 to 8.64)

**The photodiode's collection** (row ``pd_quantum_efficiency``). The photodiode collects 90 % of the carriers its
light frees, an assumption that stands for its coupling and contact losses. The anchored device keeps its measured 0.93 A/W at
14.2 um, and a longer one approaches 0.95 A/W, inside the 0.9 to 1.0 A/W measured on published O-band waveguide diodes. With every
carrier collected the solve would lengthen the photodiode to 1.05 A/W on 2.5D and 1.01 A/W on 3D, and the sensitivity would read
0.24 dB better on 2.5D and 0.31 dB better on 3D. With the driver as its circuit the sensitivity is -10.39 dBm OMA with a power
margin of 4.18 dB (4.10 to 4.31) on 2.5D and -13.39 dBm OMA with 7.18 dB (7.00 to 7.23) on 3D. With the slicer alone, the profile's
own receiver, it is -10.99 dBm OMA with 4.78 dB (4.70 to 4.88) on 2.5D.
The other counts of the co-designed fronts on this page (the paragraphs below, the table of drifts, the stressed receiver test)
are with every carrier collected.

On the interposer the node falls from 179.5 to 137.45 fF (122.45 fF without the traces), and the noise at the optical input by
13 %; without the traces it would be 2.758 uW and -12.01 dBm OMA (counted the same way), so the two traces cost 5.9 % of the
noise and 0.27 dB of sensitivity. Bonded, the traces add 1.5 fF and the distributed
clamp's front is 4.1 % quieter than the T-coil's. The distributed fronts, read at the new rows, hold on the interposer
(3.041 uW) and are refused bonded (the TIA's shape 1.295 dB RMS from its target), so both were solved again. On the transmit side the
interposer's pad network compensates 30 fF in place of 50 fF: TDEC at TP2 falls from 1.20 to 1.10 dB with the system-level driver,
and the receiver row's limit stays -8.2 dBm OMA. With the driver as its circuit on the same T-coil (designed against the circuit's
own output resistance and drains) the circuit sized on the lighter load is 10 % narrower, its output resistance
78.1 ohm in place of 70.3 ohm and its 12.3 ps edge held at its loading, and TDEC at TP2 rises from 2.94 to 3.29 dB; on a lumped pad
it falls from 3.38 to 3.33 dB. Bonded, nothing on the transmit side moves (the circuit on the T-coil 3.22 dB). The sensitivity improves by 0.56 dB on
the interposer and by 0.19 dB bonded, each against the T-coil before; every count is 0 errors in 2.0M bits at the design point.

**The driver and its T-coil solved as one**. The two design points were counted again with the
driver as its circuit: the push-pull with cascode sides at 2.0 Vpp (the stack at that swing holds its devices past their rating and
is refused), its width and the transmit T-coil co-optimized. At TP2, TDEC is 2.41 dB on the interposer (3.43 dB with the same driver
on the T-coil designed for a lumped source) and 3.45 dB bonded (3.83 dB); OMA - TDEC is -6.11 dBm, met, on the interposer and
-7.15 dBm bonded, where it and TDEC's own row are not met. RIN_OMA reads -135.0 and -135.1 dB/Hz: the T-coil moves it by less than
0.1 dB, and the row is not met with the laser source at its own limits (below). Counted the same way, with 0 errors in 2.0M bits
at the design point, the sensitivity is -10.66 dBm OMA with a power margin of 4.45 dB (4.37 to 4.59) on the interposer and
-13.14 dBm OMA with 6.93 dB (6.78 to 7.05) bonded, 1.09 and 1.93 dB short of the driver at its system level, whose TDEC at TP2 is
1.10 and 0.69 dB.

**The bonded crossing's driver edge** (row ``driver_edge_s``). The edge the driver's circuit is sized to is 12.3 ps on the
interposer, derived from the OCI's 17 ps transition time at TP2, and 10 ps bonded unless one is given. Bonded, the least-energy
driver at 12.3 ps (4.88 um a side, 34.3 fJ/b, an output resistance of 246 ohm) misses TDEC and OMA - TDEC at TP2 (above). With the
bonded edge swept, each driver solved with its T-coil, 11 ps costs 34.8 fJ/b and meets OMA - TDEC by 0.05 dB only (-6.85 dBm, TDEC
3.15 dB); 10 ps costs 36.6 fJ/b, about 2 fJ/b more than 12.3 ps, and meets both rows by more than 0.5 dB, so it is the bonded
default. There the driver is 5.59 um a side with an output resistance of 215 ohm, and its T-coil is designed at a damping of 1
against 190 ohm and 29.8 fF. At TP2, TDEC is 2.62 dB, OMA - TDEC -6.32 dBm and the transition time 14.3 ps (15.7 ps at 12.3 ps);
RIN_OMA reads -135.10 dB/Hz with the reflector and -136.35 dB/Hz without, each within 0.02 dB of its reading at 12.3 ps, and is
still not met. Counted the same way, with 0 errors in 2.0M bits at the design point, the sensitivity is -13.70 dBm OMA with a power
margin of 7.49 dB (7.38 to 7.57), against -13.14 dBm OMA and 6.93 dB at 12.3 ps. The interposer's driver meets TDEC at 12.3 ps
(2.41 dB) and keeps that edge.

**The photodiode** (row ``pd_topology``). Under the co-designed front end the photodiode is a waveguide germanium PIN
diode (:mod:`~linkelf.core.signal.optical.waveguide_photodiode`). Three forms:

- ``"si_contacted_ge_pin"``, the default (:class:`~linkelf.core.signal.optical.waveguide_photodiode.SiContactedGePin`): the form a
  foundry micro-ring link uses, an undoped germanium strip contacted through doped silicon, anchored on a measured device at its
  bias (the ``pd_anchor_`` rows, a published imec diode: 14.2 um long, 0.5 um of germanium, 6.8 fF at -1 V with its pad fitted
  apart, 103 ohm, 0.93 A/W and 44 GHz at 1310 nm, 2.4 nA). A parallel-plate law gives 68 to 73 % less than that device, because
  its capacitance is the depletion in the doped silicon, which moves with the bias. So the capacitance scales with the length at
  the measured 0.479 fF/um, of which the contact rails' 0.04 fF/um is the ledger's contact part. The series resistance goes as 1 /
  L, the dark current as W² L, and the responsivity as 1 - exp(-Γ α L) (Γ 0.325 on germanium's 8,260 /cm with
  ``pd_quantum_efficiency``'s 90 % of the carriers collected, 0.181 with every one). The transit term is
  the measured device's: the uniform form that gives its 44 GHz with its own RC, 46.7 GHz, the same at any length.
  ``pd_c_corner`` takes the low corner (5 fF, ``pd_c_low_f``) or the high one (17 fF, ``pd_c_high_f``, a vertical diode's
  class) over the same length.
- ``"lateral_ge_pin"`` (:class:`~linkelf.core.signal.optical.waveguide_photodiode.LateralGePin`): a germanium fin by its geometry,
  the junction a parallel plate ε_Ge h L / w_i, the transit both carriers' drift across the intrinsic gap at their saturated
  velocities; at a published O-band diode's 18 um, 210 nm and 0.25 um gap, 2.2 fF of junction and ``pd_c_contact_f``'s 2 fF.
- ``"vertical_ge_pin"`` (:class:`~linkelf.core.signal.optical.waveguide_photodiode.VerticalGePin`): its intrinsic layer under a
  germanium width, the plate ε_Ge W L / t_i with Palmer's edge factor for each side, still 12 to 22 % below three measured
  vertical diodes; 15 um by 2 um over 0.4 um is 14.6 fF (the plate alone 10.8).

A device's pads belong to the crossing. ``pd_geometry_free`` frees the length (and, by geometry, the gap or the width) in the
group's solve; False holds the device at its rows. ``"fixed"`` is the photodiode by its figures (``pd_c_f``, 15 fF;
``pd_responsivity_a_per_w``; its transit term from ``pd_bandwidth_hz``), which the other TIA builds take too.

Every capacitance at the TIA's node is counted once, by part: the photodiode's junction and contacts (or its 15 fF figure), each pad
and land of the crossing, the line's C' times its length, the ESD network's clamp and pad, and the TIA's pad and gate. The design's
``rx_node_ledger`` lists them. That sum is the load's low-frequency limit only. The interposer's line is
distributed, so the load the TIA's pin sees rises with frequency. ``rx_pin_load`` reads it from the network as an effective
capacitance, Im Y_s / ω, with Re Y_s and the current gain H(f). With the photodiode by its figures and a lumped clamp on the
interposer at the published package study's rows it reads 159.5 fF at DC, 164 fF at 10 GHz and 206 fF at 26.6 GHz, and the crossing
resonates near 46 GHz. The summed
build is today's design, derived against the lumped figure; every other build is solved on the network.

**The line as a member**. On the interposer the receive line can join the group (``rx_groups`` with ``rx_rdl``
among its members). Its free variable is the strip's width, from ``rdl_width_min_m`` (0.4 um, the rule table's minimum) to
``rdl_width_max_m`` (20 um). Its per-length law follows the width (``rdl_width_law``,
:class:`~linkelf.core.signal.analog.line_law.LineWidthLaw`): R_dc, the skin corner, L and C' from a field calculation of the
line's cross-section at each width, fitted to the same causal law as the ``rdl_`` rows. Across the range the impedance runs from
85 ohm to 19 ohm. Its seed is ``rdl_width_m``, 2 um, where the law gives the ``rx_rdl_`` rows. ``rx_rdl_length_mm`` sets the receive
line's own length; the transmit line keeps ``rdl_length_mm``.

The interposer's receive side costs signal-to-noise: at the sampler, at the CTLE setting the recorded crossing's search chose,
14.1 mV of noise against the recorded crossing's 4.9 mV, a slicer signal-to-noise of 12.6 dB against 20.3 dB. Its microbumps
resonate with the pads near 480 GHz, past the grid's 32 samples per UI, so the time domain warns of that section's half-rate
content (:doc:`/blocks/networks`); the TIA's response holds it far below the slicer's band.

**The mixed-signal equalizers**. Three rows set each equalizer's model, ``"off"``, ``"ideal"``,
``"system"`` (its system level: a driver's FFE of :class:`~linkelf.blocks.DriverFfe`, an analog Rx FFE of
:class:`~linkelf.blocks.AnalogFfe` before the sampler, an analog DFE of :class:`~linkelf.blocks.AnalogDfe`) or, for the two in the
receiver, ``"circuit"``, the circuit derived from that system level (below):

- ``tx_ffe_model``, ``"off"`` by default: a two-tap FFE in the driver of every lane (the neighbours' too), its post-tap's skew and
  each tap's jitter at its system level (``tx_ffe_tap_skew_ui``, ``tx_ffe_tap_jitter_rms_ui``);
- ``rx_ffe_model``, ``"off"`` by default: a three-tap FFE with its cursor in the middle, its summer's bandwidth and noise and its
  taps' DAC at its system level (``rx_ffe_*`` rows); its cursor delays the decision by one UI, which the solve puts in the sampler's
  phase;
- ``rx_dfe_model``, ``"ideal"`` by default with ``dfe_taps`` its taps (0, the slicer alone, unless ``"system"``, whose feedback
  takes 0.65 UI, about what its comparator needs, and whose summer's time constant is a sixth of one; ``rx_dfe_unrolled`` its unrolled form, whose edge samplers
  see tap 1's ISI).

**The receive equalizers and the phase interpolator as circuits**, each off by default and set on its own. Each is
derived from its block's response on its loading, with the receive side's device table and the receiver die's supply ``die_vdd_v``, and
its noise and compression run in place of the stated noise:

- ``rx_ffe_model="circuit"``: a line of coils with a differential pair per tap (``rx_ffe_topology`` ``"coil_line"``), or a line of
  buffers (``"buffer_line"``), which these devices refuse at the baud rate's bandwidth: its cells load themselves. Each tap's pair is
  sized for its own range, ``rx_ffe_tap_range``, which the system level holds too: one full scale of 1.2 for every tap leaves the
  summer no headroom. Coils of a Q of 15 (``rx_ffe_coil_q``) lose 1.4 and 1.7 dB in the two cells, and the line's input stands
  1.4 dB up, so its main tap reads a gain of 1.00, as the system level's 0.3 dB does within 3 % (``rx_ffe_cell_loss_max_db`` and
  ``rx_ffe_cell_bandwidth_min_hz`` are the circuit's own bounds). The line takes its input from a source
  matched to it; that stage and its power are in no figure;
- ``rx_dfe_model="circuit"``: a resistively loaded summer, its tap's pair sized for the slicer's level at hand;
- ``cdr_pi_model="circuit"``: a current-summing interpolator on the quarter-rate clock (``cdr_pi_topology``, ``cdr_pi_weights``), or
  inverters tied together (``"cmos"``, with a device table that holds a switch's figures, ``cdr_pi_device_table``). Its table of phases
  runs in the clock recovery and its jitter joins the sampling clock's.

**What the lane's decisions and clocks cost**. One summer and one interpolator's core are what the noise, the settling
and the jitter are simulated from, 0.028 pJ/bit together, and not what a DFE and its clocks take.
:func:`~linkelf.system.receiver_power.decision_power` counts the whole lane around them: a summer in each of the four slices, the data and
edge comparators, their latches, four interpolators and the buffers at their inputs, a level converter a phase, the eight clock trees,
the recovery's logic and the bias circuits, each from its own circuit (:mod:`~linkelf.core.signal.analog.decision_circuit`) or a stated
count. At the solved tap it is 40 mW, 0.75 pJ/bit, the level converters 39 %, the clock trees 14 % and the summers 14 % of it. The jitter
a converter may add matters most: at 0.005, 0.003 and 0.002 UI RMS the lane takes 0.53, 0.75 and 1.18 pJ/bit. With several assumptions
moved together it runs from 0.48 to 1.43, both with a decision in 0.75 UI, which costs the slicer's Q 0.2 dB on 2.5D and 0.4 dB on 3D against half a UI. It
is an estimate at the stated assumptions, and a low one: each part just meets its figure, at one corner, with no layout parasitics. On a
published 65 nm receiver of 40 Gb/s the same count gives 74 mW for the parts that measured 151. The clock's source and its distribution,
duty-cycle and quadrature correction, the demultiplexer, the adaptation, the offsets' trimming and the regulators are outside it.

A direct first tap's comparator needs about 0.65 UI on these devices, within the load its summer is sized for, and is marginal there: with
half the input, or a heavier output, no comparator makes it. The design's ``rx_dfe_feedback_delay_ui`` is that 0.65 UI, with the
feedback 88 % settled at the sample; half a UI would leave it 95 % settled. That count takes 4 fF at each of the comparator's outputs, the
gate of the tap's pair, about 1.2 fF at the tap's full range, within it; at 4.2 fF none decides in 0.65 UI.

What the 0.65 UI costs depends on the equalizers. With the CTLE and the DFE the slicer's Q falls by 0.06 dB on 2.5D and 0.12 dB on 3D, the
tap DAC's rounding apart. With the Rx FFE on as well the clock locks about a quarter of a UI after the pulse's peak, where the tap has more
to cancel (up to 0.64 in one solve on 2.5D, which ``rx_dfe_tap_full_scale``, 0.7, holds), and a direct tap's feedback, half a UI or more
after its decision, leaves the decision before last on the edges the clock recovery reads. Counted with the live loop, the taps solved
again where it settles, the equalizers on and the receive ones as their circuits, the target is met down to these received powers below the design's:

.. list-table::
   :header-rows: 1

   * - first tap
     - 2.5D (dB)
     - 3D (dB)
   * - direct, 0.5 UI
     - 5.2
     - 8.3
   * - direct, 0.65 UI
     - does not settle
     - 8.3
   * - loop-unrolled
     - 5.4
     - 8.2

On 2.5D at 0.65 UI the clock and the tap move each other: the later the clock, the larger the tap, and the later the clock again, until it
slips. A loop-unrolled first tap (``rx_dfe_unrolled=True``) waits for no feedback and leaves the edges as they are, for about the same
power: **with the Rx FFE on, take it on 2.5D.** The build warns where a direct tap is asked there. The locked clock mode takes its loop from the S-curve's slope at the lock, which says little
where a large direct tap flattens the curve: run such a link live.

The system level's noises, 0.89 mV for the FFE and 0.9 mV for the DFE, are what these circuits give at the solved taps.
The solve below does not see a circuit's own noise or compression, as it does not see the DFE's stated noise. ``tx_ffe_model="circuit"``
is refused: the package's circuits of an FFE driver drive a terminated 50 ohm line, and this driver a ring's junction.

Where any of them is on, the taps come from one solve on each block's own basis, at the CTLE setting and at the
loop's lock: the receiver's FFE and DFE by the minimum mean-square error with the link's noise and its correlation
from two noise-only runs, and the driver's post-tap by a search over 0 to -0.5 with that receiver solved at each value, post 0
included; the search reports each value's slicer signal-to-noise and its swing's cost, its pick, and the zero-forcing rule's
post-tap beside it.

**The CTLE's overload.** At each design point a short run reads the peak at the CTLE's input against the lowest of its input 1 dB
points at DC, a quarter and half the rate (from its circuit, or the source-degenerated circuit at its stage's settings); past it,
the run warns (:class:`~linkelf.blocks.CtleOverloadWarning`) and records the check (``ctle_overload``). ``ctle_topology`` builds
the CTLE as that circuit.

**The neighbours.** The group's other three lanes run as aggressors, each its own laser, transmitter and ring, through the same
losses and plant to the victim's drop ring at its offset, and land on the same photodiode as current with the shot noise of their
own photocurrent. On the transmit bus the victim's light passes their three rings before its own: each a
through-port 400 or 800 GHz off its resonance, driven by that neighbour's own symbols (a side chain that carries them), so the imprint it leaves on the victim's light and its own leaked light carry one sequence. Their mean transmission, 0.049 dB,
comes off the bus's flat 0.5 dB, so the mean power at TP2 is counted once; the imprints are 0.0001, 0.0020 and 0.0004 dB, some
66 dB below the OMA. ``build_link(profile, bus_rings=False)`` and ``neighbour_shot_noise=False`` build the link
before those decisions.

**The reflections**. The plant's reflections are pairs of points that send a delayed copy of the light after it: the
transmitter's and the receiver's reflectance at the OCI's -19 dB at the fiber's two ends, and two connections of -35 dB at 80 m and
330 m (assumptions: the OCI gives no connector's reflectance), each copy taking the plant's loss between its points twice. The main
pair's round trip, 4.9 us, is fifteen of the laser's coherence times, so its copy beats with the light as an intensity noise of
2 R1 R2 P_s P_d, a Lorentzian two linewidths wide, most of it below the TIA's offset loop's corner. With them the OCI's 0.2 dB
multipath penalty is no loss: the multipath is counted once, as the copies. Inside each module the edge coupler and the pigtail's
connector (-22 dB each, an assumption whose powers add to the OCI's -19 dB) are a pair 0.5 m apart, coherent: a beat of the light
with itself 260 UI earlier, within +-2 sqrt(R1 R2) of the power, its size set by the pair's phase; the corner ``"mpi_worst_phase"``
puts both modules' pairs at the phase that closes the eye the most. The run's first round trip holds no copy, so every count starts
after it. The external laser's own feedback stays in its RIN, which the OCI gives measured at the laser's -26 dB return-loss
tolerance (not the 21.4 dB of the module transmitter's RIN test).
``build_link(profile, reflections=False)`` builds the link before the decision.

The corners are the heater lock's residual 10 pm red (``"lock_red"``) or blue (``"lock_blue"``) of its set point, the hotter
self-heating coefficient (``"hot_k"``, 160 pm/mW; it acts only with ``thermal=True``, since a held ring sits at its heater's
balance whatever its coefficient), and the modules' reflections at their worst phase, pi
(``"mpi_worst_phase"``). The variants: an under-coupled ring, a 37 ohm driver, a drop ring of 40 or 100 GHz, a one-tap DFE, the
loss shift q 0.04, two drifts of the receiver's clock, and the neighbours 3 dB above the victim at TP3 (``"unequal_lanes"``: the
OCI lets two lanes' received OMA differ by up to 3 dB; the profile's ``aggressor_offset_db``, 0 by default).

The transmitter's TDEC
----------------------

``build_link(profile, part="transmitter")`` builds the transmitter alone, to TP2, on the profile's TDEC grid of 64 samples per UI. The
OCI's reference receiver is an O/E converter and a fourth-order Bessel-Thomson response at 26.5625 GHz; TDEC is IEEE 802.3's method
at the OCI's settings (:func:`~linkelf.core.analysis.optical.tdec.tdec` with :func:`~linkelf.profiles.tdec.tdec_method`), on SSPR,
the OCI's pattern, with PRBS13 beside it, each read on the clock recovered from its capture by 95.8.5.1's first-order loop at
10 MHz (``clock_recovery=True``, the default, as the measurement reads it; ``False`` reads it on the transmitter's own clock).
The recovered clock follows the capture's slow timing wander, which the transmitter's own clock leaves in the eye.

:func:`~linkelf.system.tdec.run_tdec` runs the whole test, TDEC and every transmitter row of the OCI's that a capture gives, and
judges each: ``run_tdec(tx, "OCI-1.0-200G-NRZ", rin_links=rin_test_links(tx, profile))``, where
:func:`~linkelf.system.tdec.rin_test_links` gives it the transmitter with the RIN test's reflector. Each entry of its ``checks``
holds a quantity, its value, its limit and whether it is met. The run takes some four minutes, so no example runs it.

**RIN_OMA** is read on PRBS13's long runs over 32 periods, in histogram windows 1 UI wide placed where each level's slope across
them is least (P802.3dj D3.3 180.9.13's rule, :func:`~linkelf.core.analysis.optical.signal_checks.rin_xoma_windows`), with its
standard error from the periods' spread. Two of the laser's noises
reach it through the ring. Its RIN rides on the light the ring passes, and where the noise's frequency nears the ring's half-width
the two sidebands' transmissions turn apart, so the ring passes less of it than the static levels would. Its frequency noise (a
linewidth of 1 MHz is white frequency noise of 3.2e5 Hz²/Hz) moves the light along the ring's slope and becomes intensity noise,
about as much as the RIN itself. At the design's levels the closed form through the ring's field response gives -139.4 dB/Hz from
the RIN and -140.2 dB/Hz from the frequency noise, -136.6 dB/Hz together, which the time domain reads to within its standard
error; the static form, the RIN alone at the two levels, gives -137.3 dB/Hz. Either way the row's -138 dB/Hz is not met with the
laser source at its own limits. The OCI measures the row with 21.4 dB of return loss: the transmitter at TP2 is read
again with a reflector of that return loss 2 m past it (an assumption), a coherent pair with the transmitter's own -19 dB, at eight
phases of the pair, the worst the row's figure, the figure with no reflector beside it.

The link end to end
-------------------

The example builds the link from its profile:

.. literalinclude:: ../examples/optics/plot_mrm_cpo_nrz.py
   :language: python
   :start-at: profile = mrm_cpo_nrz_profile()
   :end-at: link = build_link(profile)

Its counts are :func:`~linkelf.system.link_analysis.optical_sensitivity` on the configured link,
``optical_sensitivity(configure(link, profile))``: the receiver's search, the design point counted and the sensitivity counted, the
count in its values' ``statement`` and the sensitivity in ``sensitivity["rx_oma_at_target_dbm"]``. The receiver's search counts
every CTLE setting within the peaking limit at one stressed point, the plant's loss raised until the setting nearest -3 dB of DC
gain counts the target, and keeps the one with the fewest errors; then the loop's lock and its detector's gain come from the time
domain's S-curve. A run of the search and the counts takes some minutes, so the example does not run it.

**The clock.** There are two clock modes:

- Live, the loop runs.
- Stated (the pluggables' mode), the sampler sits at the live run's lock, with the live run's measured phase RMS as its random
  jitter. Its count waits for the reflections to settle, as the live count does.

The design's counts run the receiver's clock at the transmitter's rate. A locked second-order loop holds a drift with no static
phase error, so the counts stand for a loop that has acquired the frequency.

The loop's integral starts at 0, so a step of drift near the loop's slew bound (an upper estimate of its lock-in range) slips
cycles before the loop locks. The loop's coefficients are set to the detector's gain at the design's lock, so the bound falls as
that gain rises: 106 ppm for the 4 MHz loop on 2.5D, where the gain is 4.5 per UI, and 60 ppm on 3D, where it is 10.4.

A count at a lowered power, the sensitivity's trials among them, lets the loop pull in at the design power. Every lane's plant
attenuator then steps the power down within the run, and the slicer's levels step with it at the same UI
(``DecisionFeedback``'s ``levels_step_ui``). The count
starts after the step, the reflections' round trip, the AC coupling's settling and 20,000 UI, and the loop's settling at a quarter
of its detector's gain. The step comes after the pull-in: with a drift at 120,000 UI at least, and
20,000 UI after the lock a run at the design power showed. A count whose loop locked only at or after the step is refused.
The loop keeps the design's coefficients throughout. The sampler's offset wraps modulo one UI, as a phase rotator's does,
so a loop that runs away slips whole cycles, each counted in its loop report and warned of.

The variants ``drift_50_ppm`` and ``drift_100_ppm_8_mhz`` run a drift, counted after the pull-in, at the design point and at the
nominal sensitivity's power. Counts are errors in bits on PRBS31 (the record beside it), with the
design's default receiver (the CTLE and a one-tap DFE at its system level). Each count at the sensitivity's power steps at
120,000 UI, after the lock:

.. list-table::
   :header-rows: 1

   * - crossing
     - clock
     - loop's slew bound (ppm)
     - at the design point
     - at the sensitivity's power
     - detector's gain there, of the design's
     - loop bandwidth there (MHz)
   * - 2.5D
     - no drift, 4 MHz
     - 106
     - 5 in 2.0M
     - 150 in 624,993
     - 0.78
     - 3.31
   * - 2.5D
     - 50 ppm, 4 MHz
     - 106
     - 4 in 2.0M; no slip, lock at 18,560 UI
     - 152 in 624,993; no slip, lock at 18,576 UI
     - 0.78
     - 3.31
   * - 2.5D
     - 100 ppm, 8 MHz
     - 211
     - 3 in 2.0M; no slip, lock at 11,536 UI
     - 147 in 624,993; no slip, lock at 11,536 UI
     - 0.78
     - 6.67
   * - 3D
     - no drift, 4 MHz
     - 60
     - 0 in 2.0M
     - 149 in 624,993
     - 0.35
     - 1.85
   * - 3D
     - 50 ppm, 4 MHz
     - 60
     - 0 in 2.0M; 1 slip, lock at 76,368 UI
     - 156 in 624,993; 1 slip, lock at 75,936 UI
     - 0.35
     - 1.85
   * - 3D
     - 100 ppm, 8 MHz
     - 120
     - 0 in 2.0M; 2 slips, lock at 41,664 UI
     - 156 in 624,993; 2 slips, lock at 41,728 UI
     - 0.35
     - 3.71

What the runs show:

- On 2.5D both drifts pull in with no slip.
- On 3D both drifts are past 0.8 of their bound and slip during the pull-in at the design power, then lock, by 76,400 UI at
  most, 43,600 UI before the step.
- Every count after the pull-in matches the same point with no drift, within its interval.
- A slip during acquisition does not move the bit alignment: the sampler reads UI k within UI k as its offset wraps, so each
  decision stays paired with its own symbol, and a slip costs only the errors of the instants near the crossing. It does not
  stand for a slip in service.
- The bang-bang detector's gain falls with the eye's noise at the lowered power, and the loop's bandwidth with it, most on 3D,
  whose sensitivity lies 6.4 dB below the design power.

The stressed receiver test
--------------------------

The OCI's receiver rows include a stressed receiver sensitivity. The test is the OCI's own: the receiver must meet 2.4e-4 on PRBS31
with a stressed signal at TP3 of at most -6.2 dBm OMA (Table 2-3) and a stressed eye closure (SEC) of 3.4 dB, while each neighbour
runs at -3.2 dBm OMA, 3 dB above (Table 2-4). The OCI gives the SEC and the powers but not how the signal is made, so the test
follows the steps of IEEE 802.3's NRZ stressed receiver test (95.8.8.2) with the OCI's numbers. Everything the test reads, the
numbers and where each comes from, is in the library's test profile ``"OCI-1.0-200G-NRZ"``
(:func:`~linkelf.profiles.stressed_rx.stressed_rx_profile`), which names the OCI's TDEC profile for the values it shares with it.
:func:`~linkelf.system.stressed_rx.calibrate_nrz_stressed_signal` makes the signal and
:func:`~linkelf.system.stressed_rx.run_stressed_receiver` runs a receiver on it; no part of either belongs to this design:

- the extinction ratio at the OCI's least, 3.5 dB;
- a fourth-order Bessel-Thomson low-pass filter that closes the eye by 2.5 dB with nothing else on: the least 95.8.8.2 asks of the
  filter and the E/O converter;
- with the sinusoidal jitter chosen, the sinusoid on at the mask's amplitude (0.05 UI at a frequency from 50 MHz up) while the
  closure is calibrated, so that the noise fills only what the filter and the jitter leave;
- then Gaussian noise, flat to f_b, until the mean SEC over four seeds of the noise is 3.4 dB, within 0.02 dB (one seed's SEC
  spreads about 0.05 dB). The total is met, not exceeded: the OCI's closure is the total in every run.

SEC is TDEC's measurement on the signal at TP3 through the OCI's reference receiver (26.5625 GHz), on SSPR. The OCI names no
sinusoidal jitter, so the OCI's own test, the default, has none. The sinusoidal jitter is a choice of the run, IEEE's and marked as
such: ``jitter="802.3-2022-95"`` takes Table 95-11's mask with a 10 MHz clock recovery, and the alternative
``"802.3-2022-121"`` Table 121-12's mask with the 4 MHz clock recovery of Clause 121. A mask goes with the clock recovery of its own
clause as a named pair; a mask with the other's clock recovery is refused. With jitter, the verdict is pass or fail at the mask's
amplitude at each frequency; the largest amplitude tolerated is reported beside it as information. The signal's J2 and J4 are
measured and reported (with 0.05 UI at 50 MHz: 0.299 and 0.473 UI; with none: 0.292 and 0.473 UI), beside the 0.39 and 0.53 UI
that 100GBASE-SR4 asks of its own stress; the OCI sets no target on either.

What IEEE 802.3's NRZ stressed receiver test (95.8.8) has and this test does not use:

- the sinusoidal amplitude interferers and the limiting amplifier: 95.8.8.2 allows another set-up that makes an equivalent stress,
  and the filter, the sinusoid and the noise make it here;
- a final low-pass filter after the noise and an eye mask on the signal: the noise is flat to f_b;
- the closure's reading at 0.75 of the rate (39.84 GHz scaled to this rate): the closure is read through the OCI's reference
  receiver, the only one the OCI gives, and the other would ask a harsher signal for the same 3.4 dB;
- targets on J2 and J4: the OCI sets none;
- the device's own transmitters: the neighbours are the design's own transmitters at the aggressor OMA; the victim's own transmit
  lanes do not run during the count.

The design's part is thin, in :mod:`linkelf.system._designs.mrm_cpo_nrz`:

- ``srs_signal(profile)`` makes the stressed signal on the design's time grid and wavelength.
- ``mrm_cpo_nrz_srs_link(profile, signal)`` builds the test. The stressed signal takes the victim's lane up to TP3, the
  neighbours' own transmitters are raised to the aggressor OMA, and the design's receiver runs from TP3 on, its equalizer solved
  on the stressed signal. ``stressed_receiver_test`` counts it through the library's run.
- ``stressed_sensitivity`` finds the victim's OMA at 2.4e-4 the way the sensitivity is found, with a count on each side of the
  target whose interval lies wholly beyond it (bracketed). The clock recovery acquires at the limit, then the victim's power steps
  down within the run. Its loop is the design's (the detector gain of the design point's S-curve); the stressed eye's own gain is
  measured and reported beside. Its verdict comes from counts at the limit, doubled from 2.0M bits until the interval lies wholly
  below the target ("met") or wholly above ("not met"), or reads "inconclusive at this length" at 8.0M bits.

The jitter tolerance of the same link, :func:`~linkelf.system.link_analysis.link_jitter_tolerance`, takes the mask by the profile's
name. A sampler that wraps its offset into one UI cannot show more than about 1 UI peak to peak of a sinusoid its loop follows, so the
sweep lets the sampler follow instead. On the design at the mask's amplitude, in 625k bits, all frequencies pass at 2.4e-4: with no
jitter 3.2e-6; 1 MHz (0.5 UI) 9.6e-6; 10 MHz (0.05 UI) 4.8e-6; 100 kHz (5 UI) 6.3e-7. The largest amplitude tolerated is 0.595 UI at
1 MHz and 0.436 UI at 10 MHz.

The receiver is the CTLE and a one-tap DFE at its system level (the rows ``dfe_taps`` 1 and ``rx_dfe_model`` ``"system"``; the
profile's defaults are still the slicer alone).

The stressed signal reached a mean SEC of 3.41 dB over its four seeds (3.38 to 3.44 dB each), 2.49 dB of it from the filter at
21.7 GHz, at an extinction ratio of 3.50 dB. The noise's RMS is 0.132 of the drive (the levels are plus and minus the drive). On
three other seeds of the noise its SEC reads 3.37 to 3.42 dB. Every neighbour sits 3.01 dB above the design's own TP3 OMA: its
plant attenuator is at 0 dB and its laser 0.51 dB higher. The stressed sensitivity is judged against the limit, beside the
unstressed sensitivity, at the same CTLE setting:

.. list-table::
   :header-rows: 1

   * - crossing
     - stressed sensitivity (dBm OMA)
     - its interval
     - counts at -6.2 dBm
     - verdict
     - unstressed sensitivity (dBm OMA)
     - stress penalty (dB)
   * - 2.5D interposer
     - -6.11 (-6.11)
     - -6.45 to -5.92, bracketed
     - 484 errors in 2.0M bits, 912 in 4.0M, 1,809 in 8.0M: BER 2.26e-4 (99 %: 2.12e-4 to 2.41e-4)
     - inconclusive at this length (was: fails by 0.09 dB)
     - -7.46
     - 1.35
   * - 3D hybrid bond
     - -10.28 (-10.35)
     - -10.54 to -9.59, bracketed
     - 4 errors in 2.0M bits, 2e-6
     - met, by 4.08 dB (3.39 to 4.34)
     - -12.58
     - 2.30

The loop is the design's in both. The stressed eye's own detector gain is lower: 3.44 against 4.52 on 2.5D (0.76 of it, so the
4 MHz loop runs at 3.24 MHz) and 5.01 against 10.43 on 3D (0.48, 2.29 MHz). The loop is tuned to that gain, which raised its
coefficients by 1.31 and 2.08 times. Keeping the design's loop moves the stressed sensitivity by 0.001 dB on 2.5D and 0.07 dB on 3D.

The 2.5D receiver sits at the limit. Its count there, lengthened to 8.0M bits, reads below 2.4e-4, but its interval still holds
the target, so the verdict is inconclusive at that length. Its unstressed row fails: -7.46 dBm against that row's limit of
-7.78 dBm (the larger of -8.2 dBm and TDEC less 9.6 dB, TDEC 1.82 dB). Counted at that limit, 1,081 errors in 2.0M bits, BER
5.4e-4, wholly above the target: not met. The 3D receiver's unstressed row is met: 0 errors in 2.0M bits at -8.2 dBm.

The variant ``unequal_lanes`` puts every neighbour 3 dB above the victim with no stress. It moves the unstressed sensitivity by
0.002 dB on 2.5D (-7.45 dBm) and by 0.03 dB on 3D (-12.55 dBm, against -12.58).

The equalizer study
-------------------

What each mixed-signal equalizer is worth on this link, under each crossing (a study: the design's defaults do not move). Every point
runs the design's own search and counts as above, with the clock recovery in its locked mode (``cdr_mode="locked"``: the 4 MHz
loop's tracking through its transfer, its lock read from the S-curve, no frequency offset) and the taps solved again at its lock.
Where the search's best setting shares its plateau with others (counts within the count's own spread), the plateau
is counted again on fresh symbols and noise, every setting on the same draws, and a setting stays beside the best until a paired
test on the symbols one of the two gets wrong separates them (at 99 %, at most three rounds); what is not separated is reported as
a tie, the pick the fewest errors over the rounds.

The transmitters at TP2 (the Tx FFE off) and the receiver row's limit each reads, max(-8.2, TDEC - 9.6) dBm of OMA at TP3:

.. T:tp2

.. list-table::
   :header-rows: 1

   * - transmitter at TP2
     - TDEC, SSPR (dB)
     - TDEC, PRBS13 (dB)
     - OMA (dBm)
     - extinction ratio (dB)
     - RIN_OMA (dB/Hz)
     - receiver limit at TP3 (dBm OMA)
     - OCI rows failed
   * - 2.5D interposer
     - 1.82
     - 1.82
     - -3.69
     - 4.34
     - -135.1
     - -7.78
     - RIN_OMA
   * - 3D hybrid bond
     - 0.71
     - 0.76
     - -3.70
     - 4.35
     - -135.1
     - -8.20
     - RIN_OMA
   * - 2.5D, the clamp at 20 fF
     - 1.50
     - 1.50
     - -3.69
     - 4.34
     - -135.1
     - -8.10
     - RIN_OMA

.. /T:tp2

The receiver's equalizers under each crossing, each on top of the CTLE and at its system level, and the three at their ideal level
as a reference (sensitivity at the target, the power margin with its 99 % interval, the received OMA at the design point -6.21 dBm
under both crossings):

.. T:core compact

.. list-table::
   :header-rows: 1

   * - configuration
     - 2.5D: sensitivity (dBm OMA)
     - 2.5D: power margin (dB, 99 %)
     - 2.5D: OCI row met
     - 3D: sensitivity (dBm OMA)
     - 3D: power margin (dB, 99 %)
     - 3D: OCI row met
   * - CTLE only
     - -6.99
     - 0.78 (0.75 to 0.91)
     - no
     - -12.16
     - 5.95 (5.91 to 6.09)
     - yes
   * - \+ DFE (1 tap)
     - -7.47
     - 1.26 (1.18 to 1.33)
     - no
     - -12.54
     - 6.33 (6.24 to 6.41)
     - yes
   * - \+ Tx FFE (2 taps)
     - -6.97
     - 0.76 (0.70 to 0.86)
     - no
     - -12.04
     - 5.83 (5.73 to 5.91)
     - yes
   * - \+ Rx FFE (3 taps)
     - -7.73
     - 1.52 (1.41 to 1.56)
     - no
     - -12.88
     - 6.67 (6.59 to 6.76)
     - yes
   * - all three
     - -7.98
     - 1.77 (1.65 to 1.86)
     - yes
     - -13.05
     - 6.84 (6.77 to 6.94)
     - yes
   * - all three, ideal
     - -7.48
     - 1.27 (1.19 to 1.39)
     - no
     - -12.71
     - 6.50 (6.41 to 6.57)
     - yes

.. /T:core compact

- **The crossing decides the link.** 2.5D costs 5.1 to 5.2 dB of sensitivity against 3D for every equalizer set: its receive node
  holds 179.5 fF against 41.1 fF, so the TIA rebuilt for the same response is noisier at its input (9.32 against 2.62 uA RMS). The
  2.5D transmit crossing also slows the ring's drive, so TDEC is 1.82 against 0.71 dB and the 2.5D limit 0.42 dB easier. Under 3D
  every set meets the row; under 2.5D only the three together, by 0.20 dB.
- **The Rx FFE is worth the most, the Tx FFE nothing.** Over the CTLE alone (2.5D, 3D): the 3-tap Rx FFE 0.74 and 0.72 dB, the
  1-tap DFE 0.48 and 0.38 dB, all three 0.99 and 0.89 dB. The Tx FFE's joint search picks a post-tap of -0.05 alone, whose 0.45 dB of
  swing the noise at the receiver does not follow, and none with the receiver's equalizers beside it; the count does not separate
  it from the CTLE alone.
- **The CTLE stays flat.** Every point with an Rx equalizer picks the flat setting; the CTLE alone picks -1 or -2 dB of g_DC,
  tied. On this noise-limited link peaking lifts the noise as much as it opens the eye.
- **The ideal level counts worse than the system level** (0.50 dB under 2.5D, 0.34 dB under 3D): its FIR and feedback have no
  bandwidth, so they pass noise the system level's delay cells and summer filter, and the two lock at different phases.

The receiver's front end on 2.5D, all three equalizers on (``tia_bandwidth_hz``, ``tia_build`` and ``eic_esd_c_f``; the 20 fF
clamp is the electronic die's on both its pads, so that point is judged against its own transmitter):

.. T:front end compact

.. list-table::
   :header-rows: 1

   * - front end (all three equalizers)
     - node (fF)
     - -3 dB with the crossing (GHz)
     - input noise (uA RMS)
     - slicer SNR (dB)
     - sensitivity (dBm OMA)
     - power margin (dB, 99 %)
     - OCI row met
   * - TIA rebuilt at 25 GHz
     - 179.5
     - 32.8
     - 8.11
     - 13.1
     - -6.64
     - 0.43 (0.22 to 0.57)
     - no
   * - TIA rebuilt at 30 GHz
     - 179.5
     - 45.1
     - 8.75
     - 13.6
     - -7.34
     - 1.13 (1.12 to 1.38)
     - no
   * - TIA rebuilt at 35 GHz (the design's response)
     - 179.5
     - 73.9
     - 9.32
     - 13.8
     - -7.98
     - 1.77 (1.65 to 1.86)
     - yes
   * - TIA rebuilt at 40 GHz
     - 179.5
     - 77.4
     - 9.84
     - 13.9
     - -8.40
     - 2.19 (2.10 to 2.28)
     - yes
   * - the design's TIA (built for 25 fF)
     - 179.5
     - 10.4
     - 3.01
     - 15.1
     - -8.43
     - 2.22 (2.16 to 2.34)
     - yes
   * - ESD clamp 20 fF (co-designed), TIA rebuilt at 35 GHz
     - 159.5
     - 52.9
     - 8.21
     - 15.0
     - -8.54
     - 2.33 (2.23 to 2.45)
     - yes
   * - 3D (for comparison)
     - 41.1
     - 35.1
     - 2.62
     - 22.1
     - -13.05
     - 6.84 (6.77 to 6.94)
     - yes

.. /T:front end compact

The front end closes more than the equalizers: a wider rebuilt TIA leaves less ISI for the 3 + 1 taps although its integrated
noise rises, the design's TIA as designed is narrow and quiet and the equalizers take its ISI, and a co-designed 20 fF clamp lowers
the node and the noise. The TIA rebuilt at 40 GHz, the design's TIA and the 20 fF clamp meet the row by 0.62, 0.66 and 0.44 dB. Without the neighbours the sensitivity is -7.92 dBm,
inside the intervals; without the reflections the link carries their 0.2 dB multipath allowance as a loss and reads
-7.72 dBm, its interval wide; the CTLE at its circuit level (``ctle_topology="source_degenerated"``) gives -7.97 dBm.

A probe beside the study (the record's ``probes``) reads the S-curve again on the taps solved at each lock and solves again there.
Under 3D, with the Rx FFE alone, and with the design's TIA, the lock settles within four rounds and the sensitivity holds. On the
2.5D front end rebuilt at 35 GHz with all three on, the lock walks away from the pulse's peak (0.19, 0.26, 0.32 and 0.37 UI) and the
count reads -6.07 dBm. The study's figures are those of a receiver whose taps are solved at its first lock and then held; a receiver
that adapts its taps with its loop needs its phase held.

Where the optical models come from
----------------------------------

The source of every value is in the profile, beside it. In short:

.. list-table::
   :header-rows: 1
   :widths: 20 42 38

   * - Model
     - Published source
     - Fitted or assumed
   * - Micro-ring modulator
     - Huang et al. (2026), a lateral-junction ring: its radius, its shift with the voltage, its self-heating (simulated there) and its heater
     - assumed: the loaded and intrinsic Q, the first inside the measured 2,500 to 5,500, the built-in voltage and the thermal time constant
   * - Laser
     - the OCI specification, v1.0: its RIN and its linewidth at most
     - assumed: its power, 17 dBm, and where its RIN falls
   * - Fiber and reflections
     - the OCI specification, v1.0: the length, the plant's loss and the modules' reflectances
     - assumed: the plant's connections and the zero-dispersion wavelength
   * - Drop ring
     - a lightly doped ring's measured intrinsic Q of 39,000, for scale
     - assumed: its linewidth, the modulator ring's
   * - Germanium photodiode
     - H. Chen et al., Opt. Express 24(5), 2016, for the co-designed front end: its size, capacitance, resistance, bandwidth and dark current
     - assumed: its quantum efficiency, 0.90, and its contacts' capacitance; at the system level, its 56 GHz

What it leaves out
------------------

The heater lock's dynamics (a static set point, its residual the corners); the transmit bus's passive parts other than the neighbour
rings, and the neighbours' own light through the other rings (taken as its loss);
light reflected back through the ring and forward again, the neighbours' own reflections, the reflections on the laser's path to the
ring, copies of copies; two-photon and free-carrier absorption in the ring;
backscatter; the module's host side, a separate retimed link.
