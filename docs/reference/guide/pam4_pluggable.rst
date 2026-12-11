Run the 100G PAM4 pluggable
===========================

The 100G PAM4 pluggable is a reference design of a module at 100 Gb/s per lane: PAM4 at 53.125 GBd in the O band, a 100GBASE-FR1-class
link. The host's SerDes drives the module through its DAC, package, board and connector; the module's linear driver drives an EML
through a bond wire and a short package; 2 km of single-mode fiber; the module's photodiode and TIA drive the host's receiver back
through the same kind of channel, into AC coupling, a CTLE, a sampler on a jittered clock, an ADC, a receiver FFE and a slicer.
Two setups judge it: the transmitter by TDECQ through the 100GBASE-DR reference receiver, and the link
end to end in either engine by its bit error ratio against the target of 2.4e-4, its received OMA, its receiver's sensitivity and its
power margin ("The figures" below). The example
(:ref:`sphx_glr_auto_examples_optics_plot_pam4_pluggable.py`) runs both.

.. raw:: html

   <pre class="mermaid">
   flowchart LR
     subgraph HTX["host SerDes, transmit"]
       TX["tx&lt;br/&gt;level table, Tx FFE,&lt;br/&gt;DAC 6 bits, jitter"]
     end
     subgraph M["module"]
       DRV["driver"] --> EML["EML"]
       PD["photodiode"] --> TIA["TIA&lt;br/&gt;30 pA/rtHz"]
     end
     subgraph HRX["host SerDes, receive"]
       AC["AC coupling"] --> CTLE["CTLE"] --> S["sampler&lt;br/&gt;clock jitter"] --> ADC["ADC&lt;br/&gt;5 bits"] --> FFE["Rx FFE&lt;br/&gt;3 + 10 taps"] --> SL["slicer"]
     end
     TX -->|"host channel"| DRV
     EML -->|"2 km fiber"| PD
     TIA -->|"host channel"| AC
     EML -.->|"TDECQ: 100GBASE-DR&lt;br/&gt;reference receiver"| REF["TDECQ"]
   </pre>

The figures
-----------

The pluggable reports the figures optical engineers read first, all simulated from the block models:

- **the bit error ratio** at the design point, against the target of 2.4e-4, the bit error ratio IEEE 802.3 sets for 100GBASE-FR1
  (``values["ber"]``; in the time domain the count with its two-sided 99 % interval);
- **the received power** at the photodiode, from the launch and the losses (``values["power"]``): the launch's static levels, the level
  table through the driver's compression and the EML's curve with its insertion loss and its laser's power, less the fiber's
  attenuation times its length and any optical attenuator on the path; the received OMA (outer: the highest level less the lowest,
  ``rx_oma_dbm``) and the average received power (``rx_avg_dbm``);
- **the receiver's sensitivity** and **the power margin** (``values["sensitivity"]``, from
  :func:`~linkelf.system.link_analysis.optical_sensitivity`): the extra optical loss before the photodiode at which the statistical engine's bit
  error ratio is the target is the power margin (``power_margin_db``), and the received OMA and average power there are the
  sensitivity (``rx_oma_at_target_dbm``, ``rx_power_at_target_dbm``); the keys are the optical NRZ link's;
- **TDECQ**, the transmitter's own test (:func:`~linkelf.system.tdecq.run_tdecq` on ``build_link(profile, part="transmitter")``).

The sensitivity is this link's own: its receiver behind its own transmitter and 2 km of fiber, with the light taken down before the
photodiode. It is not IEEE 802.3's receiver sensitivity, a limit on a compliant receiver measured with a test source of a stated
TECQ, nor its stressed receiver sensitivity, measured with a calibrated stressed signal; the record holds 100GBASE-FR1's figures beside
it. The extra loss is taken in the fiber's attenuation, raised by the loss over its length, as the records' sweeps raise it: one real
scalar on the optical field, as an attenuator in front of the photodiode is, so the fiber's dispersion and the laser's relative
noise stay as they are and the photodiode's shot noise follows the light (a gain beyond the fiber's own loss is taken in the laser's
power, the same scalar). At each trial the host's receiver is solved again at the design point's CTLE setting, its sampler's phase, its
ADC's full scale, its FFE's and DFE's taps and its DFE's levels, as a module's host receiver holds its ADC's swing to the signal it
gets and adapts its taps; held at the design point's, its slicer's levels would sit at the design point's swing and the eye would
close a few dB down. The trials are a secant on the Q factor against the received power on a linear scale, the optical NRZ link's,
to 1e-3 of the target's Q. Q would be proportional to the received power if the receiver's own noise set it; here the ADC's
quantization error and the link's distortion, which scale with the signal, hold Q up near the design point, so the first trials'
line reaches no positive power, the trials step 3 dB down until they pass the target, and the secant then closes on it. Each trial
is a pattern walk of the run's own model with its receiver's solve: on the full model about 264 seconds, five trials, 26 minutes
with the run's own walk; with the transmitter's jitter and the laser's noise off some three seconds, seven trials in 24 seconds.
The example does not run it.

Second, beside them, **the slicer margin (at 1e-4)** (``values["margin_db"]``, the statistical engine's main figure): the slicer
margin at the detector error ratio, each level's distance to its threshold over the distance its PDF's tail reaches at the pattern
walk's detector error ratio of 1e-4, the worst of the six sides, in dB. It is read by the method of IEEE 802.3 Annex 93A, by which
802.3 judges electrical channels, not an optical one. It is kept to compare receiver choices: far below the target, where error
ratios differ by the random pass's own spread, it is smooth, and the receiver's search ranks the CTLE's settings by it. Every margin
in dB on this page but the power margin is this one.

Its profile
-----------

:func:`~linkelf.profiles.pam4_pluggable.pam4_pluggable_profile` is a design profile in which every value carries its status and its
source (:data:`~linkelf.profiles.pam4_pluggable.DESIGN`): ``measured`` (a published measurement of that quantity), ``derived``
(computed from cited measurements by a fit or a formula), ``assumption`` (a modelling choice no measurement pins), ``standard`` (an
IEEE 802.3 value) or ``design`` (the reference design's own: the host's channel, the module's package and the receive side). The EML
and its driver come from the literature on 53 GBd O-band EMLs:

- the EML's static curve, a threshold-cubic absorption law T(V) = 10^(-3.6 ((-0.52 - V)_+)^3 / 10), fitted to the one published
  operating point of a measured O-band CWDM EML (IEEE 802.3df contribution johnson_3df_01a_221011): its inflection at -1.45 V, and
  5.8 dB of outer extinction with an RLM of 0.906 for four equal steps over 0.6 Vpp there;
- its chirp following the bias, the cubic through that device's twelve published level alphas (0, 0.43, 0.76 and 1.08 on the four
  levels at the bias; :doc:`the EML's page </blocks/eml>`), or the constant 0.6 at the bias;
- its lumped electrode, 50 ohm across 8 ohm and 100 fF, whose junction responds to 48 GHz as an uncooled chip measured at 85 C (90 fF
  for its 53 GHz at 5 C); +10 dBm into the EAM, 5.8 dB of insertion loss to TP2; -145 dB/Hz of RIN and a 2 MHz linewidth (assumed);
- a linear driver of 50 ohm, its response a fourth-order Bessel-Thomson at 45 GHz, and a tanh compression with 2 % THD at full swing,
  as linear EML drivers' data sheets give it (:doc:`the driver's page </blocks/tx_driver>`);
- the temperature corners: the bias an uncooled chip tracks (-2.35 V at 5 C, -1.05 V at 85 C), the curve stretched about it (1.92
  and 1.37), the junction's capacitance, and a 1.0 Vpp swing.

The module's package is a 2 mm line of 100 ohm differential: in LinkElf's pair model that is a matched 50 ohm single-ended line
between the driver's 50 ohm and the EML's 50 ohm termination. A line of 50 ohm differential here would be 25 ohm per leg, a
reflection of -1/3 at each end, and its ringing alone costs half a dB of TDECQ.

The module's TIA has an input-referred noise of 30 pA/rtHz, flat: the design's nominal, within the 20 to 40 pA/rtHz of typical TIAs
at this rate, with margin. The design's first version had set 12 pA/rtHz, with no source.

The host SerDes's own values:

- its transmitter's jitter, IEEE Std 802.3ck-2022's for a 100G-per-lane host transmitter (Tables 162-20, 163-11 and 120F-8): 0.01 UI
  RMS of random jitter and 0.02 UI of dual-Dirac jitter (``tx_jitter_rj_ui``, ``tx_jitter_dd_ui``). The first version had
  taken 0.025 UI RMS from an EML model;
- its transmitter's DAC, between the Tx FFE and the hold: 6 bits over the FFE's peak output (``host_dac_bits``);
- its receiver's ADC, between the sampler and the Rx FFE: 5 bits, its full scale the level at which the link's signal there clips
  with probability 1e-7 (``N_qb``, ``P_qc``). Both resolutions are the design's own: IEEE 802.3's tables at 100 Gb/s per lane
  carry no quantizer, and none gives a transmitter DAC's resolution. Each converter's bits are its effective number of bits under
  the uniform quantization error's convention, an error of RMS LSB / sqrt(12), with no other noise added: the time domain quantizes,
  and the statistical engine runs the DAC on its patterns and takes the ADC's error by its own distribution, uniform on plus or minus
  LSB / 2 per sample through the FFE's taps;
- its receiver's sampling clock, 0.01 UI RMS of random jitter (``rx_clock_rj_ui``); the TDECQ setup's reference
  receiver is IEEE 802.3's and keeps its own clock recovery.

The design's earlier versions keep their figures at the values they ran (12 pA/rtHz, 0.025 UI, no converters, no receiver clock
jitter); the figures below are those of the design as it stands.

.. literalinclude:: ../examples/optics/plot_pam4_pluggable.py
   :language: python
   :start-at: profile = pam4_pluggable_profile()
   :end-at: print("level table:"

The transmitter's settings
--------------------------

The profile's builder (:func:`~linkelf.system.build.build_link`) sets the transmitter from the link itself, by the design's rules,
and the built link carries what it set (the ``tx`` block's FFE taps and level table, the ``driver``'s gain):

- the host's Tx FFE, five taps c(-3) to c(1), zero-forced on the link's small-signal pulse at the driver's output, so that the host's
  channel is equalized there and the driver's and the optics' memory is left to the reference receiver; each tap is then clipped to
  IEEE Std 802.3ck-2022 Table 163-11's range;
- the driver's gain, which puts the junction's outer levels at +-0.3 V once the compression has bent them;
- the level table, solved through the static chain of the driver's compression and the EML's curve at its bias
  (:func:`~linkelf.core.signal.dsp.mapper.levels_from_curve` takes the chain), so that the light's four levels are equal.

The static figures, beside the literature's targets, are the builder's own calibration's: the curve alone gives 5.8 dB and an RLM of 0.906 with its inflection at -1.45 V; the junction responds to 48.1 GHz (40 GHz with the bond wire
and the package); equal drive through the 2 % compression and the curve gives an RLM of 0.83 (the literature's 0.76 to 0.83), and the
table makes it 1 (0.95 or more); the static launch is +2.0 dBm of outer OMA and +1.3 dBm of average power.

The transmitter by TDECQ
------------------------

``build_link(profile, part="transmitter")`` builds the transmitter alone, to the EML's light, on the profile's TDECQ grid, 32
samples per UI, and :func:`~linkelf.system.tdecq.run_tdecq` runs it against 100GBASE-DR (the TDECQ profile
``"802.3-2022-140-100GBASE-DR"``): SSPRQ through the compliance channel's corners and the reference receiver's
fourth-order Bessel-Thomson at 26.5625 GHz, a five-tap reference equalizer. At 16 samples per UI the measurement's windows, shifted by
0.05 UI, cannot move and TDECQ is overstated, as its run warns.

On the design TDECQ is 1.92 dB, inside the 1.2 to 2.0 dB that chips and modules measure back to back, with +1.9 dBm of outer OMA,
+1.2 dBm of average power and 5.9 dB of extinction. The TDECQ setup's transmitter is the host's own, so its DAC and its jitter are in
the measurement: with the transmitter (no DAC, 0.025 UI RMS of random jitter) TDECQ is 1.93 dB, the 6-bit DAC alone takes it
to 1.97 dB, IEEE 802.3ck's jitter alone (0.01 UI RMS and 0.02 UI dual-Dirac) to 1.88 dB, and both to the design's 1.92 dB; with 5,
7 and 8 bits the design reads 1.99, 1.91 and 1.88 dB. The receivers are not in it, so the TIA's noise, the ADC and the receiver's
clock move none of its digits. The record holds the calibration's variants, with its transmitter: RIN_xOMA -139.8 dB/Hz
behind the return loss (measured modules: -142.6 to -136.3); equal levels 2.23 dB, no transmitter jitter 1.82 dB, a module package
of 50 ohm differential 2.37 dB, the same run at 16 samples per UI 2.71 dB, and the hot corner 2.07 dB (measured: 1.4 to 2.5).

Two of the literature's targets that the transmitter misses, and its record says why:

- **The transition time** through the reference receiver's 26.5625 GHz filter (140.7.10's method, on the square wave) is 12.04 ps,
  0.04 ps above the 10 to 12 ps that eleven modules measured. It is the whole transmitter's edge: with the module's bond wire and
  package taken out it reads 11.92 ps, so the host's channel left after the Tx FFE sets most of it. The limit is 17 ps, and TDECQ,
  the binding test, lies in its band.
- **The cold corner's TDECQ** is 1.89 dB against the 2.4 to 2.7 dB an uncooled chip measured at 5 C (its extinction ratio, 4.98 dB, is
  the chip's). The corner model moves the bias, stretches the curve about it and sets the junction's capacitance, with the corner's
  1.0 Vpp and the design's own channel, Tx FFE and level table; what else moves a chip's TDECQ with the temperature (its laser's power,
  chirp and noise, its levels as its vendor tuned them) is not in it, so the model reads the cold corner about 0.5 dB better.

.. literalinclude:: ../examples/optics/plot_pam4_pluggable.py
   :language: python
   :start-at: tdecq = run_tdecq(
   :end-at: tdecq = run_tdecq(

The link end to end
-------------------

``build_link(profile)``, the link end to end (its ``part`` ``"link"``), adds the fiber, the photodiode (its shunt resistance and capacitance, a
bond wire), the TIA whose input-referred noise the profile declares, the host's channel back, AC coupling at 5 MHz, a CTLE of
Equation (93A-22) with 0 to 10.13 dB of peaking (g_DC 0 to -12 dB), a sampler on a clock with random jitter, an ADC, a symbol-spaced
receiver FFE and a slicer with a DFE. A CTLE's setting is named here by its peaking, the height of its
response's peak over DC (:attr:`Ctle.peaking_db <linkelf.blocks.analog.Ctle.peaking_db>`), with the standard's DC gain g_DC beside
it. The two differ: g_DC sets DC against the gain the zero and the first pole, both at f_b / 4, reach at high frequency, and the
second pole, at f_b, turns the response down near f_b / 2 before it gets there, so the peak lies 1.85 dB below that gain at g_DC
-11 dB: 9.15 dB of peaking (g_DC -11 dB; :doc:`the CTLE's page </blocks/ctle>`);
the profile names the TIA as a block its noise goes through (``noise_through``), so :func:`~linkelf.system.config.configure` places
the TIA's noise through its transimpedance. The builder places
the sampler on the link's small-signal pulse, taken with the transmitter quiet, and adds the transmitter's delay: with its jitter on,
the jittered hold delays the waveform by half a UI (:attr:`PamTransmitter.delay_samples
<linkelf.blocks.transmitter.PamTransmitter.delay_samples>`), and a sampler placed on the link with the jitter off would sample half a
UI early (:doc:`the transmitter's page </blocks/pam_transmitter>`).

The host's receiver
^^^^^^^^^^^^^^^^^^^

After the CTLE the link's pulse keeps a first pre-cursor of 0.1 to 0.17 of the cursor (0.15 at the design's setting), which no DFE reaches,
and a tail of small post-cursors, about 0.02 of the cursor each from four to twelve UI out. A host receiver at 100 Gb/s per lane is
ADC- and DSP-based: the design's is a CTLE, a 5-bit ADC, a receiver FFE of three pre-cursor and ten post-cursor taps, and a slicer
with a DFE of two taps (the profile's ``ffe_pre_tap_len``, ``ffe_post_tap_len`` and ``N_b``). The builder sets the
receiver from the link:

- the FFE and the DFE solved together by minimum mean-square error with unit gain on the cursor
  (:func:`~linkelf.core.signal.dsp.adapt.solve_taps`), for the link's small-signal pulse at the sampler and the noise there. The
  noise is what a linear receiver cannot take out: the random noise the link draws (two time-domain runs of the same symbols with
  their noise from independent seeds, their difference over the square root of 2: the TIA's noise and the photodiode's shot noise,
  and with them on the transmitter's jitter and the laser's RIN and phase noise); the link's distortion, what a noiseless run leaves
  after the linear pulse that best fits it (:func:`~linkelf.core.signal.dsp.adapt.linear_fit_pulse`), the curves bending each
  level's response and the DAC's steps with them; and, white at the FFE's input, the sampler's jitter at first order (its RMS
  squared times the noiseless run's mean square slope at the phase) and the ADC's quantization noise, LSB^2 / 12. The distortion
  is in the solve's noise because a linear equalizer cannot cancel it: with no converters and no clock jitter it was
  most of that noise, and leaving it out cost the sets with DFE taps 1.0 dB of slicer margin (at 1e-4) on average and 3.3 dB at
  worst; with the ADC's and
  the jitter's noise beside it, it now moves them by 0.03 dB on average and 0.17 dB at most (the record's study holds both);
- the sampler at the sample of the pulse, from half a UI before its peak to half a UI after it, whose solved taps leave the least
  error (:func:`~linkelf.core.signal.dsp.taps.mmse_error`): the criterion the taps minimize, with the noise, the distortion and the
  ISI beyond their reach in it;
- the ADC's full scale, at each phase tried, the level at which the link's signal there clips with probability 1e-7 on each side
  (:func:`~linkelf.core.analysis.clipping.adc_clip_level`), so that its LSB, and its noise, are those of that phase;
- the DFE's levels each level's mean at the FFE's output in a noiseless pass.

With no FFE taps, no converters and no receiver clock jitter the receiver is the to the bit: the sampler where a DFE reads the
pulse best and the DFE's taps the post-cursors there.

**The numbers of taps** come from a study (the record's ``study``): for every count of FFE pre-cursor taps 0 to 4, post-cursor taps
0, 1, 2, 3, 4, 6, 8, 10 and 12 and DFE taps 0 to 2, the statistical engine's slicer margin (at 1e-4) on the search's model at
each CTLE setting, the largest kept; and the rule: the smallest set beyond which more taps add under 0.1 dB of margin. At the design's values it gives
three pre-cursor taps, ten post-cursor taps and two DFE taps, 5.38 dB, where the receiver (no FFE, two DFE taps) reaches
1.37 dB: beside the FFE one DFE tap adds 0.12 dB and two 0.26 dB. The study, with no converters and no receiver clock jitter,
gave no DFE taps; the ADC's quantization noise, which every FFE tap carries and a DFE does not, makes the DFE pay (the record's ``architecture`` shows it below). The study, with the ADC's error taken as a Gaussian, gave the same set at
4.64 dB. At the design point on the full model the set reads 3.54 dB, and one more tap of any kind adds under 0.1 dB (a pre-cursor
tap 0.00 dB, two post-cursor taps 0.03 dB) while one fewer costs (a pre-cursor tap 0.05 dB, two post-cursor taps 0.08 dB, a DFE tap
0.04 dB); the record, the transmitter's jitter taken at first order beyond three symbols placed at the symbols, read 3.44 dB
and 0.52 dB for a pre-cursor tap fewer.

:func:`~linkelf.system.run.run_system` searches the host's receiver as the profile says, on the statistical engine's pattern path (the
EML's curve and the photodiode's square law are not linear): at each CTLE setting, the receiver solved as above and the bit error
ratio from a pattern walk, and its slicer margin (at 1e-4); the setting of the highest margin is kept, a tie going to the lower
ratio: far below the target the error ratios of near-equal settings differ by the random pass's own spread, while the
margins are smooth. Every margin here is read at the pattern walk's detector error ratio of 1e-4, the target's bit error ratio being 2.4e-4.
The search runs with the transmitter's jitter and the laser's RIN and phase noise off; at the
setting found the receiver is solved again for the link's own noise with them on, and the link is judged there. Every setting reads
below the target on the search's model, from 5.38 dB at 9.15 dB of peaking (g_DC -11 dB) to 3.77 dB with no peaking (g_DC 0 dB),
8.17 dB of peaking (g_DC -10 dB) within 0.001 dB of the first (their error ratios, 7.1e-17 and 3.3e-17, change places from one seed
of the random pass to another); the search picks 9.15 dB of peaking, and at the design point the settings the record reads beside it
read less (3.45 dB at 10.13 dB of peaking (g_DC -12 dB), 3.36 dB at 4.36 dB of peaking (g_DC -6 dB), 2.36 dB with none). The
strongest peaking reads best because of the ADC: its quantization noise joins after the CTLE and passes the FFE, so what the CTLE
equalizes before the ADC leaves the FFE less to do and less of that noise to gather (at the design point the FFE's squared taps sum to
1.02 at 9.15 dB of peaking, 1.11 at 4.36 dB of peaking and 1.26 with none); with no ADC the setting that reads best on the search's
model is 1.7 dB of peaking (g_DC -3 dB). On this link a pattern walk takes some five seconds with the jitter and the laser's
noise off, 85 to 95 seconds with the jitter, and 240 to 290 seconds with the laser's noise (the record: 83 and 230 seconds),
which the pattern path carries through the field's response to the decision, made long by the AC coupling's slow corner;
``laser_noise=False`` leaves it out, as the example does with the jitter. Taking the transmitter's jitter beyond first order costs nothing more at the design point (93 and 243 seconds, against
92 and 246 seconds before it, run one after the other); where the random pass is read again to its precision each pass takes as long
again (six passes, 545 seconds, on the receiver at 12 pA/rtHz).

.. literalinclude:: ../examples/optics/plot_pam4_pluggable.py
   :language: python
   :start-at: stat = run_system(
   :end-at: td = run_system(

**The results**, simulated from the block models in both engines. At the design point on the full model, the search choosing 9.15 dB
of CTLE peaking (g_DC -11 dB):

- the bit error ratio is 5.7e-10 in the statistical engine, against the target of 2.4e-4; the time domain counts no errors in
  1,999,766 bits, as it must at that ratio;
- the received OMA is +1.27 dBm and the average received power +0.60 dBm (the launch's +1.97 and +1.30 dBm less 0.7 dB of fiber);
- the receiver's sensitivity is -6.94 dBm of OMA (-7.61 dBm of average power), a power margin of 8.21 dB. In the time domain, its
  receiver solved at each loss as the trials solve it, the link at that loss counts 1,965 errors in 7,999,064 bits (2.46e-4, its
  99 % interval 2.32e-4 to 2.60e-4, holding the target), and its counts at that loss and 0.5 dB either side, read as the Q factor
  against the received power, cross the target at 8.18 dB (8.15 to 8.21 dB from the counts' intervals): the two engines' power
  margins lie 0.03 dB apart. The time domain's DFE, fed its own decisions, counts 1.4 % more errors there than fed the symbols sent,
  the statistical engine's assumption (``pam4_pluggable_sensitivity_*.json``);
- TDECQ is 1.92 dB (above).

IEEE Std 802.3-2022 holds a 100GBASE-FR1 receiver to a sensitivity of at most -4.5 dBm of OMA (outer) with a test source whose TECQ
is below 1.4 dB, and of -5.9 dBm plus the TECQ from 1.4 to 3.4 dB (Table 140-7), at the same bit error ratio; and to a stressed
receiver sensitivity of at most -2.5 dBm of OMA with a stressed eye closure of 3.4 dB. Those are limits on any compliant receiver,
measured with conformance signals; the -6.94 dBm here is this design's receiver behind this design's transmitter (TDECQ 1.92 dB),
not a stressed receiver sensitivity.

Beside them, the slicer margin (at 1e-4) at the design point is 3.54 dB. The design point, at 12 pA/rtHz with no converters, no
receiver clock jitter and 0.025 UI of transmitter jitter, read 1.8e-12 and 5.28 dB: the converters cost 1.63 dB of that margin at
the design point (with none it reads 5.17 dB), the ADC most of it. The statistical engine takes the ADC's
quantization error by its own bounded distribution; the record, which took it as a Gaussian of LSB^2 / 12,
read the design point at 1.7e-8 and 3.09 dB: the Gaussian's tails, which a quantizer's error does not have, overstated the error
ratio. It takes the transmitter's jitter symbol by symbol beyond first order (below); the record read the
design point at 2.2e-9 and 3.44 dB. Each statistical figure carries the standard error of its random pass, read again on independent
symbols until it is under a fifth of the figure (or once, below 1e-9), and the two engines agree where the figure's 99 % band meets
the time domain's interval. On the jitter-only model at the design's CTLE setting the stressed levels 12 to 100 pA/rtHz give 8.8e-13 to
8.5e-8, below what a run counts, inside the time domain's interval; two levels count, and there the two engines agree: at 160
pA/rtHz 1.67e-5 against 261 errors in 15,998,128 bits (1.6e-5, interval 1.4e-5 to 1.9e-5), at 200 pA/rtHz 1.54e-4 against 630
errors in 3,999,532 bits (1.6e-4, interval 1.4e-4 to 1.7e-4), where the Gaussian read 1.43 and 1.11 times the count, above the
interval. With the TIA's noise at 180 pA/rtHz the two engines agree at every ADC bits, 4 to 8, and with no ADC (1.00 and 0.95 times
the count at 4 and 5 bits, where the Gaussian read 1.94 and 1.17). At the points where the figure lay above the time domain's
(the record's ``sweep``, at 30 pA/rtHz: extra fiber loss of 5 to 8 dB at the receiver's phase, a received OMA of -3.73 to -6.73
dBm, 7.1e-8 to 1.1e-4 on that model with the laser quiet, and one sample, a 16th of a UI, either
side of it with the taps held, the time domain counted to 20 errors or 32 million bits) the two engines agree at all six: 0.75, 1.00,
0.93 and 1.00 times the count at 5, 6, 7 and 8 dB, 1.16 one sample before the phase and 0.80 one sample after. One sample before it
The record read 4.8e-6 against 22 errors in 11,998,596 bits (2.6 times, above the interval), a gap that followed the
transmitter's dual-Dirac (``pam4_pluggable_r208_offphase_*.json``: with the dual-Dirac alone 3.3 times). Its cause
(``pattern_path_tx_jitter_r202_*.json``, part ``diagnosis``, one part of the model at a time): the transmitter's hold moves each UI
of its FFE's output, and output UI n carries symbol n - 3 through the FFE's largest tap, where the model took the three
symbols it reads exactly at the symbols themselves, three UIs off; with the moved units where they carry their symbols the point
reads 1.15 times the count, and with the whole of the model (an exact block grown by its rule, each other symbol's
dual-Dirac by its own two points, the random jitter through each symbol's hold to second order) 1.16, 2.1e-6; the other parts alone
leave it 1.95 to 2.64 times. The same record holds the seven cases (the study's links at the values), inside at
seven of seven (0.69 to 1.50 times the count, where the model read 0.59 to 0.77, inside at six), and the design's points from
three samples before the receiver's phase to two after: inside at five of six, and three samples before it, at an error ratio of
3e-2, the time domain's DFE fed its own decisions counts 0.94 of its count fed the symbols sent, and the statistical figure meets the
latter (0.997 times). The time domain's DFE feeds back its own decisions, and an error propagates: the same counts with the DFE fed
the symbols sent, the statistical engine's assumption, are up to 2.5 % lower at the design's points above. The resolutions at the
design point on the full model, the others at the design's values: the ADC at 4, 5, 6, 7 and 8 bits reads 1.48, 3.54, 4.46, 4.78
and 4.88 dB; the DAC at 5, 6, 7 and 8 bits 2.93, 3.54, 3.69 and 3.80 dB; the receiver clock's jitter at 0, 0.005, 0.01 and 0.02 UI
RMS 3.76, 3.70, 3.54 and 2.81 dB.

**What each choice costs or buys** (the record's ``architecture``): the statistical engine on the jitter-only model, each case at the
CTLE setting where the search's model reads it best, the receiver solved for each; the design reads 4.23 dB there (4.08 dB with the
transmitter's jitter at first order; 3.63 dB with the ADC's error a Gaussian as well). From the first receiver FFE's link (12
pA/rtHz, 0.025 UI RMS of transmitter jitter, no converters, no receiver clock jitter, no DFE taps), 6.12 dB, the design's values one
at a time: IEEE 802.3ck's transmitter jitter +0.70 dB (its 0.01 UI RMS and 0.02 UI dual-Dirac cost less than 0.025 UI RMS; the record read +0.26 dB from 6.25 dB, the 0.025 UI's random jitter now costing more beyond first order and the dual-Dirac less
where the transmitter moves it), the TIA at 30 pA/rtHz -0.32 dB, the receiver clock's jitter -0.23 dB, the 6-bit DAC -0.35 dB, the
5-bit ADC -1.80 dB (-2.16 dB as a Gaussian in the record), and the 2-tap DFE +0.12 dB, to the design's 4.23 dB. Set back one
at a time from the design, no ADC gains 1.70 dB, no DAC 0.29 dB, no receiver clock jitter 0.27 dB and the TIA at 12 pA/rtHz 0.20 dB.
Two DFE taps add 0.22 dB with a 4-bit ADC, 0.12 dB with the 5-bit one, and at most 0.05 dB at 6 bits or more or with no ADC: the
coarser the ADC, the more a DFE, which carries none of its noise, pays.

**The receiver trained in the time domain** (the record's ``trained``): the receiver's adaptation loop
(:class:`~linkelf.engines.adapters.EqualizerAdaptation`, rule ``"fit"`` on the slicer's own decisions, one fit every 2,048 UI),
started from cursor-only FFE taps and a DFE of zero taps on the full model at the design point, opens the eye after two fits and
trains taps whose slicer margin (at 1e-4) is 3.42 dB (7.1e-10), 0.12 dB below the solved taps': the loop solves on the large signal it
measures, the design on the small-signal pulse. With the loop's default fit span it reads 3.43 dB. (The loop's runs are the to
the bit; the record read 3.29 and 3.31 dB with the transmitter's jitter at first order.)

**The control.** At the first receiver FFE's values (12 pA/rtHz, 0.025 UI RMS of transmitter jitter, no converters, no receiver
clock jitter, no DFE taps) and its CTLE setting, the link gave that version's design point to the bit until the pattern path took the
transmitter's jitter beyond first order, with the builder's ADC block taken out (the time domain keys its random streams by the
blocks' names, so with the bypassed block in, the receiver's noise passes draw other noise). With the transmitter's jitter taken
beyond first order (its 0.025 UI of random jitter, two fifths of a sample, through each moved UI's own hold to second order) it reads
1.6e-11 and 5.307 dB, where that version read 1.8e-12 and 5.277 dB.

The records
-----------

The package's validation keeps a record of each version of this design, written beside the one before it and never rewritten: the
values with their status and source; the literature's calibration steps one by one beside their targets (the static curve, the
electrode, the transition time, the levels, the power, RIN_xOMA, TDECQ and the corners); the study of the receiver's numbers of taps;
the two engines at the design point on the full model and at raised TIA noise on the jitter-only model, each count also with the DFE
fed the symbols sent; TDECQ with each transmitter; the converters' resolutions and the architecture's choices above; the taps the
adaptation loop trains beside the solved taps; the control; the points around the receiver's phase with one term taken out at a time;
the pattern path's handling of the transmitter's jitter checked case by case; and the received power, the receiver's sensitivity and
the power margin in both engines, with 100GBASE-FR1's receiver figures beside. The figures on this page are those of the design as it
stands.
