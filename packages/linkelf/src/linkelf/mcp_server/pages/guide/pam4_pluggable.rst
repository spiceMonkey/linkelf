Run the 100G PAM4 pluggable
===========================

The 100G PAM4 pluggable is a reference design of a module at 100 Gb/s per lane: PAM4 at 53.125 GBd in the O band, a 100GBASE-FR1-class
link. The host's SerDes drives the module through its DAC, package, board and connector; the module's linear driver drives an EML
through a bond wire and a short package; 2 km of single-mode fiber; the module's photodiode and TIA drive the host's receiver back
through the same kind of channel, into AC coupling, a CTLE, a sampler on a jittered clock, an ADC, a receiver FFE and a slicer.
Two setups judge it: the transmitter by TDECQ through the 100GBASE-DR reference receiver, and the link
end to end in the time-domain engine by its bit error ratio against the target of 2.4e-4, its received OMA, its receiver's sensitivity
and its power margin ("The figures" below). The example
(:ref:`sphx_glr_auto_examples_optics_plot_pam4_pluggable.py`) runs both.

.. raw:: html

   <pre class="mermaid">
   flowchart LR
     subgraph HTX["host SerDes, transmit"]
       TX["tx&lt;br/&gt;level table, Tx FFE,&lt;br/&gt;DAC 6 bits, jitter"]
     end
     subgraph M["module"]
       DRV["driver"] --> EML["EML"]
       PD["photodiode"] --> TIA["TIA&lt;br/&gt;30 pA/rtHz averaged"]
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

The driver's compression, the EML's curve and the photodiode's square law are not linear, so no pulse describes the link: the
statistical engine refuses it, naming those blocks, and the link runs in the time-domain engine (:doc:`time_domain`), which runs each
block's filter and then its curve on the signal and its noise and counts the errors. The pluggable reports the figures optical
engineers read first, each counted, with its interval, or read from the samples of a count:

- **the bit error ratio** at the design point, against the target of 2.4e-4, the bit error ratio IEEE 802.3 sets for 100GBASE-FR1:
  the count (``values["bit_errors"]``, ``values["n_bits"]``), its two-sided 99 % interval (``values["interval"]``, widened where the
  DFE makes errors in bursts) and its statement (``values["statement"]``): with no error the bound, "0 errors in N bits, BER below x
  at 99 %", never a ratio below what the count can show;
- **the received power** at the photodiode, from the launch and the losses (``values["power"]``): the launch's static levels, the level
  table through the driver's compression and the EML's curve with its insertion loss and its laser's power, less the fiber's
  attenuation times its length and any optical attenuator on the path; the received OMA (outer: the highest level less the lowest,
  ``rx_oma_dbm``) and the average received power (``rx_avg_dbm``);
- **the receiver's sensitivity** and **the power margin** (``values["sensitivity"]``, from
  :func:`~linkelf.system.link_analysis.optical_sensitivity`): the extra optical loss before the photodiode at which the counted bit
  error ratio is the target is the power margin (``power_margin_db``, with its interval ``power_margin_interval_db``), and the received
  OMA and average power there are the sensitivity (``rx_oma_at_target_dbm``, ``rx_power_at_target_dbm``); the keys are the optical NRZ
  link's;
- **TDECQ**, the transmitter's own test (:func:`~linkelf.system.tdecq.run_tdecq` on ``build_link(profile, part="transmitter")``).

The sensitivity is this link's own: its receiver behind its own transmitter and 2 km of fiber, with the light taken down before the
photodiode. It is not IEEE 802.3's receiver sensitivity, a limit on a compliant receiver measured with a test source of a stated
TECQ, nor its stressed receiver sensitivity, measured with a calibrated stressed signal. The extra loss is taken in the fiber's
attenuation, raised by the loss over its length: one real scalar on the optical field, as an attenuator in front of the photodiode
is, so the fiber's dispersion and the laser's relative noise stay as they are and the photodiode's shot noise follows the light (a
gain beyond the fiber's own loss is taken in the laser's power, the same scalar). At each trial the host's receiver is solved again
at the design point's CTLE setting, its sampler's phase, its ADC's full scale, its FFE's and DFE's taps and its DFE's levels, as a
module's host receiver holds its ADC's swing to the signal it gets and adapts its taps. Each trial counts long enough for 100 errors
at the target; the trials start at the receiver search's stressed point and close on the target by a secant on the Q factor against
the received power on a linear scale, and stop at the first count whose 99 % interval holds the target; the margin's interval is
where the line through that count and its neighbour meets the ends of the count's interval.

Second, beside them, **the COM-style margin** (the slicer's, at 1e-4; ``values["margin_db"]``), read from the design point's count: for each
level sent, the histogram of the slicer's input; on each side of each level its distance to the threshold over the distance its
tail reaches at 1e-4 of that level's samples, the worst of the six sides, in dB. Over a million symbols each tail is read at its
25th sample from the edge: an empirical figure, not a Gaussian extrapolation. It has the form of the figure IEEE 802.3 Annex 93A
defines for electrical channels, not an optical one's, and is reported second.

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

The module's TIA has an input-referred noise of 30 pA/rtHz averaged over its bandwidth: the design's nominal, within the 20 to 40
pA/rtHz of typical TIAs at this rate, with margin. A data sheet's figure of this kind is, by the textbook's definition,
the output noise's RMS over the whole response, its output buffer's pole bounding it, over the midband transimpedance and the
square root of the bandwidth, measured with a test source at the input (here the 40 fF the TIA's figures are quoted with). The TIA
is a circuit, so its noise is the circuit's own: the feedback resistor's thermal noise and the amplifier's input voltage noise e_n,
each where it acts, e_n set so that the circuit with the quoted source averages to 30 pA/rtHz (``tia_e_n_v_per_rthz`` is the derived value). With the link's own photodiode and bond the same circuit then gives its own
spectrum, not a flat density. The design's first version had set 12 pA/rtHz, with no source.

The front end is counted once. The photodiode's 50 GHz is its total into 50 ohm, its RC included: its output circuit
(R_sh and C_PD as a Norton port) carries the RC, and its transit term is solved from the total. The bond wires are per leg. The TIA
is a shunt-feedback circuit sized in the profile from its quoted 1 kohm and 40 GHz with the 40 fF it was quoted with
(``tia_r_f_ohm``, ``tia_f_a_hz``, ``tia_c_in_f``, ``tia_buffer_gain``), its output buffer's pole at 1.5 times the bandwidth
(``tia_buffer_pole_ratio``) with the loop solved so the loop times the pole is the quoted response, referred to its
pin: its input is the circuit's Z_in(f), so the photodiode's port, the bonds and the package end in what the TIA presents, and its
noise takes the source its pin sees.

The host SerDes's own values:

- its transmitter's jitter, IEEE Std 802.3ck-2022's for a 100G-per-lane host transmitter (Tables 162-20, 163-11 and 120F-8): 0.01 UI
  RMS of random jitter and 0.02 UI of dual-Dirac jitter (``tx_jitter_rj_ui``, ``tx_jitter_dd_ui``). The first version had
  taken 0.025 UI RMS from an EML model;
- its transmitter's DAC, between the Tx FFE and the hold: 6 bits over the FFE's peak output (``host_dac_bits``);
- its transmitter's die, edge and noise, IEEE Std 802.3ck-2022's (Table 163-11): the die's
  120 fF, 0.12 nH and 30 fF in the transmit package's own pad, series and bump slots (``host_tx_die_c_d_f``, ``host_tx_die_l_s_h``,
  ``host_tx_die_c_b_f``; the receive side keeps its 60 fF pad), a transition time of 7.5 ps as the transmitter's own Gaussian edge
  (``host_tx_t_r_s``, -2.40 dB at f_b / 2), and SNR_TX 33 dB as IEEE Std 802.3-2022 120D.3.1.6 measures the transmitter's SNDR, against the
  peak of its own pulse at its operating taps, the DAC's quantization counted inside it, so the transmitter adds only the remainder,
  about 37.6 dB to its peak level at the design's taps (``host_snr_tx_db``, ``host_snr_tx_referral``);
- its channel's connector, 80 fF per leg to the ground (``host_connector_c_f``, 40 fF across the pair), and no pad after the module's
  bond (``module_package_c_pad_f`` 0, the submount's pad inside the EML's fitted junction), as IEEE 802.3 states a lumped
  capacitance per leg;
- its receiver's ADC, between the sampler and the Rx FFE: 5 bits, its full scale the level at which the link's signal there clips
  with probability 1e-7 (``N_qb``, ``P_qc``). Both resolutions are the design's own: IEEE 802.3's tables at 100 Gb/s per lane
  carry no quantizer, and none gives a transmitter DAC's resolution. Each converter's bits are its effective number of bits under
  the uniform quantization error's convention, an error of RMS LSB / sqrt(12), with no other noise added: the time domain quantizes
  the signal sample by sample;
- its receiver's sampling clock, 0.01 UI RMS of random jitter (``rx_clock_rj_ui``); the TDECQ setup's reference
  receiver is IEEE 802.3's and keeps its own clock recovery.

The design's earlier versions keep their figures at the values they ran (12 pA/rtHz, 0.025 UI, no converters, no receiver clock
jitter); the figures below were read with earlier transmit-side values. As built, with the values above, the
design counts 0 errors at its point, a power margin of 10.19 dB (9.99 to
10.29 dB), a sensitivity of -8.92 dBm of OMA, a COM-style margin of 2.21 dB and TDECQ 2.67 dB:
most of the 0.78 dB of power margin given up is SNR_TX
taken as 120D.3.1.6 measures the transmitter, the rest the connector, pad and die.

Each piece of the electrical chain, the host's package, board and connector on either side, the module's bond wire and package, and
the photodiode's bond and package, is its parametric model in the reference design and can be given as Touchstone files instead, by
the profile's ``<piece>_sparams`` values: ``pam4_pluggable_profile(host_rx_board_sparams=[...])``, say, a
receive-side piece's files given from the SerDes's side and turned round on the link. The rest of the link stays parametric, and
each run's provenance names every piece's model. :doc:`sparameter_sections` shows how, with its example on this design.

.. code-block:: python

   profile = pam4_pluggable_profile()
   tx = build_link(profile, part="transmitter")                  # the transmitter to the EML's light, its settings solved by the builder
   print("Tx FFE c(-3)..c(1):", np.round(tx.blocks["tx"].ffe_taps, 3).tolist(), f"driver gain {tx.blocks['driver'].gain:.3f}")
   print("level table:", np.round(tx.blocks["tx"].levels, 4).tolist(), f"EML bias {tx.blocks['eml'].bias_v:.2f} V")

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

``build_link(profile, part="transmitter")`` builds the transmitter alone, to the EML's light, on the profile's TDECQ grid, 64
samples per UI, twice the link's, and :func:`~linkelf.system.tdecq.run_tdecq` runs it against 100GBASE-DR (the TDECQ profile
``"802.3-2022-140-100GBASE-DR"``): SSPRQ through the compliance channel's corners and the reference receiver's
fourth-order Bessel-Thomson at 26.5625 GHz, a five-tap reference equalizer. The measurement shifts its windows by whole samples and
gives each 0.04 UI window the columns that fall in it: at 64 samples per UI the shift reaches 0.047 UI of its 0.05 UI and a window
holds several columns, and TDECQ is within 0.05 dB of its value at 128; at 32 the shift reaches 0.031 UI and a window holds one
column, and TDECQ reads 0.16 dB lower. At 16 the windows cannot move and TDECQ is overstated, as its run warns.

Simulated with the transmitter moving its edges, the design's TDECQ is 2.21 dB; it was 2.19 dB
counted the module's bond wire from the driver per leg (its 0.25 nH had acted at half its value), which makes the whole move. The
EML's values were fitted to a published EML's measurements with the transmitter moving whole pulses and are not fitted
again for edge mode; with whole pulses an earlier build of the design read 2.07 dB at 64 samples per UI.
The studies that follow were run with whole pulses at 32 samples per UI, under which the design reads
1.92 dB, with +1.9 dBm of outer OMA, +1.2 dBm of average power and 5.9 dB of extinction. The TDECQ
setup's transmitter is the host's own, so its DAC and its jitter are in the measurement: with the transmitter (no DAC, 0.025 UI RMS of random jitter) TDECQ is 1.93 dB, the 6-bit DAC alone takes it
to 1.97 dB, IEEE 802.3ck's jitter alone (0.01 UI RMS and 0.02 UI dual-Dirac) to 1.88 dB, and both to the design's 1.92 dB; with 5,
7 and 8 bits the design reads 1.99, 1.91 and 1.88 dB. The receivers are not in it, so the TIA's noise, the ADC and the receiver's
clock move none of its digits. The record holds the calibration's variants, with its transmitter: RIN_xOMA -139.8 dB/Hz
behind the return loss (measured modules: -142.6 to -136.3); equal levels 2.23 dB, no transmitter jitter 1.82 dB, a module package
of 50 ohm differential 2.37 dB, the same run at 16 samples per UI 2.71 dB, and the hot corner 2.07 dB (measured: 1.4 to 2.5).

Two of the literature's targets that the transmitter misses, and its record says why:

- **The transition time** through the reference receiver's 26.5625 GHz filter (140.7.10's method, on the square wave) is 12.04 ps,
  0.04 ps above the 10 to 12 ps that eleven modules measured. It is the whole transmitter's edge: with the module's bond wire and
  package taken out it reads 11.92 ps, so the host's channel left after the Tx FFE sets most of it. The limit is 17 ps; TDECQ is
  the binding test.
- **The cold corner's TDECQ** is 1.89 dB against the 2.4 to 2.7 dB an uncooled chip measured at 5 C (its extinction ratio, 4.98 dB, is
  the chip's). The corner model moves the bias, stretches the curve about it and sets the junction's capacitance, with the corner's
  1.0 Vpp and the design's own channel, Tx FFE and level table; what else moves a chip's TDECQ with the temperature (its laser's power,
  chirp and noise, its levels as its vendor tuned them) is not in it, so the model reads the cold corner about 0.5 dB better.

.. code-block:: python

   tdecq = run_tdecq(tx, "802.3-2022-140-100GBASE-DR")

The link end to end
-------------------

``build_link(profile)``, the link end to end (its ``part`` ``"link"``), adds the fiber, the photodiode (its shunt resistance and capacitance, a
bond wire, per leg), the TIA as its circuit referred to its pin, its noise the profile's spectral figure, the host's channel back, AC coupling at 5 MHz, a CTLE of
Equation (93A-22) with 0 to 10.13 dB of peaking (g_DC 0 to -12 dB), a sampler on a clock with random jitter, an ADC, a symbol-spaced
receiver FFE and a slicer with a DFE. A CTLE's setting is named here by its peaking, the height of its
response's peak over DC (:attr:`Ctle.peaking_db <linkelf.blocks.analog.Ctle.peaking_db>`), with the standard's DC gain g_DC beside
it. The two differ: g_DC sets DC against the gain the zero and the first pole, both at f_b / 4, reach at high frequency, and the
second pole, at f_b, turns the response down near f_b / 2 before it gets there, so the peak lies 1.85 dB below that gain at g_DC
-11 dB: 9.15 dB of peaking (g_DC -11 dB; :doc:`the CTLE's page </blocks/ctle>`);
the profile's noise is the TIA's own (:class:`~linkelf.core.noise.declarations.OwnNoise`), so
:func:`~linkelf.system.config.configure` places the block's noise as the link holds it, through its own transfer, and a setting of
its ``noise_a_per_rthz`` moves it. The builder places
the sampler on the link's small-signal pulse, taken with the transmitter quiet: the hold delays the waveform by half a UI with the
jitter on or off (:attr:`PamTransmitter.delay_samples <linkelf.blocks.transmitter.PamTransmitter.delay_samples>`), so
the quiet pulse holds the delay and the sampler is placed on it as it is (:doc:`the transmitter's page </blocks/pam_transmitter>`).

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
  is in the solve's noise because a linear equalizer cannot cancel it;
- the sampler at the sample of the pulse, from half a UI before its peak to half a UI after it, whose solved taps leave the least
  error (:func:`~linkelf.core.signal.dsp.taps.mmse_error`): the criterion the taps minimize, with the noise, the distortion and the
  ISI beyond their reach in it;
- the ADC's full scale, at each phase tried, the level at which the link's signal there clips with probability 1e-7 on each side
  (:func:`~linkelf.core.analysis.clipping.adc_clip_level`), so that its LSB, and its noise, are those of that phase;
- the DFE's levels each level's mean at the FFE's output in a noiseless pass.

With no FFE taps, no converters and no receiver clock jitter the receiver is the to the bit: the sampler where a DFE reads the
pulse best and the DFE's taps the post-cursors there.

**The numbers of taps** are the design's own, from a study of the slicer's margin against them (pre-cursor taps 0 to 4,
post-cursor taps 0 to 12, DFE taps 0 to 2): the smallest set beyond which more taps add under 0.1 dB. The study gave three
pre-cursor taps, ten post-cursor taps and two DFE taps; the ADC's quantization noise, which every FFE tap carries and a DFE does not, makes the DFE pay.

**The search.** :func:`~linkelf.system.run.run_system` searches the host's receiver as the profile says, in the time domain: every
CTLE setting, its receiver solved as above, is counted at one stressed point, where errors are countable (the design point's errors
are too few for any count to rank), and the setting with the fewest errors is kept, a tie going to the lower peaking. The stressed
point is the extra optical loss before the photodiode at which the setting nearest -6 dB of DC gain, 4.36 dB of peaking
(g_DC -6 dB), counts the target, 2.4e-4 (from 6 dB of extra loss in steps of 1.5 dB, then a secant on Q); every setting is solved at
that loss, as a module's host receiver adapts to the signal it gets, and counted on the same random symbols and the same noise (one
seed for all, so their differences are the receivers' and not the draws'), each run long enough for the best to hold at least 100
errors (where it holds fewer, the point moves to where it counts the target and every setting is counted again).

.. code-block:: python

   run = optical_sensitivity(conf)                                    # the time domain by default: search, count, sensitivity
   v, w, s = run.values, run.values["power"], run.values["sensitivity"]

On the design the stressed point is 10.89 dB of extra loss, and the counts there in 624,774 bits run from 101 errors at 2.55 dB of
peaking (g_DC -4 dB), which the search keeps, to 219 at 10.13 dB of peaking (g_DC -12 dB) and 163 with no peaking (g_DC 0 dB); 125
at 3.44 dB of peaking (g_DC -5 dB) and at 6.24 dB of peaking (g_DC -8 dB), 135 at 1.70 dB of peaking (g_DC -3 dB), 141 at 4.36 dB
of peaking (g_DC -6 dB) and 142 at 7.20 dB of peaking (g_DC -9 dB). The search's ``choice`` names the plateau within which the
count picks: the settings whose counts lie within the count's own spread of the best's (2.576 times the square root of the two
counts' errors, each times its dispersion), here seven of the thirteen, g_DC -9, -8, -6, -5, -4, -3 and -1 dB. The pick is made where
the link is short of light, so it is a choice for the receiver's sensitivity, not for the bit error ratio at the design point; and
100 errors is a target the counts are sized for, the best's own recorded and the run warning where it holds fewer. The search counts 13 settings and takes about two minutes at 32 samples per UI, the run with its sensitivity some two and a
half.

**The results**, simulated from the block models in the time domain at 32 samples per UI. At the design point on the full model, the
search keeping 2.55 dB of CTLE peaking (g_DC -4 dB):

- the design point counts 0 errors in 1,999,774 bits: BER below 2.3e-06 at 99 % (the one-sided bound its verdict takes), against
  the target of 2.4e-4, a pass;
- the received OMA is +1.27 dBm and the average received power +0.60 dBm (the launch's +1.97 and +1.30 dBm less 0.7 dB of fiber);
- the receiver's sensitivity is -9.69 dBm of OMA (-10.36 dBm of average power), a power margin of 10.97 dB (10.76 to 11.03 dB,
  an approximate interval from the counts of the trial at the target and of its neighbour): at 10.89 dB of extra loss the link
  counts 131 errors in 624,774 bits (2.10e-4, its 99 % interval 1.61e-4 to 2.68e-4, holding the target), and 0.5 dB further 309;
- TDECQ is 2.21 dB (above);
- beside them, the COM-style margin (the slicer's, at 1e-4) is 2.97 dB, the worst side the lower side of the second level from the top.

The receive front end moved these figures: before it the stressed point was 8.15 dB, the
search kept 6.24 dB of peaking (g_DC -8 dB), the sensitivity was -6.87 dBm of OMA, the power margin 8.14 dB and the
COM-style margin 2.96 dB. The power margin rose 2.83 dB, most of it because the TIA's noise is now its circuit's own, the
amplifier's noise calibrated to the averaged 30 pA/rtHz: at the CTLE setting that change adds 3.30 dB and the TIA's output
buffer pole takes back 0.68 dB, while the bonds per leg (+0.28 dB), the photodiode's RC counted once
(+0.13 dB) and the TIA's circuit at its pin (-0.24 dB) move it less. The transmitter holds its half-UI delay with no jitter too,
so the quiet pulse the receiver is solved on holds it.

IEEE Std 802.3-2022 holds a 100GBASE-FR1 receiver to a sensitivity of at most -4.5 dBm of OMA (outer) with a test source whose TECQ
is below 1.4 dB, and of -5.9 dBm plus the TECQ from 1.4 to 3.4 dB (Table 140-7), at the same bit error ratio; and to a stressed
receiver sensitivity of at most -2.5 dBm of OMA with a stressed eye closure of 3.4 dB. Those are limits on any compliant receiver,
measured with conformance signals; the -9.69 dBm here is this design's receiver behind this design's transmitter, not a stressed
receiver sensitivity.

**The transmitter's jitter.** The design's transmitter moves its edges (``tx_jitter_mode`` ``"edge"``), as a
driver moves its waveform; whole pulses (``"pulse"``, the standard's model) stay a setting. On an earlier receive front
end, at the design point, the transmitter's jitter alone (every other noise off, the ADC bypassed) put 1.38 % of the outer
levels' distance as noise at the slicer under edges, 0.92 % under whole pulses, 1.50 times less. Counted at the design point over
about 8 million bits, the link held no error in either mode, at the CTLE setting the search kept then, 6.24 dB of peaking
(g_DC -8 dB), and at 9.15 dB of peaking (g_DC -11 dB), at 16 and at 32 samples per UI.

Where the optical models come from
----------------------------------

The source of every value is in the profile, beside it. In short:

.. list-table::
   :header-rows: 1
   :widths: 20 42 38

   * - Model
     - Published source
     - Fitted or assumed
   * - EML
     - IEEE 802.3df contribution johnson_3df_01a_221011 (2022): the extinction curve, the operating point and the chirp; an EML vendor's technical report (2023): the bandwidth, the power and the temperature corners; Trajkovic et al., IEEE J. Sel. Topics Quantum Electron. (2019): the series resistance
     - fitted: the absorption law and the chirp's cubic, to the contribution's points; assumed: the RIN and the linewidth, from models
   * - Fiber
     - IEEE Std 802.3-2022 Clause 140: the reach
     - the design's: a nominal fiber's loss and dispersion
   * - Photodiode
     - none
     - the design's own: its responsivity, bandwidth and capacitance

The records
-----------

The package's validation keeps a record of each version of this design, written beside the one before it and never rewritten: the
values with their status and source; the literature's calibration steps one by one beside their targets (the static curve, the
electrode, the transition time, the levels, the power, RIN_xOMA, TDECQ and the corners); TDECQ with each transmitter; the receiver's
search, its design point, the receiver's sensitivity and the power margin, counted in the time domain at 32 samples per UI and again
at 16 and 64; and the transmitter's jitter in its two modes. The figures on this page are those of the design as it stands.
