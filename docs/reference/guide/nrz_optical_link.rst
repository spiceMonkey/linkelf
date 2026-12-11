Run the optical NRZ reference link
==================================

The optical NRZ reference link is a design run end to end in both engines: NRZ at 64 GBd from an EML at 1310 nm over 10 km of
single-mode fiber, a photodiode and a TIA, AC coupling, then the electrical NRZ reference link's receiver (:doc:`nrz_link`): the CTLE
of IEEE 802.3 Equation (93A-22), a 14-tap DFE and a bang-bang clock recovery. Like the electrical link it is judged against a bit
error ratio target, 1e-12, and no clause's compliance: no TDECQ, no stressed receiver sensitivity. The example
(:ref:`sphx_glr_auto_examples_optics_plot_nrz_optical_reference.py`) runs it.

Its profile
-----------

:func:`~linkelf.profiles.nrz_reference.nrz_optical_reference_profile` is a design profile. Its rate is a parameter, 64 GBd by
default (``f_b_gbd``); the CTLE's zero and first pole follow it at f_b / 4 and its second pole at f_b, as Table 93-8 sets them from
f_b, with the table's 13 DC gains from -12 to 0 dB, and the receiver keeps the electrical link's 14 DFE taps limited to 1 either way
and its clock recovery's design values (10 MHz with damping 1, updates and latency of 16 UI, an interpolator of 64 steps per UI, the
receiver clock's 0.005 UI of random jitter and its 100 ppm). The transmitter's jitter is Table 93-8's sigma_RJ and A_DD, which the
design's driver takes on its edges, where the electrical link moves whole pulses (below).

No IEEE 802.3 clause sets an NRZ optical PMD at 64 Gb/s, so every optical value is the design's own, chosen for a 64 GBd EML link
over 10 km and labelled so in the profile (the profile's module page gives each reason):

- the EML: a quadratic-in-dB absorption curve, 15 dB of extinction at -2 V, biased at -1 V; a launch of 5 dB extinction ratio and
  +2 dBm OMA (+1.8 dBm average), from which the builder solves the drive's swing (1/3 V) and the laser's power; a chirp factor of
  1; a 45 GHz electrode pole; -145 dB/Hz of RIN and a 1 MHz linewidth;
- the fiber: 10 km at 0.4 dB/km, its zero-dispersion wavelength at 1300 nm with a slope of 0.092 ps/(nm^2 km), so D = +0.91
  ps/(nm km) at 1310 nm, the end of a standard fiber's range on which the EML's positive chirp closes the eye; 2 dB of connections;
- the receiver's front end: a 0.7 A/W, 50 GHz photodiode with 10 nA of dark current and its shot noise; a 1 kOhm TIA with a 45 GHz
  pole and 20 pA/sqrt(Hz) of input-referred noise, which the profile declares; AC coupling at 2 MHz into 100 ohm.

.. literalinclude:: ../examples/optics/plot_nrz_optical_reference.py
   :language: python
   :start-at: profile = nrz_optical_reference_profile()
   :end-at: conf = configure(

Build and configure it
----------------------

:func:`~linkelf.system.build.build_link` builds the link the profile describes, its blocks under the
electrical link's names where they are its blocks (``tx``, ``ctle``, ``sampler``, ``dfe``, ``cdr``), so the loop is wired as there:
``tx``, ``eml``, ``fiber``, ``connections``, ``pd``, ``tia``, ``ac``, ``ctle``, ``sampler``, ``dfe`` and the loop. The TIA's noise
is a current at its input, so a configure places it through the transimpedance: the profile names the TIA as a block its noise
goes through (``noise_through``), and :func:`~linkelf.system.config.configure` takes the TIA's transfer from the link. A run's
``values["power"]`` gives the launch's and the received levels in closed form: on the design, -4.0 dBm of OMA and -4.2 dBm of
average power at the photodiode.

A run starts from rest, and the AC coupling takes the photocurrent's mean out over its time constant; until it has, the slicer
decides one level, from which a loop on its own decisions can run away. So the loop and the DFE train on the symbols sent
(``train_ui``) over the coupling's first eight time constants, 40,744 UI at 64 GBd, as a receiver acquires before it carries data;
the time domain counts from 20,000 UI after that. The statistical engine reads the steady state.

Run it in each engine
---------------------

:func:`~linkelf.system.run.run_system` runs the configured link in an engine and reports against the target, and
:func:`~linkelf.system.link_analysis.optical_sensitivity` adds the received power at which the link meets it.
The EML's curve and the photodiode's square law are not linear, so the statistical engine takes the link by its symbol patterns
(:func:`~linkelf.engines.statistical.patterns.pattern_walk`), and so does the profile's search. With no optimizer, at each CTLE setting
it puts the
sampler at the peak of the link's small-signal pulse, fits the DFE to a pattern pass (the decision samples by least squares on the
window's symbols: the eye's centre, its half height b_0 and the post-cursors, the taps b_j / b_0 an adapting DFE converges to), and
keeps the setting whose worst margin at the target is highest. Then the loop: its lock and its detector's gain from the pattern path,
the loop set to run at its designed bandwidth from its lock, and the DFE fitted again there. A pattern walk takes about 3 seconds with
the loop out and 6 with it (the transmitter's jitter read from passes with its symbols moved); the search some
70 seconds. Both engines run at the settings found:

.. literalinclude:: ../examples/optics/plot_nrz_optical_reference.py
   :language: python
   :start-at: stat = optical_sensitivity(
   :end-at: td = run_system(

The statistical report holds the bit error ratio at the operating point, the worst side of the eye's margin at the target in dB, the
levels and threshold, the loop (its lock, gain and the jitter it leaves), the noise at the decision per level (the TIA's, the shot
noise, the RIN and the laser's phase noise through the fiber, the jitter), the power budget, and the received power at which the bit
error ratio is the target: the laser's power moved and the receiver's levels with it, as a receiver that adapts holds them, and the
margin to it. The time domain's is the electrical link's: a closed-loop run of PRBS31, its count and its 99 % interval, the eye at
the sampling instant, the lock and wander, the bursts, and, asked, the DFE's error propagation.

The known answers
-----------------

Each is a test of the package's own:

- **Back to back**, no fiber, a linear EML curve with no chirp, wide bandwidths (a TIA pole at twice the rate, the sampler late in
  the UI), the TIA's white noise alone: the bit error ratio is Q(R OMA / (2 sigma)), sigma the TIA's input-referred current over its
  noise bandwidth. That bandwidth is the TIA's pole as the run discretizes it (144.4 GHz for a pole at 128 GHz on 16 samples per UI,
  where the analytic pole cut at the grid's Nyquist frequency would give 169.7 GHz): both engines realize the noise so. The pattern
  path lies within 2 % of it from 1e-3 to 1e-6 and within 5 % down to 1e-12, the time domain inside its two-sided 99 % interval at
  1e-3 and 1e-4. The back-to-back link leaves out the AC coupling, whose baseline wander (1 % of the level) is not the TIA's noise.
- **With shot noise**, level by level: sigma_k^2 = sigma_th^2 + 2 q I_k B, and the ratio at the best threshold D,
  1/2 [Q((I_1 - D) / sigma_1) + Q((D - I_0) / sigma_0)], within the same tolerances; the pattern path's shot noise per level within
  1 % of 2 q I_k B.
- **The fiber**: the photocurrent's small-signal pulse through 10 km is the back-to-back pulse shaped by the intensity response
  cos(theta) - alpha sin(theta) (:func:`~linkelf.core.signal.optical.fiber.dispersion_intensity_response`) and the fiber's loss, at
  the design's dispersion and chirp and at 4 ps/(nm km), where the response's first notch falls near f_b / 2, within 2e-4 of the
  pulse's peak (the method's own limit, the small-signal pulse's second order in its swing, about 1e-4).
- **The power**: with the TIA's noise alone, the received OMA at a ratio is the same whatever the fiber's loss, so the launch's moves
  dB for dB with it, and moves dB for dB against the responsivity.

Where the engines agree and where they part
-------------------------------------------

The package's own validation runs the two engines on the design's link, as for the electrical link: the loop closed, the DFE fed the symbols sent, and the TIA's noise
raised until the pattern path's ratio is 1e-3, 3e-4, 1e-4 and 1e-5, four seeds pooled on PRBS31 and on independent symbols.

At every point the pattern path lies inside the time domain's pooled two-sided 99 % interval on both patterns (four seeds of 0.4 to
4 million bits each), the transmitter moving its edges as the design does: it reads 1.03 and 1.06 of the count at 1e-3 on PRBS31
and on independent symbols, 1.04 and 1.05 at 3e-4, 1.01 and 1.11 at 1e-4, 1.15 and 1.16 at 1e-5.
The loop's lock lies within 0.0002 UI of the closed-loop runs' (inside their interval), and its random jitter at the sampling
instants within 0.33 % of theirs with no drift and 0.88 % at 100 ppm, inside the 2.1 %. With the DFE fed its own decisions,
as a receiver runs, the errors are 1.000 to 1.005 times those with it fed the symbols sent, nearly every error alone: the
DFE's first taps are small on this link (some -0.13 and -0.16 of the cursor), so a wrong decision seldom makes the next one wrong,
unlike the electrical link's synthetic backplane (about 1.5). That is a measurement on this link, not a model.

**The transmitter's jitter.** The time domain moves the drive before the EML, each symbol by its own offset. The design's
transmitter moves its edges (its builder's transmitter in ``jitter_mode="edge"``), as an EML's
driver moves its two-level waveform: an isolated bit is shortened or lengthened by its two edges' offsets, and the drive keeps its two
levels. Whole pulses (``jitter_mode="pulse"`` on the transmitter, the electrical link's and the standard's model) stay available:
each symbol's one-UI pulse moved, so neighbours overlap or leave a gap and the drive takes 0 and +-2A there, which the EML's curve
maps past its swing. The pattern path moves the symbols the same way, under the transmitter's own mode
(:mod:`~linkelf.engines.statistical.patterns`, "The transmitter's jitter"): each decision with the dual-Dirac of its own symbol and
its two neighbours in every combination (the exact block, here three symbols), each other symbol's dual-Dirac by its own two points,
and the random jitter through each symbol's own hold, to second order, and a bang-bang detector's edge sample with
the two symbols either side of it at their offsets, from noiseless passes with the offsets set. At the design's jitter (sigma_RJ
0.01 UI, A_DD 0.05 UI) it reads 1.11 and 1.16 of the time domain's count with the design's edges, at 1e-4 and 1e-5, and 1.13 and
1.16 with whole pulses, all four inside its interval; with no transmitter jitter 1.00. With a dominant dual-Dirac of 0.2 UI and
whole pulses it reads 1.04. With a driver's edges a crossing then carries its own +-0.2 UI, which flattens
the bang-bang detector's curve about its lock: at the design's settings the loop keeps a shallow slope at every TIA noise tried from
10 to 80 pA/sqrt(Hz) (the detector's gain 0.60 to 1.15 per UI, against 3.15 at the design's jitter), and the pattern path reads
1.06 of the count at 1e-4, inside its interval (0.88 when the pattern path took the random jitter to first order only); at the settings
found under whole pulses the curve had no lock from 20 to
50 pA/sqrt(Hz) and was flat below, a dead zone. On a curve that shallow a time-domain loop wanders more than the loop's linear
model holds; with the loop out, the sampler at the pattern path's lock, the two engines agreed at those settings (1.02 of the
count), so the decisions hold.
That is a stress case, four times the design's dual-Dirac.

**The clock recovery's jitter transfer and tolerance.**
:func:`~linkelf.system.link_analysis.link_jitter_transfer` and :func:`~linkelf.system.link_analysis.link_jitter_tolerance` take the
optical link as they take the electrical one: the statistical engine takes it by its patterns, as it dispatches, so the loop's operating point and each trial's
bit error ratio are the pattern path's; the time domain's runs need a settling past the loop's training (``settle_ui``,
``skip_ui``), and their sinusoid moves the symbols under the transmitter's own mode, which the tolerance's curve names
(``jitter_mode``). Under the design's edges the pattern path's transfer falls 3 dB at 10.2 MHz with 1.26 dB of peaking; the time
domain's, measured with a sinusoid of 0.02 UI peak, at 10.3 MHz with 1.24 dB (+0.3 %), within 0.20 dB below the bandwidth and
0.10 dB at the high-frequency asymptote, as on the electrical link; under whole pulses the two are -0.7 % apart. Until the pattern
path moved the symbols it took the transmitter's jitter at the detector's edges as a sampling jitter, every symbol moved alike, which
is a driver's edges: with whole pulses its detector's gain read 21 % low and its transfer 22 % narrower than the time domain's.
Against the illustrative mask the profile holds
(:func:`~linkelf.profiles.nrz_reference.nrz_jtol_mask`, its corner at f_b / 1667, 38.4 MHz here) the tolerance is flat from half the
corner to four times it in both engines: the sinusoid's phase slope is beyond the bang-bang loop's slew there (the pattern path's
warnings say so), so the loop does not track it and the eye's jitter budget sets the tolerance; at an eighth of the corner the loop
tracks part of it. At 1e-4 the pattern path reads 0.70 UI peak to peak at an eighth of the corner and 0.59 UI above, each at the
bottom of the time domain's bracket (0.70 to 0.73 and 0.59 to 0.62 UI); at the design's 1e-12 it reads 0.57 and 0.40 UI.

What the optics cost
--------------------

At the design's 64 GBd the pattern path reads a bit error ratio of 6.4e-34 at the operating point, a worst margin of 3.9 dB at 1e-12,
and the target at -7.9 dBm of received average power (-7.8 dBm of OMA), 3.8 dB below the design's -4.2 dBm. The noise at
the decision is the TIA's (3.2 mV RMS), the laser's RIN (2.7 mV on the upper level, 1.1 mV on the lower) and the shot
noise (1.8 and 1.1 mV), the RIN and the shot noise growing with the light; the fiber's dispersion with the EML's chirp takes
18 % off the pulse (the intensity response is 0.82 at f_b / 2). The search lands on 7.20 dB of CTLE peaking (g_DC -9 dB), the bang-bang
detector's gain at the lock is 3.15 per UI and the loop leaves 0.0131 UI RMS at the sampling instants. With whole pulses, at the
settings found for them, the design read 1.6e-41, 4.6 dB and 4.3 dB of power margin, with 2.55 dB of CTLE peaking (g_DC -4 dB), a detector's gain of
6.80 per UI and 0.0123 UI RMS.

The same optical design run once at 25.78125 GBd, the electrical link's rate, with the same receiver at that rate, reads 9.6e-128,
a worst margin of 10.2 dB and the target at -11.5 dBm, 7.3 dB of power margin; the electrical link at its own
settings reads 2.5e-18 and a margin of 1.24 dB at its target (the figure of Equation (93A-1)). The two links share no channel: what each leaves at that rate is set by its own
impairments, the 26.5 dB backplane's interference and crosstalk on one side and the optics' noise on the other (at 25.78 GBd the
TIA's 3.0 mV, the RIN's 3.1 mV on the upper level and the shot noise's 1.7 mV). At the same rate the optics cost less
margin than this backplane; at 64 GBd the optical link keeps 3.9 dB.

Further
-------

- Function pages: :doc:`/api/profiles.nrz_reference`, :doc:`/api/system.build`, :doc:`/api/system.link_analysis`,
  :doc:`/api/engines.statistical.patterns`.
- Blocks: :doc:`/blocks/eml`, :doc:`/blocks/clock_recovery`, :doc:`/blocks/index`.
- Examples: :ref:`sphx_glr_auto_examples_optics_plot_nrz_optical_reference.py`, :ref:`sphx_glr_auto_examples_optics_plot_optical_cdr.py`
  (a clock recovery on an optical link), :ref:`sphx_glr_auto_examples_guide_plot_guide_nrz_link.py` (the electrical link).
