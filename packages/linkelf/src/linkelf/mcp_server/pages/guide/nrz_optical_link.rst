Run the optical NRZ reference link
==================================

The optical NRZ reference link is a design run end to end in the time-domain engine: NRZ at 64 GBd from an EML at 1310 nm over 10 km of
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

.. code-block:: python

   profile = nrz_optical_reference_profile()
   narrow = profile.apply(design_profile("narrow search", limits={"g_DC": (0.0, 0.0)}))
   conf = configure(build_link(narrow), narrow)

Build and configure it
----------------------

:func:`~linkelf.system.build.build_link` builds the link the profile describes, its blocks under the
electrical link's names where they are its blocks (``tx``, ``ctle``, ``sampler``, ``dfe``, ``cdr``), so the loop is wired as there:
``tx``, ``eml``, ``fiber``, ``connections``, ``pd``, ``tia``, ``ac``, ``ctle``, ``sampler``, ``dfe`` and the loop. Its electrical
joins, the transmitter to the EML and the TIA to the receiver, are direct in the reference design; the profile's
``tx_channel_sparams`` and ``rx_channel_sparams`` give either one Touchstone files, cascaded in order (:doc:`sparameter_sections`). The TIA's noise
is a current at its input, so a configure places it through the transimpedance: the profile names the TIA as a block its noise
goes through (``noise_through``), and :func:`~linkelf.system.config.configure` takes the TIA's transfer from the link. A run's
``values["power"]`` gives the launch's and the received levels in closed form: on the design, -4.0 dBm of OMA and -4.2 dBm of
average power at the photodiode.

A run starts from rest, and the AC coupling takes the photocurrent's mean out over its time constant; until it has, the slicer
decides one level, from which a loop on its own decisions can run away. So the loop and the DFE train on the symbols sent
(``train_ui``) over the coupling's first eight time constants, 40,744 UI at 64 GBd, as a receiver acquires before it carries data;
the time domain counts from 20,000 UI after that.

Run it in the time domain
-------------------------

The EML's curve and the photodiode's square law are not linear, so no pulse describes the link: the statistical engine refuses it,
naming those blocks, and the design runs in the time-domain engine (:doc:`time_domain`), which runs each block's filter and then its
curve on the signal and its noise. :func:`~linkelf.system.run.run_system` runs the configured link and reports against the target,
and :func:`~linkelf.system.link_analysis.optical_sensitivity` adds the received power at which the link meets it:

.. code-block:: python

   run = optical_sensitivity(conf)                     # the time domain by default
   v = run.values
   s = v["sensitivity"]
   e = v["extrapolation"]

**The search.** With no optimizer, the profile's search counts every CTLE setting of its 13 at one stressed point, where errors are
countable (the target, 1e-12, is not), and keeps the one with the fewest errors, a tie going to the lower peaking. At each setting
the sampler is put at the peak of the link's small-signal pulse (two noiseless time-domain passes of a small swing) and the DFE fitted
to a noiseless time-domain pass of random symbols (the decision samples by least squares on the symbols: the eye's centre, its half
height b_0 and the post-cursors, the taps b_j / b_0 an adapting DFE converges to). The stressed point starts where the setting
nearest -6 dB of DC gain, 4.36 dB of peaking (g_DC -6 dB), counts 1e-4, the laser's power lowered and the receiver's levels with it:
4.34 dB of extra loss. Every setting is counted there on the same symbols and noise; the best held a single error, so the point moved
to where it counts 1e-4, 6.20 dB, and every setting was counted again, 1,499,983 bits each. The counts fall with the peaking, from
18,457 errors at 10.13 dB of peaking (g_DC -12 dB) to 150 with none (g_DC 0 dB), which the search keeps: the DFE, on its own
decisions, makes a strongly peaked link's noise and its own errors worse than the post-cursors that peaking takes off. The pick is
made where the link is short of light, so it is a choice for the receiver's sensitivity, not for the bit error ratio at the design
point, which no count there can rank; the search's ``choice`` gives the best's errors (100 is a target the counts are sized for,
and the run warns where the best holds fewer) and the settings whose counts lie within the count's own spread of the best's: here
the best alone, the next setting's 281 errors well outside it. Then the loop:
its lock and its detector's gain from the time domain's S-curve with the loop open, on the DFE's own decisions (lock +0.036 UI, gain
4.59 per UI), the loop set to run at its designed bandwidth from its lock, and the DFE fitted again there. The search takes some
six minutes at 32 samples per UI, the whole run with its extrapolation some eight.

**The report.** The design point is a closed-loop run of PRBS31 counted after the training: on the design, 0 errors in 999,982 bits,
which states its bound, "BER below 4.6e-06 at 99 %" (the one-sided bound its verdict takes), and no ratio below it. The target lies
far below any count, so the verdict is read by extrapolation (``extrapolation``, labelled so wherever it is shown): the received
power at which the count reads 1e-3, 3e-4 and 1e-4, each found by counts long enough for 100 errors there (on the design 137, 136 and
142 errors, 8.56, 7.98 and 7.53 dB below the design's power), and the straight line of the Q factor against the received power on a
linear scale through those three points, extended to the target's Q. It reaches 1e-12 at 4.24 dB below the design's power: the power
margin, 3.89 to 4.60 dB at 99 %. The interval is the line's from its points' counts (the fit's covariance; on counts drawn about a Q
proportional to the power it held the true margin in 99.6 % of 2,000 repeats), and the verdict is a pass where it lies above 0 dB, a
fail where it lies below and not proven where it holds 0: here a pass. On four other seeds the margin reads 4.34 to 4.44 dB, and at
16, 64 and 128 samples per UI between 3.98 and 4.45 dB, with no trend in the grid. The receiver's sensitivity is the received power
there, -8.41 dBm of average power (-8.24 dBm of OMA), against the design's -4.2 dBm. Q is linear in the received power where the
receiver's own noise sets it (the TIA's here); the laser's relative noise and the photodiode's shot noise grow with the light, so Q
bends below the line at high power and the extrapolation reads optimistic, by more the further it reaches. The interval does not hold
that bend, so it was measured once, by a count where the line reads 1e-6, 6.23 dB below the design's power: 184 errors in 150 million
bits, 1.23e-6 (99 %: 1.00e-6 to 1.48e-6). The line is optimistic there by 0.05 dB (99 %: 0.00 to 0.09 dB), and a line through the
four counted points reads the margin 0.07 dB lower (99 %: 4.08 to 4.27 dB), the verdict the same. The run also gives the lock and the
wander (+0.036 UI, 0.0078 UI RMS), the bursts, and second, the COM-style margin (the slicer's, at 1e-4), read from the count's own
samples at the slicer: each level's distance to the threshold over the distance its histogram's tail reaches at 1e-4 of its samples,
6.37 dB on the design.

The known answers
-----------------

Each is a test of the package's own, run in the time domain:

- **Back to back**, no fiber, a linear EML curve with no chirp, wide bandwidths (a TIA pole at twice the rate, the sampler late in
  the UI), the TIA's white noise alone: the bit error ratio is Q(R OMA / (2 sigma)), sigma the TIA's input-referred current over its
  noise bandwidth. That bandwidth is the TIA's pole as the run discretizes it (144.4 GHz for a pole at 128 GHz on 16 samples per UI,
  where the analytic pole cut at the grid's Nyquist frequency would give 169.7 GHz). The time domain's count holds it inside its
  two-sided 99 % interval at 1e-3 and 1e-4. The back-to-back link leaves out the AC coupling, whose baseline wander (1 % of the level)
  is not the TIA's noise.
- **With shot noise**, level by level: sigma_k^2 = sigma_th^2 + 2 q I_k B, and the ratio at the best threshold D,
  1/2 [Q((I_1 - D) / sigma_1) + Q((D - I_0) / sigma_0)], counted inside its interval at 1e-3 and 1e-4, and at 1e-3 with 21 dB of
  connections, where the shot noise is about half the noise.
- **The fiber**: the photocurrent's small-signal pulse through 10 km is the back-to-back pulse shaped by the intensity response
  cos(theta) - alpha sin(theta) (:func:`~linkelf.core.signal.optical.fiber.dispersion_intensity_response`) and the fiber's loss, at
  the design's dispersion and chirp and at 4 ps/(nm km), where the response's first notch falls near f_b / 2, within 2e-4 of the
  pulse's peak (the method's own limit, the small-signal pulse's second order in its swing, about 1e-4).
- **The power**: with the TIA's noise alone, the received OMA at a ratio is the same whatever the fiber's loss, so the launch's moves
  dB for dB with it, and moves dB for dB against the responsivity.

The transmitter's jitter and the clock recovery
-----------------------------------------------

The time domain moves the drive before the EML, each symbol by its own offset. The design's transmitter moves its edges (its
builder's transmitter in ``jitter_mode="edge"``), as an EML's driver moves its two-level waveform: an isolated bit is shortened or
lengthened by its two edges' offsets, and the drive keeps its two levels. Whole pulses (``jitter_mode="pulse"`` on the transmitter,
the electrical link's and the standard's model) stay available: each symbol's one-UI pulse moved, so neighbours overlap or leave a
gap and the drive takes 0 and +-2A there, which the EML's curve maps past its swing. At the design point the transmitter's jitter alone (every other noise off, the loop
held at its lock) puts 3.3 % of the eye's outer distance as noise at the slicer under edges and 2.2 % under whole pulses, 1.48 times
less.

:func:`~linkelf.system.link_analysis.link_jitter_transfer` and :func:`~linkelf.system.link_analysis.link_jitter_tolerance` take the
optical link in the time domain (the statistical engine refuses it, as it refuses the run): their runs need a settling past the
loop's training (``settle_ui``, ``skip_ui``), and their sinusoid moves the symbols under the transmitter's own mode, which the
tolerance's curve names (``jitter_mode``). On the design at its settings, the transfer measured with a sinusoid of 0.02 UI peak
(four seeds, from 1 to 100 MHz) peaks 1.38 dB at 2.5 MHz and falls through -3 dB at 9.1 MHz, against the loop's designed 10 MHz.
The tolerance at 1e-4, on the DFE's own decisions, at the illustrative mask's corner times 1/8, 1/2, 1 and 4 (4.8 to 154 MHz), is
0.64 UI peak to peak at the lowest and 0.62 UI above it: inside the mask from 19 MHz up, by 9.8 dB and more, and 1.9 dB short of its
0.8 UI at 4.8 MHz. The mask is illustrative, and the link is judged by its bit error ratio alone.

Further
-------

- Function pages: :doc:`/api/profiles.nrz_reference`, :doc:`/api/system.build`, :doc:`/api/system.link_analysis`,
  :doc:`/api/engines.timedomain.engine`, :doc:`/api/engines.timedomain.s_curve`.
- Blocks: :doc:`/blocks/eml`, :doc:`/blocks/clock_recovery`, :doc:`/blocks/index`.
- Examples: :ref:`sphx_glr_auto_examples_optics_plot_nrz_optical_reference.py`, :ref:`sphx_glr_auto_examples_optics_plot_optical_cdr.py`
  (a clock recovery on an optical link), :ref:`sphx_glr_auto_examples_guide_plot_guide_nrz_link.py` (the electrical link).
