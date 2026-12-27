The receiver's clock: three modes
=================================

A receiver's clock recovery (:class:`~linkelf.blocks.clock.digital.DigitalCdr`, through its contract
:class:`~linkelf.blocks.clock.base.ClockRecovery`) can move its sampler in three ways in a time-domain run, chosen by one field,
``mode``. The link, its blocks and its seeds stay the same; only how the clock is computed changes.
The example (:ref:`sphx_glr_auto_examples_guide_plot_guide_receiver_clock.py`) runs one link in all three. The function pages are
:doc:`/api/blocks.clock.digital` and :doc:`/api/blocks.clock.base`; the block page is :doc:`/blocks/digital_cdr`.

.. raw:: html

   <pre class="mermaid">
   flowchart LR
     T["transmitter&lt;br/&gt;its jitter: the data's timing"] -->|"followed through H"| S["sampler"]
     R["reference clock,&lt;br/&gt;clock path, sampler's own"] -->|"left through 1 - H"| S
     C["clock recovery&lt;br/&gt;mode: live, locked or stated"] --> S
   </pre>

The three modes
---------------

- **Live** (``mode="live"``, the default): the loop runs on its own decisions, UI by UI: its detector, its averaging over an update,
  its integral, its latency, its interpolator's rounding and its registers. It acquires, slews, hunts and slips as the hardware
  would. Use it for acquisition, a drift, a jitter tolerance or a stressed-input test, and wherever the loop's large-signal
  behaviour matters.
- **Locked** (``mode="locked"``): the loop's linear model at its lock. The run steps the same loop arithmetic, with the detector
  replaced by its slope at the lock plus its own noise about that slope (white, of the variance the statistical engine's operating
  point gives). The slope and the lock come from the detector's S-curve on the link (``lock_from="measure"``, the default) or from
  ``pd_gain`` and ``phase0_ui`` (``lock_from="given"``). Each jitter is drawn from its own realization, as the live loop sees it:
  the transmitter's is followed through the loop's transfer H(f), and every clock inside the loop (the reference clock, the clock
  path, the sampler's own jitter) is left through 1 - H(f), a white jitter, a spectrum and a tone alike. It starts at its lock, so a
  count needs no acquisition, and the clock's figures are those of the loop's model; it has no slew limit and no slip, and a run
  warns where a tone or a drift takes the loop past what the model holds (:class:`~linkelf.blocks.clock.base.LockedClockWarning`).
  It is refused on a Mueller-Muller detector and a vote, and where the loop would hunt or slip. Use it for a link's error ratio at
  its operating point, a study over the receiver's settings, or the effect of a clock's spectrum.
- **Stated** (``mode="stated"``): the same stepping at the loop's design, with no noise of its own, no rounding and no registers:
  the clock's jitter is only what is stated (the reference clock's, the clock path's and the sampler's, through 1 - H(f)), and the
  data's timing is followed through H(f). Use it to see what the stated jitter alone costs.

The reference clock
-------------------

The clock the interpolator takes is a :class:`~linkelf.blocks.clock.base.ReferenceClock` on the clock recovery
(``reference_clock=``): a random jitter (``rj_ui``), a dual-Dirac (``dd_ui``) and a phase noise (``phase_noise``: a phase-noise
profile, a PLL's output from :func:`~linkelf.core.noise.pll.pll_noise`, or a timing spectrum), its spurs as tones. It acts inside the
loop, in every mode, so the loop follows its slow part. The statistical engine takes it on the sampler the loop times, as it takes
the clock path's (:doc:`clock_sources` builds a PLL's output and a clock path from their circuits).

.. code-block:: python

   def link_in(mode):
       with warnings.catch_warnings():
           warnings.simplefilter("ignore")                       # the tone beside the RJ is the stress applied
           tx = PamTransmitter("tx", tb, n_levels=2, jitter_rj_ui=sigma, jitter_mode="edge",
                               jitter_extra=(PeriodicJitter(((0.01, bw),)),))
       box = ConvolutionFIR("ch", np.ones(m) / m, tb, m)
       pulse = np.convolve(tx.symbol_response(), box.taps)
       peak = int(np.argmax(pulse))
       smp = Sampler("sampler", tb, phase_samples=peak, timing_input=True, max_offset_ui=0.6, edge_samples=True)
       link = Link.chain(tx, box, smp, DecisionFeedback("dfe", pulse[peak] * np.array([-1.0, 1.0]), tb, taps=()))
       link.blocks["cdr"] = DigitalCdr("cdr", tb, kp=kp, ki=ki, detector="bb", update_ui=4, latency_ui=16, pd_gain=k0, n_levels=2,
                                       decision_delay_ui=0, reference_clock=ReferenceClock(rj_ui=0.005), mode=mode,
                                       lock_from="given")
       link.add_route("cdr", "sampler", "timing", 16)
       return link

What a locked run reports
-------------------------

A locked or stated run reports its model in ``values["loops"][name]["locked"]``: the lock and the gain (the S-curve's and the closed
loop's at its operating point), the bandwidth and peaking, the slew bound at the link's transition density, the detector's own
noise, and each jitter term with its size, the transfer it goes through and what the loop leaves of it:

.. code-block:: python

   r = TimeDomainEngine().run(configure(link_in("locked"), nrz), Stimulus("random"), 5_000, mode="closed_loop", seed=1)
   for t in r.values["loops"]["cdr"]["locked"]["terms"]:
       print(f"{t['source']:>28}: {t['size_ui']:.4f} UI through {t['transfer']}, {t['left_ui']:.4f} UI left")

On the clock-recovery bench's ideal link the locked mode's RMS at the sampler is within 5 % of the live loop's and of the closed form (the
tutorial's 0.0078 UI), and a tone on the transmitter is followed within 5 % of the live loop across the bandwidth.
