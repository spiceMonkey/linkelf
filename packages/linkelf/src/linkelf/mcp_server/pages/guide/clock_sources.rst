Model a clock's jitter from its PLL, its supply and its clock path
==================================================================

A link's clock is made somewhere: a PLL multiplies a reference to the clock's frequency, a supply moves its oscillator and its
buffers, and a clock path carries it to the samplers as one, two or four phases, each a little off. Three modules model those
pieces from their circuits' values, each giving numbers in the units a link reads: a phase-noise profile at
the PLL's output, a timing spectrum and tones from the supply, and per-phase offsets, a duty-cycle distortion and a random jitter in
UI from the clock path. They are timing models: a link reads their numbers through a block, a PLL's output as a clock recovery's reference clock
(:class:`~linkelf.blocks.clock.base.ReferenceClock`, :doc:`receiver_clock`) or a transmitter's or a sampler's jitter sources, and a
clock path as the clock recovery's ``clock_path``. The example (:ref:`sphx_glr_auto_examples_guide_plot_guide_clock_sources.py`) builds all three from the
illustrative components of :mod:`linkelf.profiles.clock_components`. The function pages are :doc:`/api/core.noise.pll`,
:doc:`/api/core.noise.supply`, :doc:`/api/core.noise.clock_distribution` and :doc:`/api/profiles.clock_components`.

.. raw:: html

   <pre class="mermaid">
   flowchart LR
     R["reference&lt;br/&gt;point=reference"] -->|"N² |H|²"| O["PLL output&lt;br/&gt;point=output"]
     V["oscillator&lt;br/&gt;point=oscillator"] -->|"|1 - H|²"| O
     L["the loop's own noise&lt;br/&gt;pump, resistor, TDC,&lt;br/&gt;DCO word, divider"] --> O
     S["supply&lt;br/&gt;spectrum + tones"] -->|"PSRR"| RL["rail"]
     RL -->|"K_vdd, |1 - H|"| O
     RL -->|"K_d per stage"| P["clock path&lt;br/&gt;N phases"]
     O --> P
     P --> J["UI: offsets per phase,&lt;br/&gt;DCD, RJ, supply's jitter"]
   </pre>

The PLL
-------

:func:`~linkelf.core.noise.pll.pll_noise` takes the reference's profile (``point="reference"`` at f_ref), the free-running
oscillator's (``point="oscillator"`` at f_out), and a loop: a type-II charge-pump loop
(:class:`~linkelf.core.noise.pll.ChargePumpLoop`: I_cp, R, C1, an optional C2, K_vco, or
:meth:`~linkelf.core.noise.pll.ChargePumpLoop.from_natural_frequency`) or a digital one
(:class:`~linkelf.core.noise.pll.DigitalLoop`: a TDC or a bang-bang detector, a proportional-integral filter at f_ref, a DCO and its
word's dither, or :meth:`~linkelf.core.noise.pll.DigitalLoop.from_unity_gain`). The divider is integer, or fractional with a
MASH of order 2 or 3 whose fraction is busy (a first-order modulator is refused: on a constant fraction its error is spurs, not
noise); the oscillator's supply pushing is a :class:`~linkelf.core.noise.pll.VcoPushing`. Each source
reaches the output through its own transfer: the reference times N² and the loop's detector-side noise through the low-pass H, the
oscillator's own noise and the DCO word's through the high-pass 1 - H. The result, a :class:`~linkelf.core.noise.pll.PllNoise`, holds
the output profile (``point="output"``), each source's profile, H and 1 - H, the bandwidth and the peaking, and the spurs as tones,
apart from the random part. The charge-pump loop is modelled in continuous time; its detector acts once per reference period, so
:func:`~linkelf.core.noise.pll.pll_noise` refuses a loop that is not stable as that sampled loop
(:meth:`~linkelf.core.noise.pll.ChargePumpLoop.is_stable`, Gardner's limit) and warns
(:class:`~linkelf.core.noise.pll.PllModelWarning`) where its bandwidth passes a tenth of f_ref:

.. code-block:: python

   buck = supply_noise("buck_2p2mhz")
   rail = Rail(buck, regulator("on_chip_ldo"), name="clock rail")
   loop = ChargePumpLoop.from_natural_frequency(156.25e6, 170, i_cp_a=1e-3, k_vco_hz_per_v=2e9, natural_hz=1.6e6, damping=1.0)
   pll = pll_noise(loop, ref, vco, vco_supply=oscillator_pushing(rail))
   print(f"bandwidth {pll.bandwidth_hz / 1e6:.2f} MHz, peaking {pll.peaking_db:.2f} dB, sources {pll.sources}")
   b = pll.breakdown(1e4, 1e8)
   for name in pll.sources:
       print(f"  {name:12s} {b.rms[name] * 1e15:7.1f} fs  {b.share[name]:6.1%}  (10 kHz to 100 MHz)")
   print(f"  total        {b.total * 1e15:7.1f} fs")

An RJ figure means nothing without its band and its tracking, so :meth:`~linkelf.core.noise.pll.PllNoise.tracked_jitter` asks for
both: the band, and the error transfer of the clock recovery that will see the clock (``lambda f: 1.0`` to say there is none); the
spurs it returns as tones are those inside the band. A band from 0 Hz takes each source below its first point by its own rule, and
is refused where a source's jitter there is not finite (a density rising as 1/f or faster toward 0 Hz). One
radian of a clock at f_clk is f_baud / (2 pi f_clk) UI: 1 / (2 pi) at full rate, 1 / pi at half rate and 2 / pi at quarter rate.
The same seconds are the same UI at any rate; the same radians are not:

.. code-block:: python

   tracking = lambda f: reference_cru_transfer(f, 4e6).error   # noqa: E731
   tj = pll.tracked_jitter(100.0, f_b / 2, tracking, f_b, exclude=("vco supply",))     # the supply's part: with the clock path
   print(f"tracked RJ {tj.rj_ui * 1e3:.3f} mUI = {tj.rj_s * 1e15:.1f} fs")
   rad = pll.breakdown(100.0, f_b / 2, unit="rad", exclude=("vco supply",)).total
   print(f"untracked: {rad * 1e3:.3f} mrad of this half-rate clock = {rad / np.pi * 1e3:.3f} mUI; the same radians would be "
         f"{rad * 2 / np.pi * 1e3:.3f} mUI on a quarter-rate clock and {rad / (2 * np.pi) * 1e3:.3f} mUI on a full-rate one")

The digital loop's word reaches the DCO through a zero-order hold by default, which keeps its half period of delay; ``hold="gain"``
is the pure gain of the lecture the model follows (S. Palermo, ECEN 620, "Digital PLLs", Texas A&M University), kept so its
numbers reproduce, and with an integral path it describes the loop below f_ref / 2 only. A bang-bang detector's gain depends on the
jitter at its input; :func:`~linkelf.core.noise.pll.pll_noise` solves that operating point, takes the detector's remainder as white,
and warns where the jitter at its input is correlated from one reference edge to the next beyond
:data:`~linkelf.core.noise.pll.BANG_BANG_CORRELATION_LIMIT` (0.3): the output's density inside the band then reads low, by 1 dB at
0.35 and by several dB beyond 0.5 (:attr:`~linkelf.core.noise.pll.PllNoise.detector_correlation` gives it). The gallery's
:ref:`sphx_glr_auto_examples_noise_plot_pll_phase_noise.py` shows the lecture's digital design source by source.

The supply
----------

A supply is one :class:`~linkelf.core.noise.supply.SupplyNoise` object: a one-sided spectrum in V²/Hz and tones, a switching
regulator's ripple among them. A :class:`~linkelf.core.noise.supply.Rail` puts regulators between it and a domain, each a PSRR
against frequency (:class:`~linkelf.core.noise.supply.Regulator`). Every part on a supply references the same object, and
:func:`~linkelf.core.noise.supply.supply_jitter` adds their timing coherently: their sensitivities add as amplitudes, so two buffers
on one supply give twice one's jitter, not sqrt(2) times, and opposite sensitivities cancel. Two objects of equal values are two
independent supplies. Where the PLL's oscillator shares a rail with the clock path, give the PLL's
:meth:`~linkelf.core.noise.pll.PllNoise.supply_couplings` to the clock path and leave ``"vco supply"`` out of the PLL's own figures
(``exclude=``), so that supply is counted once.

The clock path
--------------

A :class:`~linkelf.core.noise.clock_distribution.ClockPathCircuit` is the clock's frequency and the symbol rate, the number of phases N (any
N >= 1; N f_clk is f_baud), the phase generator and the logic style (labels that set no value), the stages from the source to the
samplers (:class:`~linkelf.core.noise.clock_distribution.ClockStage`: swing, rise and fall times, a voltage noise or a white floor, a delay
per supply volt, a rise-fall mismatch, whether it inverts, its rail; :meth:`~linkelf.core.noise.clock_distribution.ClockStage.repeat` for n
identical stages), and the point of use: a threshold offset and its slopes, a static skew per phase, a corrector's residual and the
edge sampler's skew. :func:`~linkelf.core.noise.clock_distribution.clock_path_jitter` gives, in UI:

- one static offset per phase, UI k on phase k mod N, with their mean kept apart as a plain shift; at N = 2 the duty-cycle
  distortion, V_os (1 / S_r + 1 / S_f) from a threshold offset plus what the stages' mismatches leave (an even chain of identical
  inverters cancels them); each cause apart, and with a corrector its residual in place of all three;
- each phase's random jitter, sigma_v / S per crossing with S = 0.8 of the swing over the 10-90 % time for a linear edge and
  asin(0.8) = 0.927 of it for a sine's (``edge_shape="sine"``, a stage at the top of its bandwidth), the stages added in power;
- the supply's jitter, K_d² S_v and K_d A after the PSRR, coherent over the stages on one supply, untracked as every timing source
  is until a clock recovery reads it.

.. code-block:: python

   stages = (*clock_stage("cml").repeat(2), *clock_stage("cmos", rail=rail, name="inv").repeat(2))
   path = ClockPathCircuit(f_b / 2, f_b, n_phases=2, stages=stages, threshold_offset_v=5e-3, phase_skews_s=(0.2e-12, 0.0),
                           edge_sampler_skew_s=0.3e-12, logic="cmos")
   r = clock_path_jitter(path, extra_couplings=pll.supply_couplings())
   print(f"offsets {[round(v, 5) for v in r.offsets_ui]} UI about a mean of {r.mean_offset_ui:.5f} UI; DCD {r.dcd_ui:.5f} UI")
   print(f"stages' RJ {r.rj_ui * 1e3:.3f} mUI; edge sampler {r.edge_sampler_skew_ui:.4f} UI")
   print(f"supply's jitter {r.psij.rms_ui() * 1e3:.4f} mUI RMS, tone {r.psij.tones.tones[0][0] * 1e6:.3f} uUI peak at "
         f"{r.psij.tones.tones[0][1] / 1e6:.1f} MHz, from {list(r.psij.per_supply.values())[0][2]}")

The gallery's :ref:`sphx_glr_auto_examples_noise_plot_clock_path_circuit.py` runs a quarter-rate path with its static terms by
phase and the supply's jitter on one supply and on four. Not modelled yet: coupled aggressors as tones, jitter amplification in long
or lossy clock distribution, and slow temperature and voltage drift (:mod:`linkelf.core.noise.clock_distribution`).

The components
--------------

:mod:`linkelf.profiles.clock_components` reads ``packages/linkelf/src/linkelf/profiles/data/example_clock_components.json``: a
156.25 MHz crystal oscillator from a datasheet's typical table, an LC VCO measured at 27.3 GHz and scaled to 26.5625 GHz with its
supply pushing, a CML and a CMOS buffer stage whose edges are their clock's sine, a low-ripple buck converter's output (its noise
white over the band its datasheet states and rolled off beyond it, its ripple a tone), and a board and an on-chip regulator's PSRR.
Every value is marked as read from its source or as an interpolation, derivation or assumption with its rule, and every source is
cited; the values are illustrative. A PLL composed from the oscillator and the VCO through a 4 MHz loop gives about 114 fs over
10 kHz to 100 MHz, the order of published SerDes PLLs at this frequency.
