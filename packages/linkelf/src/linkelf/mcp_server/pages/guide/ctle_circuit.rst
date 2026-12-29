A CTLE from its circuit
=======================

A :doc:`Ctle </blocks/ctle>` is, by default, the family of IEEE 802.3 Eq. (93A-22): a zero, two poles and a DC gain per setting, with
no noise of its own and no swing limit. That is enough to equalize, but it says nothing of what a setting costs in noise or where the
stage runs out of current. The CTLE can be built from its circuit instead: a source-degenerated differential pair (or the
passive RC network, or a cascade of pairs), whose transfer, noise and compression are the circuit's. The example
(:ref:`sphx_glr_auto_examples_guide_plot_guide_ctle_circuit.py`) builds one illustrative pair, tunes it, prints its figures, and plots
its transfer, its output noise by source and its compression at two frequencies. The function pages are
:doc:`/api/core.signal.analog.ctle_circuit`, :doc:`/api/core.noise.devices` and :doc:`/api/blocks.analog`.

.. raw:: html

   <pre class="mermaid">
   flowchart LR
     IN["v_id"] --> LAW["pair law F&lt;br/&gt;(with a tail current)"]
     LAW -->|"i_d"| LOAD["load R_D, C_L"]
     LAW -->|"i_d / 2"| DEG["degeneration&lt;br/&gt;R_S, C_S"]
     DEG -->|"v_SD"| LAW
     LOAD --> OUT["v_od"]
     NS["its noise sources"] -->|"each through&lt;br/&gt;its own transfer"| OUT
   </pre>

The circuit
-----------

:class:`~linkelf.core.signal.analog.ctle_circuit.SourceDegeneratedCtle` takes the pair's g_m per side, R_S and C_S as the total values
between the two sources, R_D and C_L at each drain (C_L the output node's whole capacitance, with what the stage drives, counted
once), and an optional output resistance r_o (after S. Palermo, *Continuous-Time Linear Equalizers*, lecture 18 of ECEN 689, Texas
A&M, slides 11 to 15). With r_o infinite its exact transfer is the textbook's: a zero at 1 / (R_S C_S), a first pole 1 + g_m R_S / 2
times higher, a second pole at 1 / (R_D C_L), a DC gain g_m R_D / (1 + g_m R_S / 2) and an ideal peaking of 1 + g_m R_S / 2. The
actual peak falls short of that where the poles are close, 2.6 dB short here:

.. code-block:: python

   circuit = SourceDegeneratedCtle(g_m_s=20e-3, r_s_ohm=200.0, c_s_f=159.15e-15, r_d_ohm=250.0, c_l_f=15.9e-15, g_m_tail_s=10e-3)
   t = circuit.textbook()
   print(f"zero {t.f_zero_hz / 1e9:.3f} GHz, poles {t.f_pole1_hz / 1e9:.3f} and {t.f_pole2_hz / 1e9:.3f} GHz, "
         f"DC gain {20 * math.log10(t.dc_gain):.3f} dB, ideal peaking {20 * math.log10(t.ideal_peaking):.3f} dB, "
         f"actual {circuit.peaking_db:.3f} dB")

Any value may be a table, one entry per setting. A pair is usually tuned by R_S, with C_S keeping the zero: more degeneration lowers
the DC gain and raises the first pole, so the peaking grows. :meth:`Ctle.with_setting <linkelf.blocks.analog.Ctle.with_setting>` and
the :doc:`adaptation </blocks/ctle_adaptation>` move along the tables as along a family's:

.. code-block:: python

   tuned = SourceDegeneratedCtle(g_m_s=20e-3, r_s_ohm=(100.0, 200.0, 400.0), c_s_f=(318.3e-15, 159.15e-15, 79.58e-15), r_d_ohm=250.0,
                                 c_l_f=15.9e-15)
   for i in range(tuned.n_settings):
       s = tuned.at(i)
       print(f"setting {i}: R_S {s.r_s_ohm:.0f} ohm, DC gain {20 * math.log10(s.dc_gain):.3f} dB, peaking {s.peaking_db:.3f} dB")

:class:`~linkelf.core.signal.analog.ctle_circuit.PassiveRcCtle` is the passive network (slide 12): R1 with C1 in series and R2 with C2
in shunt, a DC gain R2 / (R1 + R2) and a high-frequency gain C1 / (C1 + C2). A
:class:`~linkelf.core.signal.analog.ctle_circuit.CtleCascade` of pairs counts each stage's input capacitance once, at the stage before
it; the first stage's input capacitance belongs to the section before the block (its ``input_port``).

The module's tests check the transfer against an independent nodal solve of the whole differential circuit to 1e-9, and the
textbook's figures exactly with r_o infinite.

Its noise, per source
---------------------

:func:`~linkelf.core.noise.devices.ctle_noise` gives each source's density at the output and at the input, and their totals
(:class:`~linkelf.core.noise.devices.CtleNoise`): the input pair's channel noise 4kTγg_m (with a 1/f corner if given), the
degeneration's 4kT / R_S, the tail current sources' 4kTγg_m,tail and the loads' 4kT / R_D, each through its own transfer. The input
pair's is flat when referred to the input; the others are not. The default tail is ideal (``g_m_tail_s`` 0, no noise).

.. code-block:: python

   f = np.linspace(0.0, 4 * 53.125e9, 8001)
   noise = ctle_noise(circuit, f)
   print({k: round(v, 3) for k, v in noise.shares().items()})
   print(f"output {math.sqrt(noise.output_variance_v2()['total']) * 1e3:.3f} mV RMS to {f[-1] / 1e9:.1f} GHz; input-referred "
         f"{math.sqrt(ctle_noise(circuit, [26.5625e9]).input_v2_per_hz[0]) * 1e9:.3f} nV/rtHz at f_b / 2")

The sum is K. Jung, Y. Lu and E. Alon's integrated output noise (*Power Analysis and Optimization for High-Speed I/O
Transceivers*, IEEE MWSCAS 2011, Equation (13)) exactly when the two poles are equal and the tail's g_m is the pair's, which is what
their closed form assumes; with an ideal tail the large-boost limit is (2kT / C_L)(1 + γA / 2) rather than their (2kT / C_L)(1 + γA), A the ideal
peak gain.

The block, its noise and its compression
----------------------------------------

:meth:`Ctle.from_source_degenerated <linkelf.blocks.analog.Ctle.from_source_degenerated>` (or
:meth:`~linkelf.blocks.analog.Ctle.from_passive_rc`) builds the block: its transfer is the circuit's, prewarped at f_b / 2 as the
family's is, and its noise is the circuit's, the block's own output-referred form. Any CTLE takes its own noise in three forms, as a
TIA does: ``noise_v_per_rthz``, a flat input-referred density; ``noise_input_v2_per_hz``, an input-referred spectrum; and
``noise_output_v2_per_hz``, an output-referred spectrum, which is what the circuit gives. Unlike a TIA's, a CTLE's noise is drawn by
the block itself: a time-domain run adds the input-referred forms at its input and the output-referred ones at its output, from the
block's own stream, and a walk weighs them at its output. Two forms on one CTLE warn
(:class:`~linkelf.blocks.analog.CtleNoiseDoubleCountWarning`), except an output spectrum beside a circuit, which is an output buffer's;
so does a voltage noise ``configure`` places at the CTLE's input or output beside its own.

From the system's response
--------------------------

A design is often given as the family's figures, not a circuit. :meth:`Ctle.from_response <linkelf.blocks.analog.Ctle.from_response>`
takes a setting's f_z, f_p1, f_p2 and g_DC, and the load capacitance C_L, and derives the pair whose transfer is exactly that
setting's: R_D = 1 / (2π f_p2 C_L), g_m = (f_p1 / f_z) / R_D, R_S = 2 (f_p1 / (g f_z) - 1) / g_m and C_S = 1 / (2π g
f_z R_S), with g = 10^(g_DC / 20). A table of g_DC moves R_S and C_S per setting and keeps g_m, R_D and C_L, so the noise of each
setting follows from the circuit. A setting whose first pole lies below its zero, f_p1 < g f_z, would need R_S below 0 and is
refused with that reason; at f_p1 = g f_z the pair has no degeneration.

.. code-block:: python

   derived = Ctle.from_response("ctle", tb, f_zero_hz=53.125e9 / 4, f_pole1_hz=53.125e9 / 4, f_pole2_hz=53.125e9,
                                dc_gain_db=np.arange(0.0, -12.5, -1.0), c_l_f=59.917e-15, index=11)
   at = derived.circuit.at(11)
   print(f"from the response: R_D {at.r_d_ohm:.1f} ohm, g_m {at.g_m_s * 1e3:.2f} mS, at g_DC {derived.dc_gain_db:.0f} dB R_S "
         f"{at.r_s_ohm:.1f} ohm and C_S {at.c_s_f * 1e15:.0f} fF, peaking {derived.peaking_db:.2f} dB")

Its switches, and a setting that moves
--------------------------------------

Two switches on the block turn the circuit's models on and off. ``circuit_noise=False`` draws and weighs none of the
circuit's noise: no spectrum or FIR is built, and a run is the same, to the bit, as the circuit at 0 K; it is what
:meth:`~linkelf.blocks.analog.Ctle.quiet` sets. It switches the circuit's noise only: the three forms' fields and the sources of
``noise`` are given apart from the circuit and are drawn whatever it says, each from the same draws whether the circuit's noise is
on or off. ``compression=False`` runs a circuit with a tail current
linear, with no loop to solve, so the statistical engine takes it; ``i_tail_a`` stays for its power figure, and a run is the same,
to the bit, as the circuit without it.

.. code-block:: python

   print(f"circuit_noise off: noise sources {[s.source_id for s in derived.quiet().linear([1e9]).noise]}; compression off: "
         f"compresses {Ctle('ctle', tb, circuit=big_circuit, compression=False).compresses}, power "
         f"{big_circuit.power_w(1.0) * 1e3:.0f} mW at 1 V")

When the setting moves, the block recomputes its circuit at the new setting: its transfer, its large-signal path and its own noise,
in both engines. :meth:`Ctle.with_setting <linkelf.blocks.analog.Ctle.with_setting>`, a Fixed adaptation and a search
build the block again. Under a Live adaptation the block draws, from the sample where a setting takes over, that setting's noise:
one white sequence shaped by the FIR of the setting in force, read at the output's own sample index, so a switch has no start-up and
the draws do not depend on how the run is cut into chunks: the noise switches as if the new setting had always been in force, while
the signal carries its filter's state across the switch. A Live setting on a pair that compresses is refused.

The pair's compression
----------------------

Given a tail current (``i_tail_a``), the pair limits its differential current to ±I_T by the square law (or ``law="tanh"``,
:class:`~linkelf.core.operators.transfer_curves.DifferentialPairLaw`). The law sits on the pair's current, inside the loop the
degeneration closes and before the load, and the block solves that loop over each chunk by Newton steps
(:func:`~linkelf.core.signal.analog.ctle_circuit.pair_output`; about a dozen passes for a pair degenerated up to
g_m R_S / 2 = 20 driven by a square wave into its limit, and tens, up to about 90, for a drive that changes level every UI on a
pair degenerated 50 to 2,000 times). Where C_S has bypassed the degeneration the pair sees the whole input,
so the high frequencies compress at a smaller input than DC, about 1 + g_m R_S / 2 times smaller:

.. code-block:: python

   big = SourceDegeneratedCtle(g_m_s=20e-3, r_s_ohm=200.0, c_s_f=159.15e-15, r_d_ohm=250.0, c_l_f=15.9e-15, i_tail_a=4e-3)
   fs = 1 / tb.dt_s
   sections = pair_sections(big, fs)
   amplitudes = np.geomspace(0.01, 1.0, 25)
   curves = {}
   for f_tone in (1e9, 20e9):
       n = int(round(12 / f_tone * fs))
       k = np.arange(n)
       fund = []
       for a in amplitudes:
           y, _, _ = pair_output(sections, a * np.sin(2 * np.pi * f_tone * k / fs))
           last = slice(n // 3, n)                                  # past the start
           ref = np.exp(-2j * np.pi * f_tone * k[last] / fs)
           fund.append(2 * abs(np.mean(y[last] * ref)))
       curves[f_tone] = np.asarray(fund)
       small = abs(big.h([f_tone])[0])
       one_db = amplitudes[np.argmax(curves[f_tone] < small * amplitudes * 10 ** (-1 / 20))]
       print(f"{f_tone / 1e9:g} GHz: small-signal gain {20 * math.log10(small):.2f} dB, 1 dB compression near {one_db * 1e3:.0f} mV peak")

Against a transient solve of the same half circuit's differential equations at three amplitudes and three frequencies, the block's
path is within the discretization's own error; a static curve on the small-signal current before the load is off by 0.05 % to 7.4 %.
A CTLE that compresses is a curve that is not linear: the
statistical engine refuses its link and names the block, and the time domain runs it (:doc:`time_domain`). The same circuit without
``i_tail_a`` is its small-signal transfer, which both engines take.

The system first, then its circuit
----------------------------------

A design usually starts at the system level: the family's response per setting, the capacitance the output drives, a noise and a
compression stated with where they came from. :meth:`Ctle.with_circuit <linkelf.blocks.analog.Ctle.with_circuit>` then derives a
topology from that response and loading, here the pair above, and hands over to it: the stated noise and curve are kept
in ``stated`` and compared, not run, where the circuit models them, and stay in the run, said by a
:class:`~linkelf.warn.NotFromCircuitWarning`, where it does not. :meth:`Ctle.figures <linkelf.blocks.analog.Ctle.figures>` lists the
circuit's values per setting, each given or derived, with its swing, power and 1 dB point beside the stated figures. A topology is
reached only through :class:`~linkelf.core.signal.analog.ctle_contract.CtleCircuit`, so a class of one's own that meets it runs in
the block with no edit. The example :doc:`/auto_examples/plot_system_then_circuit` walks through one CTLE
and one TIA.

The designs' CTLE at its circuit level
--------------------------------------

The package's design profiles (the optical NRZ link, the 100G PAM4 pluggable, the SiPh pluggable and the electrical NRZ link) state
their CTLE at its system level and hold beside its response the rows of its circuit level: ``ctle_topology`` (None by default, the
system level; ``"source_degenerated"``, the pair above), ``ctle_loading_c_f`` (the capacitance at the CTLE's output node, by default
the one with which a 50 ohm drain puts the second pole at f_p2), ``ctle_v_star_v``, ``ctle_gamma`` and ``ctle_f_t_hz`` (the input
devices; illustrative values, V* 0.3 V by default) and the switches ``ctle_circuit_noise`` and ``ctle_circuit_compression``. Each
profile also names a device table for its receive side, ``rx_device_table`` (``example_finfet``; :doc:`device_tables`), whose figures
the pair's devices take; ``ctle_gamma`` and ``ctle_f_t_hz`` are read where no table is named (``rx_device_table=None``). Each builder
derives the pair from its CTLE's response and that loading when the profile names the topology:

.. code-block:: python

   p = pam4_pluggable_profile(ctle_topology="source_degenerated")
   conf = configure(build_link(p), p)
   f_z = 53.125e9 / 4
   fig_design = conf.link.blocks["ctle"].figures(supply_v=1.0, tone_hz=(f_z,))
   names = {n.split(" at ")[0]: n for n in fig_design.names}
   for i in (0, 6, 12):
       print(f"g_DC {i - 12:+d} dB: tail {fig_design['i_tail_a'].value[i] * 1e3:.2f} mA, "
             f"power {fig_design['power_w'].value[i] * 1e3:.2f} mW, "
             f"input noise {fig_design['input_noise_rms_v'].value[i] * 1e3:.3f} mV rms, "
             f"1 dB point at f_z {fig_design[names['input_1db_v']].value[i] * 1e3:.0f} mV")

The electrical NRZ link's search and figure are the statistical engine's, which refuses a CTLE that compresses, and its profile states
the receiver's noise at the CTLE's input already (Table 93-8's eta_0), so its two switches are off by default: its circuit level
changes only where its transfer comes from, the same response. A signal past the pair's 1 dB point at its own setting overloads
the receiver: the pair's swing is V* f_p1 / f_z, so its tail current is set for the largest signal the CTLE is given, and a TIA's
gain control holds that signal in range.
