A TIA from its circuit
======================

A :doc:`Tia </blocks/tia>` is, by default, a gain and one pole with a flat input-referred noise. That is enough to shape the signal
and the optical noise that reaches it as a current (a laser's RIN and a photodiode's shot noise pass the TIA's transfer as the signal
does), but it says nothing of where the TIA's own noise comes from or how it rises with frequency. Two things say it: the TIA's
own noise in three forms, and a shunt-feedback TIA built from its circuit, whose noise is computed from its sources,
each through its own transfer to the output. The example (:ref:`sphx_glr_auto_examples_guide_plot_guide_tia_circuit.py`) builds one
illustrative circuit, prints its figures, and plots its transimpedance and its output noise by source. The function pages are
:doc:`/api/core.signal.analog.tia_circuit` and :doc:`/api/blocks.analog`.

.. raw:: html

   <pre class="mermaid">
   flowchart LR
     RIN["laser RIN&lt;br/&gt;(current)"] -->|"|Z_T|²"| OUT["output noise"]
     SHOT["photodiode shot&lt;br/&gt;(current)"] -->|"|Z_T|²"| OUT
     RF["4kT / R_F"] -->|"|Z_T|²"| OUT
     IN["i_n, 2qI_G"] -->|"|Z_T|²"| OUT
     EN["e_n, 1/f corner"] -->|"|Z_T|² |Y_F + jωC_T|²"| OUT
     EO["output stage e_o"] -->|"|Z_T|² |Y_F + jωC_T|² / |A|²"| OUT
   </pre>

The circuit
-----------

:class:`~linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia` takes an amplifier of DC gain A0 with one pole at f_A, a feedback
resistor R_F with an optional capacitor C_F, and the capacitance at the summing node, C_T = C_pd + C_in, the photodiode's given
explicitly. Its transimpedance is second order: R_T = R_F A0 / (A0 + 1) at DC, a natural frequency f0, a Q and an exact -3 dB
frequency (after S. Palermo, *Transimpedance Amplifiers (TIAs)*, lecture 5 of ECEN 689, Texas A&M, and X. Ramus,
*Transimpedance Considerations for High-Speed Amplifiers*, Texas Instruments SBOA122).
:func:`~linkelf.core.signal.analog.tia_circuit.feedback_capacitance_for_q` gives the C_F of a chosen Q, 1/sqrt(2) for a maximally flat
response:

.. code-block:: python

   circuit = ShuntFeedbackTia(400.0, 8.0, 45e9, c_pd_f=60e-15, c_in_f=40e-15, c_f_f=2e-15, e_n_v_per_rthz=0.58e-9,
                              i_n_a_per_rthz=2e-12, e_out_v_per_rthz=1e-9)
   print(f"R_T {circuit.dc_transimpedance_ohm:.1f} ohm, f0 {circuit.natural_frequency_hz / 1e9:.2f} GHz, Q {circuit.q:.3f}, "
         f"-3 dB at {circuit.bandwidth_hz / 1e9:.2f} GHz, peaking {circuit.peaking_db:.4f} dB, R_in {circuit.input_resistance_ohm:.1f} ohm")
   c_f = feedback_capacitance_for_q(2 ** -0.5, r_f_ohm=400.0, a0=8.0, f_a_hz=45e9, c_t_f=circuit.c_t_f)
   print(f"C_F for Q = 0.7071: {c_f * 1e15:.3f} fF")

The module's own tests check its transimpedance and every source's output density against an independent nodal solve to 1e-9, and
its worked example is the application note's: an amplifier at 310 kΩ on 200 pF of source capacitance, its bandwidth (2.1 and 2 MHz)
and its noise averaged over 1.4 MHz (3 and 5 pA/√Hz) reproduced within the note's rounding.

Its noise, per source
---------------------

The circuit's transfer is in :mod:`linkelf.core.signal.analog.tia_circuit` and its noise in :mod:`linkelf.core.noise.devices`, as
the VGA's are. :func:`~linkelf.core.noise.devices.tia_noise` gives each source's density at the output and at the
input, and their totals (:class:`~linkelf.core.noise.devices.TiaNoise`): R_F's 4kT/R_F and the amplifier's input current
(with a gate or bias current's shot noise) through abs(Z_T)²; the amplifier's input voltage e_n (with a 1/f corner) through
abs(Z_T)² abs(Y_F + jωC_T)², which rises as f² with C_T, the e_n C_T noise that sets a fast TIA's floor; an output stage's noise,
inside the loop, through that over abs(A)². The input-referred spectrum is their sum over abs(Z_T)², and the noise a receiver quotes is
the output's RMS over R_T, or that over the root of the bandwidth:

.. code-block:: python

   f = np.linspace(0.0, 2 * circuit.bandwidth_hz, 4001)
   noise = tia_noise(circuit, f)
   rms_in = np.sqrt(noise.output_variance_v2()["total"]) / circuit.dc_transimpedance_ohm
   print({k: round(v, 3) for k, v in noise.shares().items()})
   print(f"input-referred: {rms_in * 1e6:.2f} uA RMS, {rms_in / np.sqrt(circuit.bandwidth_hz) * 1e12:.2f} pA/rtHz averaged")

The block and its three noise forms
-----------------------------------

:meth:`Tia.from_shunt_feedback <linkelf.blocks.analog.Tia.from_shunt_feedback>` builds the block: its transfer is the circuit's
Z_T, run by the bilinear transform as the pole is, and its noise is the circuit's, output-referred, the source ``<name>.output_noise``
placed after the block. Any TIA takes its own noise in one of three forms: ``noise_a_per_rthz``, a flat input-referred spectral
density (the simple model, as before); ``noise_input_a2_per_hz``, an input-referred spectrum referred through the TIA's own transfer;
and ``noise_output_v2_per_hz``, an output-referred spectrum added as given, which is what the circuit gives. Two forms on one TIA, or
a form beside another voltage noise declared at its output, warn
(:class:`~linkelf.blocks.analog.TiaNoiseDoubleCountWarning`): each is placed and added, so keep one. An output spectrum beside a
circuit is not warned: it is an output buffer's, outside the circuit's loop.

A data sheet's noise figure is often the averaged input-referred density, the RMS noise over the square root of the -3 dB bandwidth,
not the spectral density ``noise_a_per_rthz`` takes: applied flat, it reads the RMS noise 1.25 times high through one pole and 1.054
times through a second-order Butterworth response (:doc:`/blocks/tia`, "form 1's convention"). A circuit takes such a figure as
itself: ``averaged_noise_a_per_rthz`` with ``quoted_source``, the source the figure was quoted with, calibrates the amplifier's e_n so
that the circuit with that source averages to the figure, and the noise it then gives with the
link's own front end is the circuit's, not a flat density.

The average is the textbook's: the output noise's RMS over the whole response, every frequency through the loop and
its output buffer, divided by the midband transimpedance Z_T and by the square root of the whole response's -3 dB bandwidth,

.. math::

   i_\mathrm{avg} = \frac{1}{Z_T \sqrt{\mathrm{BW}}} \sqrt{\int_0^\infty S_\mathrm{out}(f)\, df}.

The integral is bounded by the output buffer's pole: a real TIA's output stage band-limits it, and without one the loop's own noise
runs on well past the bandwidth, a tail a calibration to the average would take from the band the receiver uses. What the pole bounds
is that far tail: on the 100G pluggable with its quoted source, the share of the averaged variance above 3 BW falls from 28 % with no
pole to 8 % with the pole at 1.5 BW, and above 5 BW from 17 % to 2 % (on the 200G design, 25 % to 7 % and 15 % to 2 %). Most of the
average still lies above the bandwidth itself (68 % and 62 % with the pole), so the figure is not an in-band density: the flat input
density that gives the same output noise from 0 to the Nyquist frequency is 14.0 pA/√Hz on the 100G pluggable (quoted 30 pA/√Hz)
and 10.1 pA/√Hz on the 200G design (quoted 16), each with its quoted source (``share_of_average_above`` and
``noise_figures_named``).
:meth:`Tia.from_response <linkelf.blocks.analog.Tia.from_response>` therefore gives the buffer a pole at 1.5 times the quoted
bandwidth by default (``buffer_pole_ratio``) and solves the loop under it, so the loop times the pole is the quoted
response: its -3 dB point the quoted bandwidth, the loop's Q as given (for a Butterworth loop its natural frequency rises by 1.27).
The calibration runs through the same whole response. ``buffer_pole_ratio=None`` gives the loop alone, the earlier form, to the bit.

The ratio is an assumption: a data sheet seldom states its output stage's pole, and the calibrated e_n hangs on it. On the 100G
pluggable e_n is 1.241, 1.253 and 1.219 nV/√Hz with the pole at 1.5, 2 and 3 times the bandwidth (1.041 with none), on the 200G
design 0.622, 0.628 and 0.611 nV/√Hz (0.521). Each design run at its own CTLE with the receiver solved at its own power, the power
margin moves by at most +0.12 dB on the 100G design (10.97, 10.99 and 11.09 dB) and 0.04 dB on the 200G design (10.38, 10.42 and
10.35 dB) between ratios 1.5 and 3, inside the counted intervals of about ±0.1 to 0.2 dB; with no pole it reads 0.72 and 0.35 dB
higher (``pole_ratios_own``; at the CTLE of the
designs' previous figures, ``pole_ratios``, the 100G design moves by +0.15 dB and the 200G design's ratios 2 and 3 agree to 0.001
dB). The ratio's uncertainty is so about a tenth of a dB of power margin, smaller than the pole's own step from none to 1.5.

.. code-block:: python

   tia = Tia.from_shunt_feedback("tia", tb, r_f_ohm=400.0, a0=8.0, f_a_hz=45e9, c_pd_f=60e-15, c_in_f=40e-15, c_f_f=2e-15,
                                 e_n_v_per_rthz=0.58e-9, i_n_a_per_rthz=2e-12, e_out_v_per_rthz=1e-9)
   placed = place_noise(Link.chain(tia), NS.NoiseSet(blocks=(tia.block_noise(),)))
   print(placed.record[0]["source_id"], "at", placed.record[0]["node"], "->", list(placed.link.through))

A measured TIA (``sparams``) takes forms 1 and 2 through its actual transfer, its network section's from the photocurrent's source to
the section's load, and the noise joins after the section (:doc:`/blocks/tia`).

The source the circuit holds for
--------------------------------

The circuit's Z_T and its noise gains hold for a high-impedance current source at its summing node with every capacitance there in
C_T: the photodiode at the TIA's pin, nothing between. A link refuses a circuit TIA, whatever its ``c_pd_f``, at the end of a network
section that is not that source: pieces between the source and the TIA, a source that is not a Norton port of at least 100 R_F with
no capacitance and no file, or a load with a capacitance, a file or more than 1 % of the source's resistance. Moving a capacitance out
of the circuit into the section is not a remedy, since the circuit's noise gain then leaves it out. A package, bond wires or an
electrical 50 ohm source in front of the TIA is a source admittance: refer the circuit to its pin. The :doc:`Photodetector
</blocks/photodetector>` before it should keep only its transit time (``transit_time_s``); in its lumped form its pole holds its RC
too, and the link warns (:class:`~linkelf.blocks.optical.FrontEndDoubleCountWarning`).

Referred to its pin
-------------------

``Tia.from_shunt_feedback(..., port="tia_in")`` builds the circuit with no photodiode capacitance and gives the block its own input
port, the circuit's input impedance Z_in(f). The section before it, the photodiode's own circuit as its
port (:meth:`Photodetector.output_circuit <linkelf.blocks.optical.Photodetector.output_circuit>`, its C_PD and R_sh), bond wires per
leg, pads, packages and their files, ends in what the TIA presents, and the block's transfer, Z_T,pin = A Z_in from the current into
its pin, takes the photocurrent the section delivers: the whole is the circuit's nodal solution. The link gives the block what its pin
sees, and its noise is the circuit's with that source impedance (the amplifier's input voltage noise correlated through it) and the
source side's thermal noise by Bosma's noise waves. An output buffer (``buffer_gain``, ``buffer_bandwidth_hz``,
``buffer_e_n_v_per_rthz``) follows the loop; a stated figure (``noise_a_per_rthz``) replaces the circuit's own sources, a current into
the pin with no source dependence (0 a noiseless TIA); a data sheet's averaged figure calibrates them instead
(``averaged_noise_a_per_rthz`` with ``quoted_source``). Where a piece before the pin is read from a file whose data end below the
TIA's noise grid, the side beyond the data is each file's data extended by the section's rules, a source port read
from a file continued as its admittance (a conductance and a capacitance, exact for a photodiode's port); where the data end below
the front end's -3 dB point or a resonance the link warns (:class:`~linkelf.blocks.network.FrontEndBeyondDataWarning`): the 100G
pluggable's bond read to 60 GHz puts the TIA's noise density 93 % off at 70 GHz, near the bond's resonance with C_pd, and its
variance 2.6 % low. ``Tia.from_response``
builds the circuit from its response, the transimpedance, the bandwidth and Q, and its loading, the summing node's C_T (the source the
figures are quoted with and the amplifier's input), its R_F, A0 and f_A in closed form, under its buffer's pole;
the two pluggable designs build theirs so, and the profiles hold the derived values as derived rows, with the pole's
ratio a row of its own (``tia_buffer_pole_ratio``).

The one-pole stand-in
---------------------

Where no circuit is given, a gain and one pole stands in, and for the noise that passes it (RIN, shot noise, a flat input density)
its error is one figure: for a white input current at the same DC transimpedance and -3 dB bandwidth, a pole's noise bandwidth is
π/2 times the bandwidth and a Butterworth circuit's 1.11 times, so the pole reads the output's noise variance sqrt(2) high in
continuous time, less on a run's grid, where the bilinear transform cuts the pole's slow tail at fs / 2:

.. code-block:: python

   one_pole = Tia("one_pole", tb, circuit.dc_transimpedance_ohm, circuit.bandwidth_hz)
   g = np.linspace(0.0, 0.5 / tb.dt_s, 16385)
   ratio = np.trapezoid(np.abs(one_pole.z_t(g)) ** 2, g) / np.trapezoid(np.abs(tia.z_t(g)) ** 2, g)
   print(f"one pole / circuit, a white current's output variance on this grid: {ratio:.3f}")

The system first, then its circuit
----------------------------------

The stand-in may be second order, ``Tia(..., q=...)`` or ``peaking_db=...``, with its -3 dB point at ``bandwidth_hz``, and an
averaged figure on it runs as the flat density whose RMS over the bandwidth is the figure. :meth:`Tia.with_circuit
<linkelf.blocks.analog.Tia.with_circuit>` derives the shunt-feedback loop with that response from the summing node's capacitance
(``loading``) and calibrates its amplifier's noise to the averaged figure; a one-pole response is refused, since no shunt-feedback
loop gives one exact pole (:class:`~linkelf.core.signal.analog.circuit_contract.UnrealizableResponse`). :meth:`Tia.figures
<linkelf.blocks.analog.Tia.figures>` lists the loop's values, the whole response's bandwidth and peaking with its buffer, and its
averaged noise beside the stated figures (:doc:`/auto_examples/plot_system_then_circuit`).
