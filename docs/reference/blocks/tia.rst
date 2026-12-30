Tia
===

:class:`~linkelf.blocks.analog.Tia` is in ``linkelf.blocks.analog``.

What it models
--------------

A transimpedance amplifier, current in, voltage out: a gain and one pole or a second-order response, a shunt-feedback circuit
(:meth:`~linkelf.blocks.analog.Tia.from_shunt_feedback`), the same circuit from its response and its loading
(:meth:`~linkelf.blocks.analog.Tia.from_response`), or a measurement (``sparams``). Its own noise is given in one
of three forms. It sits at the start of a current-input receiver, before the :doc:`Vga <vga>`. What drives it is a network section closed by an
:class:`~linkelf.blocks.network.RxPort` with ``sense="current"``, whose output is in A, or a
:doc:`Photodetector <photodetector>`. Its domain is A in and V out, so a link refuses a voltage before it when it is built.

Model and equations
-------------------

.. math::

   Z_T(s) = \frac{Z_{T0}}{1 + s / (2 \pi f_{bw})} \quad \text{(V/A)},

run as a discrete filter by the bilinear transform (:class:`~linkelf.blocks.linear.RationalFilter`), so the linear view is the frequency
response of the process view. :math:`f_{bw}` is the -3 dB frequency of the analog response. It is given, not derived
from a source impedance. No standard applies.

**From its circuit.** An amplifier of DC gain :math:`A_0` with one pole at :math:`f_A`, the feedback resistor :math:`R_F` with an
optional :math:`C_F`, and the summing node's capacitance :math:`C_T = C_{pd} + C_{in}` (the photodiode's and the amplifier's input),
with :math:`Y_F = 1/R_F + sC_F` and :math:`A(s) = A_0 / (1 + s / 2\pi f_A)`:

.. math::

   Z_T(s) = \frac{A(s)}{(Y_F + sC_T) + A(s)\,Y_F}
          = \frac{A_0}{\frac{C_T + C_F}{\omega_A} s^2 + \left(C_T + (A_0 + 1) C_F + \frac{1}{R_F \omega_A}\right) s + \frac{A_0 + 1}{R_F}},

second order, with :math:`R_T = R_F A_0/(A_0+1)` at DC, :math:`\omega_0^2 = (A_0+1)\,\omega_A / (R_F (C_T + C_F))`, its Q and its
exact -3 dB frequency (:class:`~linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia`; after S. Palermo, *Transimpedance
Amplifiers (TIAs)*, lecture 5 of ECEN 689, Texas A&M, and X. Ramus, *Transimpedance Considerations for High-Speed Amplifiers*, Texas
Instruments SBOA122). The block runs it by the bilinear transform, as it runs the
pole, so the circuit's response is the block's on the warped frequency axis :math:`(f_s/\pi)\tan(\pi f / f_s)`.

**Its own noise.** The combined noise at the output is the optical noise that reaches its input as a current (a laser's RIN, the
photodiode's shot noise), which passes the TIA's transfer as the signal does, plus the TIA's own noise in the form given:

1. ``noise_a_per_rthz``, a flat input-referred current spectral density :math:`i_n` (A/√Hz): :math:`S_{out}(f) = |Z_T(f)|^2 \,
   i_n^2`; not the averaged density a data sheet often quotes (below);
2. ``noise_input_a2_per_hz``, an input-referred current spectrum :math:`S_{in}(f)` (A²/Hz): :math:`S_{out}(f) = |Z_T(f)|^2 S_{in}(f)`;
3. ``noise_output_v2_per_hz``, an output-referred voltage spectrum (V²/Hz), added at the output as given; or the circuit's own.

**Form 1's convention.** ``noise_a_per_rthz`` is a spectral density, applied flat. A data sheet or a paper often quotes the
averaged input-referred density instead, :math:`i_{rms}/\sqrt{BW_{3dB}}`: the output's RMS noise over the midband transimpedance,
over the square root of the -3 dB bandwidth (Palermo's TIA lecture, slides 23 and 24). Applied flat through a response of noise
bandwidth :math:`B_N = \int |Z_T(f)/R_T|^2 df`, a density :math:`i_n` gives :math:`i_{rms} = i_n \sqrt{B_N}`, so the two are equal
only for a brick-wall response. An averaged figure given as form 1 reads the RMS noise :math:`\sqrt{B_N/BW_{3dB}}` high:
:math:`B_N/BW_{3dB}` is :math:`\pi/2` through one pole (1.25 times, about 1 dB of sensitivity) and :math:`\pi/(2\sqrt{2}) = 1.11`
through a second-order Butterworth response (1.054 times). For form 1, divide such a figure by :math:`\sqrt{B_N/BW_{3dB}}` of the
response it was measured with, or give its spectrum (form 2) or the circuit. For example, 21.3 pA/√Hz averaged over 26 GHz is 3.43 µA
RMS; the same number as form 1 through one pole at 26 GHz integrates to 4.30 µA.

From its circuit (:func:`~linkelf.core.noise.devices.tia_noise`; the transfer in :mod:`~linkelf.core.signal.analog.tia_circuit`,
the noise in :mod:`~linkelf.core.noise.devices`) each source takes its own transfer to the output: the feedback resistor's :math:`4kT/R_F` and the amplifier's input
current :math:`i_n^2 + 2qI_G` (with a gate or bias current) through :math:`|Z_T|^2`; the amplifier's input voltage :math:`e_n^2
(1 + f_c/f)` through :math:`|Z_T|^2 |Y_F + j\omega C_T|^2`, which rises as :math:`f^2` with :math:`C_T` (the :math:`e_n C_T` noise);
an output stage's :math:`e_o^2` through that over :math:`|A|^2`. Their sum over :math:`|Z_T|^2` is the equivalent input-referred
spectrum.

**Referred to its pin** (``from_shunt_feedback(..., port=...)``). The circuit with no photodiode
capacitance, its input port the circuit's input impedance

.. math::

   Z_{in}(s) = \frac{1}{sC_{in} + Y_F (1 + A(s))}, \qquad Z_{T,pin} = \frac{V_{out}}{I_{pin}} = A(s)\, Z_{in}(s),

so the network section before it (the photodiode's port with its :math:`C_{PD}` and :math:`R_{sh}`, bond wires, pads, a package, its
files) ends in what the circuit presents, and the current it delivers, through :math:`Z_{T,pin}`, is the nodal solution of the whole
circuit (the form is the case :math:`Z_s = 1/(sC_{pd})` with nothing between). Its noise takes what its pin sees, the source
impedance :math:`Z_s(f)` looking back into the section: every source is one current at the summing node,

.. math::

   i_{eq}^2 = \frac{4kT}{R_F} + i_n^2 + 2qI_G + \Bigl(e_n^2\bigl(1 + \tfrac{f_c}{f}\bigr) + \frac{e_o^2}{|A|^2}\Bigr)\,
   |Y_s + j\omega C_{in} + Y_F|^2,

reaching the output as :math:`i_{eq}\, Z_s/(Z_s + Z_{in})\, Z_{T,pin}` (:func:`~linkelf.core.noise.devices.tia_pin_noise`):
:math:`e_n`'s weight holds the source, so its correlation with the current it drives through the source is kept. The source side's
own thermal noise, at ``front_end_temperature_k``, joins at the pin by Bosma's noise waves :math:`kT(I - SS^H)` of the section's
pieces and the source's :math:`kT(1 - |\Gamma_s|^2)` (:func:`~linkelf.core.noise.devices.source_noise_current`), which equals
Twiss's :math:`4kT\,\mathrm{Re}(1/Z_s)` for a passive side at one temperature. Where a piece or the source is read from a file,
the side is cascaded as it is on the files' common range and, beyond it, from each piece's file extended by the section's rules,
its noise there Twiss's; a source port read from a file, a one-port, is continued as its
admittance at the data's edge, its conductance held and its susceptance as the capacitance (or inductance) it is there, exact for a
photodiode's R and C, and the reflection is held at 1 or below, a passive side's bound. Where those
data end below the front end's -3 dB point or a resonance (the photocurrent's response to the TIA's output, read on the data), the
link warns (:class:`~linkelf.blocks.network.FrontEndBeyondDataWarning`): beyond them the response and the noise rest on the
extension. A stated figure (``noise_a_per_rthz``, the circuit then
noiseless) is a current into the pin with no source dependence; 0 states a noiseless TIA and keeps that knob. An output buffer
(gain, pole, its own noise) follows the loop; built from its response, its pole is at 1.5 times the bandwidth by default (below).

**A data sheet's averaged figure** (``averaged_noise_a_per_rthz`` with ``quoted_source``; the circuit calibrated; the textbook's definition). A data sheet quotes the input-referred noise averaged over
the bandwidth with a test source at the input,

.. math::

   i_{avg} = \frac{v_{rms}}{R_T \sqrt{BW}}, \qquad v_{rms}^2 = \int_0^\infty S_{out}(f)\, df,

the output noise's RMS over the whole response, every frequency through the loop and its output buffer (whose pole bounds it), with
the quoted source at the input, divided by the midband transimpedance and the square root of the -3 dB bandwidth of that same whole
response (:func:`~linkelf.core.noise.devices.tia_averaged_noise`); the buffer's own noise is part of :math:`S_{out}`, its gain
cancels, and with no pole the loop alone is averaged (the earlier form). The block takes
it as the circuit's own noise, not a flat density: :math:`R_F`'s :math:`4kT/R_F` and the amplifier's :math:`i_n` as given, and its
:math:`e_n` set so that the circuit with the quoted source averages to the figure. :math:`S_{out}` is the other sources' plus
:math:`e_n^2` times :math:`e_n`'s own, so :math:`e_n` follows in closed form from the two integrals
(:func:`~linkelf.core.noise.devices.tia_e_n_for_averaged_noise`); a figure below what :math:`R_F` and :math:`i_n` alone average is
refused, and so are a 1/f corner, an output stage's noise and a buffer's own noise with no pole, whose integrals grow without limit.
The calibration runs each time the
block is built, so the figure is a knob and a moved figure recalibrates. With the link's own front end the same circuit then gives
what that front end makes of its sources: the spectrum as run is the circuit's, :math:`R_F`'s noise flat at the input and
:math:`e_n`'s rising with frequency through what the pin sees.

**From its response and its loading** (:meth:`~linkelf.blocks.analog.Tia.from_response`,
:meth:`ShuntFeedbackTia.from_response <linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia.from_response>`). A transfer does not
fix the impedance level, the noise does, so the circuit is built from its response, :math:`R_T`, :math:`f_0` (or the -3 dB
bandwidth) and Q (or the peaking), with its loading :math:`C_T`, and :math:`R_F`, :math:`A_0` and :math:`f_A` follow in closed form.
With :math:`s = \omega_0 R_F (C_T + C_F)`, the three relations reduce to

.. math::

   s^2 - \left(R_T \omega_0 C_T + \frac{1}{Q}\right) s + 1 = 0,

the larger root taken; with :math:`C_F` stated (0 by default), :math:`G = R_T\omega_0(C_T + C_F)`, :math:`A_0 + 1 = s/(s - G)` and
:math:`R_F = s / (\omega_0 (C_T + C_F))`; with :math:`A_0` stated, :math:`C_F` is solved. The amplifier needs exactly
:math:`A_0 f_A = 2\pi R_T (C_T + C_F) f_0^2`, so one of gain-bandwidth product GBP gives at most
:math:`R_T = \mathrm{GBP} / (2\pi (C_T + C_F) f_0^2)`, the transimpedance limit (``gbp_hz``). Its noise is the derived circuit's:
:math:`4kT/R_F`, and the amplifier's :math:`e_n` as a data sheet states it or from its input device's :math:`g_m`,
:math:`e_n^2 = 4kT\gamma/g_m` (:math:`\gamma` 2/3 by default), through what its input sees. Refused, with the reason: no real root
(:math:`R_T\omega_0 C_T + 1/Q < 2`), a stated :math:`C_F` that alone holds Q below the response's, a stated :math:`A_0` too small for
:math:`C_F \ge 0`, a response above the limit of ``gbp_hz``.

**Under its output buffer's pole** (``buffer_pole_ratio``, 1.5 by default). The quoted figures are the whole TIA's,
so the loop is solved so that the loop times the buffer's pole :math:`1/(1 + jf/f_b)` is the quoted response: with Q given (the
loop's own), :math:`|H|^2 = 1/2` at the bandwidth gives

.. math::

   \left[(1 - y)^2 + \frac{y}{Q^2}\right]\left(1 + \frac{\mathrm{BW}^2}{f_b^2}\right) = 2, \qquad y = \frac{\mathrm{BW}^2}{f_0^2},

a quadratic in :math:`y` whose one positive root is the loop's :math:`f_0` (:func:`~linkelf.core.signal.analog.tia_circuit.loop_under_pole`;
the bandwidth is then the whole response's first -3 dB point); with the peaking given, it is the whole response's, and Q is solved
with it (:func:`~linkelf.core.signal.analog.tia_circuit.whole_response_figures`, the -3 dB point and the peaking in closed form).
The closed forms above then give the circuit. For a Butterworth loop under a pole at 1.5 BW, :math:`f_0` rises by 1.27. Each ratio
derives the loop again and recalibrates an averaged figure through it; ``None`` gives the loop alone, the earlier form,
to the bit. Refused: ``f0_hz`` in place of the bandwidth (the response under a pole has no :math:`f_0`; to give the loop alone by
its :math:`f_0`, set ``buffer_pole_ratio=None``), a pole at or below the bandwidth, a peaking no loop reaches. An averaged figure is
refused beside a buffer with noise of its own and no pole (its white noise has no bound over the whole response), and, on a circuit
that holds its photodiode's capacitance, beside a quoted source with a bond (refer the circuit to its pin). A quoted source's photocurrent flows beside its capacitance, behind its bond, so it reaches the pin through
:math:`1/(1 + s^2 L C_{pd})`; the source's noise and the circuit's are as before.

**Two levels**. The block above is the system level: a transimpedance, a bandwidth and, with
``q`` or ``peaking_db``, a second-order response,

.. math::

   Z_T(s) = Z_{T0} \frac{\omega_0^2}{s^2 + (\omega_0 / Q) s + \omega_0^2},

:math:`\omega_0` set so that its -3 dB point is ``bandwidth_hz``; a stated noise and a stated curve, each with where it came from;
and the summing node's capacitance (``loading``). An averaged figure with no circuit is the flat density whose RMS through the
block's own response over the bandwidth is the figure: the figure over :math:`\sqrt{B_N / BW}`, with :math:`B_N / BW = \pi / 2`
through one pole and :math:`\pi Q f_0 / (2\, BW)` through the second order. Its circuit level is a topology
derived from that response and loading, :meth:`~linkelf.blocks.analog.Tia.with_circuit` (or ``Tia.from_response(...,
topology=...)``), reached only through the contract :class:`~linkelf.core.signal.analog.tia_contract.TiaCircuit`. The
shunt-feedback circuit's response is second order, so a one-pole response is refused with the reason
(:class:`~linkelf.core.signal.analog.circuit_contract.UnrealizableResponse`), as is one past its transimpedance limit or its
amplifier's gain-bandwidth. The hand-over is the CTLE's: a stated averaged figure calibrates the derived circuit and is kept for
comparison; a stated spectral figure (``noise_a_per_rthz``) is compared, not run, and not calibrated to: the derived circuit's
noise is its own, at its device values, and :meth:`~linkelf.blocks.analog.Tia.figures` shows the two side by side (only an averaged
figure, the one a data sheet quotes with its source, sets the circuit's :math:`e_n`); a stated curve, which no TIA topology models
yet, stays in the run with a :class:`~linkelf.warn.NotFromCircuitWarning`. :meth:`~linkelf.blocks.analog.Tia.figures` gives the circuit's values, each given or
derived, its response's figures and its averaged noise beside what was stated.

Knobs
-----

.. block-knobs: Tia

.. list-table::
   :header-rows: 1
   :widths: 16 8 14 22 40

   * - Field
     - Unit
     - Default
     - Range
     - Meaning
   * - ``name``
     - —
     - required
     - unique in the link
     - Block name.
   * - ``timebase``
     - —
     - required
     - :class:`~linkelf.core.types.TimeBase`
     - The engine grid.
   * - ``z_t_ohm``
     - ohm (V/A)
     - ``None``
     - required for the gain and pole; None with ``circuit`` or ``sparams`` (then not a knob)
     - Transimpedance at DC.
   * - ``bandwidth_hz``
     - Hz
     - ``None``
     - above 0, below fs / 2; None: no pole, and with ``circuit`` or ``sparams`` (then not a knob)
     - The pole.
   * - ``noise_a_per_rthz``
     - A/√Hz
     - ``0.0``
     - not checked
     - Form 1: input-referred current noise spectral density, flat (not an averaged figure).
   * - ``noise``
     - —
     - derived
     - —
     - Stays empty, so placed noise is not declared twice in a link.
   * - ``filter``
     - —
     - derived
     - —
     - The :class:`~linkelf.blocks.linear.RationalFilter`, None with ``sparams``.
   * - ``sparams``
     - —
     - ``None``
     - path or two-port block
     - A measurement of the block.
   * - ``input_port``
     - —
     - ``None``
     - :class:`~linkelf.blocks.network.RxPort`, normally ``sense="current"``
     - The input a section ending at this block sees. Used only when a section ends here.
   * - ``ports``
     - —
     - ``None``
     - 2 or 4, or ``None``
     - How many ports its measured data has per block: 2 is one differential port per side, 4 is the four pins in both modes. ``None`` takes it from the data.
   * - ``port_order``
     - —
     - ``None``
     - indices or named pins
     - Which file ports are (in+, in-, out+, out-), given as indices or as pin names. Detected from the file when not given, and the order used is recorded.
   * - ``noise_input_a2_per_hz``
     - A²/Hz
     - ``None``
     - a :class:`~linkelf.core.noise.declarations.Psd`, a table ``(f_hz, density)`` or a callable; keyword only
     - Form 2: an input-referred current spectrum, one-sided, referred through the TIA's own transfer.
   * - ``noise_output_v2_per_hz``
     - V²/Hz
     - ``None``
     - as above; refused with ``sparams``; keyword only
     - Form 3: an output-referred voltage spectrum, one-sided, added at the output as given.
   * - ``circuit``
     - —
     - ``None``
     - any :class:`~linkelf.core.signal.analog.tia_contract.TiaCircuit`, a
       :class:`~linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia` or a topology of one's own; not with ``z_t_ohm``,
       ``bandwidth_hz``, ``q``, ``peaking_db`` or ``sparams``; keyword only
     - The circuit the TIA is built from (:meth:`~linkelf.blocks.analog.Tia.from_shunt_feedback`,
       :meth:`~linkelf.blocks.analog.Tia.with_circuit`): its Z_T is the transfer, its noise the block's form 3.
   * - ``buffer``
     - —
     - ``None``
     - an :class:`~linkelf.core.signal.analog.tia_circuit.OutputBuffer`; with ``circuit`` only; keyword only
     - An output stage after the loop: its gain, pole and own noise.
   * - ``front_end_temperature_k``
     - K
     - ``300.0``
     - 0 or more; keyword only
     - Referred to its pin: the temperature of the passive network its pin sees, whose thermal noise it adds.
   * - ``quoted_source``
     - —
     - ``None``
     - a :class:`~linkelf.core.signal.analog.tia_circuit.QuotedSource`; keyword only
     - The source its figures were quoted with; the source an averaged figure is calibrated with.
   * - ``averaged_noise_a_per_rthz``
     - A/√Hz
     - ``None``
     - 0 or more; ``quoted_source`` in the pin form; with no circuit, a response with a bandwidth; keyword only
     - A data sheet's averaged input-referred figure: with a circuit, the circuit's :math:`e_n` calibrated to it (above); with none,
       a flat density whose RMS through the block's own response over the bandwidth is the figure. A knob in
       place of ``noise_a_per_rthz``; refused beside a stated figure.
   * - ``circuit_noise``
     - —
     - ``True``
     - a flag; keyword only
     - The switch of its derived noise: off, the circuit's own sources and the front end's thermal noise at its
       pin are not declared, and a run is the same circuit at 0 K, to the bit; a stated figure and a buffer's stated noise stay.
   * - ``q``
     - —
     - ``None``
     - above 0; with ``bandwidth_hz`` and no circuit; not with ``peaking_db``; keyword only
     - The system level's response second order with this Q, its -3 dB point at ``bandwidth_hz``. None: one
       pole, as before.
   * - ``peaking_db``
     - dB
     - ``None``
     - 0 or more; as ``q``
     - The same response given by its peaking, Q solved from it.
   * - ``loading``
     - —
     - ``None``
     - a :class:`~linkelf.core.signal.analog.tia_contract.TiaLoading`; keyword only
     - The summing node's capacitance C_T and the photodiode's part of it, what :meth:`~linkelf.blocks.analog.Tia.with_circuit`
       derives a circuit for.
   * - ``circuit_compression``
     - —
     - ``True``
     - keyword only
     - The circuit's large-signal path where its topology has one (none does yet); off, or where it has none, a stated curve runs.
   * - ``noise_source``
     - —
     - ``None``
     - a :class:`~linkelf.core.types.FigureSource` or a short text; keyword only
     - Where the stated noise came from, named in its warnings and its figures.
   * - ``stated``
     - —
     - ``None``
     - a :class:`~linkelf.blocks.analog.StatedFigures`, set by :meth:`~linkelf.blocks.analog.Tia.with_circuit`; keyword only
     - What the system level stated before the circuit was attached, compared with the circuit's figures by
       :meth:`~linkelf.blocks.analog.Tia.figures` and run where the circuit does not model it.
   * - ``discretization``
     - —
     - ``'bilinear'``
     - ``"bilinear"`` or ``"matched"``; keyword only; ``"bilinear"`` with ``sparams``
     - How its response runs on the samples, see Noise.
   * - ``source``
     - —
     - derived
     - —
     - What its pin sees looking back, set by the link for a circuit referred to its pin.

Noise
-----

The process view is noiseless. The noise is a declaration: :meth:`~linkelf.blocks.analog.Tia.block_noise` gives a
:class:`~linkelf.core.noise.declarations.BlockNoise` with the source ``<name>.input_noise``, current, at ``Node(name, "input")``,
referred to the input (forms 1 and 2, summed into that one source), and with an output-referred form (form 3 or the circuit's) the source
``<name>.output_noise``, a voltage at ``Node(name, "output")``, each placed once.  :func:`~linkelf.system.config.configure`
places it on the block's output, shaped by
:math:`|Z_T|^2`, through the transfer :attr:`~linkelf.blocks.analog.Tia.transfer`, and every engine then takes it:

.. code-block:: python

   conf = configure(link, profile, noise=NS.NoiseSet(blocks=(tia.block_noise(),)),
                    noise_options={"transfers": {tia.name: tia.transfer}})

Without that declaration ``noise_a_per_rthz`` reaches no run: a ``noise_a_per_rthz`` on a TIA of a link that ``configure`` did not
place is not simulated. Every run says so in its warnings (a walk and a time-domain run, naming the block, its source and the
``configure`` call that places it). The block's ``noise`` field stays empty, so that the placed noise is not declared twice.

**The noise does not pass through the block**, but where the block has a curve. On a linear TIA the placed input-referred density is referred to the block's output through the
block's own response, :math:`S_\mathrm{out}(f) = i_n^2 \, |Z_T(f)|^2`, and a :doc:`NoiseAdder <noise_adder>` after the block adds a
stream of that shape. The TIA's process view never sees the noise: its response shapes the noise by the magnitude squared, as it
would. On a TIA with a transfer curve that is not linear (an output compression given with ``with_curve``) the input-referred noise is
added as a current at the block's input instead, so that it passes the response and is compressed with the signal, and an
output-referred noise joins after both (a noise joins where it is stated).

**What the samples do to its noise** (``discretization``). The default, the bilinear transform, squeezes the whole
analog band under half the sample rate. A white noise through one pole at 0.75 of the symbol rate then has 6.9 % less power than the
analog pole gives it at 32 samples per UI, where nothing filters it after the TIA. Behind a receiver's filter, as in every design
here, the loss is below 0.1 %. For a chain with no filter after the TIA, ``discretization="matched"`` places each pole and zero at its
own decay over a sample and keeps the gain at DC: the noise through one pole is then within 0.2 % of the analog one's, the gain within
0.004 dB up to half the symbol rate, and the signal comes about half a sample earlier. For a second-order response at that rate it reads 0.6 % high
where the default reads 0.7 % low, so it is an option for one pole.

Without the transfer the placement refuses a current source. The linear view gives the same noise referred to the
output, one voltage source per form.

**Counted once**. Forms 1 and 2 are summed into the one input-referred source, and form 3 with the circuit's into
the one output-referred source; each source is placed once and added. Two forms on one block that describe the same amplifier (two
of ``noise_a_per_rthz``, ``noise_input_a2_per_hz``, ``noise_output_v2_per_hz`` on a TIA with no circuit, and the circuit's own) may
count the same noise twice, and the block warns when it is built (:class:`~linkelf.blocks.analog.TiaNoiseDoubleCountWarning`). An
output spectrum beside a circuit is not warned: it is what lies outside the circuit's loop, an output buffer's noise (the circuit's
own output-stage noise :math:`e_o` is inside the loop). A form on the block beside a voltage noise of another source declared at its
output node is warned where :func:`~linkelf.blocks.noise.place_noise` places them, and said in its warnings: give an output buffer's
noise as form 3 on the block instead. A data sheet's :math:`i_n` often holds the bias current's shot noise already: give it there
or as ``i_gate_a``, not both.

**A measured TIA** (``sparams``). Forms 1 and 2 are referred through the TIA's actual transfer, here its network
section's: the transfer from the section's current source to the voltage at its load, as the photocurrent takes it, and the noise
joins after the section, at the output of the :class:`~linkelf.blocks.network.RxPort` that closes it (a section that ends at a
block's own input port is refused for it, by its name). That is a noise current where the photocurrent enters the section: exact
when the TIA's input is the source's node, and the convention of a TIA's noise stated with its photodiode attached when pieces lie
between them. Form
3 is refused: the output is inside the section; declare it at the block after the section.

**The source a circuit holds for**. The circuit's :math:`Z_T` and its noise gains (the :math:`e_n` term's
:math:`|Y_F + j\omega C_T|^2` above all) hold for a high-impedance current source at its summing node with every capacitance there in
its :math:`C_T = C_{pd} + C_{in}`: the photodiode at the TIA's pin, nothing between. A link refuses
(:class:`~linkelf.blocks.link.LinkError`, when it is built) a circuit TIA, whatever its ``c_pd_f``, at the end of a network section
that is not that source: a section with pieces between its source and the TIA; a source that is not a Norton
:class:`~linkelf.blocks.network.TxPort` of at least :math:`100 R_F` with no capacitance and no file; or a load (the TIA's
``input_port``, or an RxPort before it) with a capacitance, a file, or more than 1 % of the source's resistance. A capacitance moved
out of the circuit into the section is not a remedy: the circuit's noise gain then leaves it out. A source admittance in the circuit
(a package, bond wires, an electrical 50 ohm source with its termination's :math:`4kT/R`) is the form; until
then a TIA behind one is the behavioural TIA or a measured one. A :doc:`Photodetector <photodetector>` that drives the TIA directly
ends no section and is not checked. Its pole is "RC and transit time as one", so before a circuit TIA it should hold only what
:math:`C_{pd}` is not: the diode's transit time, or its series resistance with :math:`C_{pd}`. That is not checked: a transit-time
pole often sits below the RC pole of a typical part, so a check could not tell the two apart (the transit time is a
form of its own). The behavioural TIA holds no capacitance and is not checked.

Engine views
------------

**Time-domain engine (process view).** A ``"waveform"`` chunk of unit ``"A"`` in, unit ``"V"`` out. Any other unit is
an error, so a voltage cannot reach the input by mistake; a link refuses it before that, when it is built.

**Statistical engine, on a sheet.** A sheet's link reaches the engine as the sheet's setup, which :func:`~linkelf.system.lower.lower`
makes from the link, and the standard defines no TIA: a sheet's link that holds one is refused, naming it.

**Statistical engine, on a link.** Its response shapes the pulse and the spectrum of a source before it. Its noise reaches a walk as it reaches a time-domain run: placed in the link by :func:`~linkelf.system.config.configure`, as a source carried through what follows it.

**Linear view.** h = Z_T, the discretized filter, in V/A, with the noise referred to the output. No engine calls it
today; tests do.

**Two-port view.** With ``sparams`` and only then. A measured TIA has wave ports, and what drives it is a section's
source, in V or in A. Without it the block has no two-port view and ends a section, and ``input_port`` says what the
section ending at it sees.

.. list-table::
   :header-rows: 1
   :widths: 22 30 24 24

   * - Setting
     - ``process``
     - ``linear()``
     - Statistical engine
   * - ``z_t_ohm``
     - DC gain.
     - DC gain.
     - On a sheet, the block is refused, whatever its settings (the standard defines no TIA). On a link, the gain on the pulse.
   * - ``bandwidth_hz``
     - The pole.
     - The pole.
     - On a sheet, the block is refused. On a link, the pole on the pulse and on a source before it.
   * - ``averaged_noise_a_per_rthz``
     - None by itself: it calibrates the circuit's :math:`e_n`, whose noise is the circuit's (form 3).
     - Through the circuit, as form 3.
     - On a sheet, the block is refused. On a link, as ``circuit``.
   * - ``noise_a_per_rthz``
     - None by itself: it needs the declaration above.
     - One voltage source at the output.
     - On a sheet, the block is refused. On a link, none by itself, as in a time-domain run: with the declaration above, a source
       through :math:`|Z_T|^2` carried through what follows it; without it, left out, and every run says so in its warnings.
   * - ``input_port``
     - Closes the section before it.
     - No effect on the block.
     - On a sheet, the block is refused. On a link, what the section ending at the block sees, as in a time-domain run.
   * - ``noise_input_a2_per_hz``
     - As ``noise_a_per_rthz``: none by itself.
     - Through :math:`|Z_T|^2`, with form 1 in one source.
     - On a sheet, the block is refused. On a link, as ``noise_a_per_rthz``.
   * - ``noise_output_v2_per_hz``
     - None by itself: placed, a source at the output.
     - One voltage source at the output, as given.
     - On a sheet, the block is refused. On a link, placed, a source at the output carried through what follows it.
   * - ``circuit``
     - Its Z_T, second order, by the bilinear transform; its noise as form 3.
     - Its Z_T, and its noise at the output.
     - On a sheet, the block is refused. On a link, its Z_T on the pulse and its noise as form 3.

Loop and modes
--------------

No loop drives it. The gain that follows it belongs to the :doc:`Vga <vga>` and its
:doc:`GainControl <gain_control>`.

Relation to the standard
------------------------

The standard defines no TIA.

Validation
----------

Unit tests:

- 62 tests, with :doc:`TxDriver <tx_driver>` and :doc:`Ctle <ctle>`: amperes
  in and volts out, a voltage refused, gain and bandwidth against the analog pole, the settled step, chunk-size
  independence, linear view against the process view, output noise density against the input noise through Z_T, the
  two referred views agree, the placement gives the declared RMS.
- 33 tests: the block with ``sparams`` and ``input_port``.

  An averaged figure: calibrated with its quoted source, with and without a bond, the
  circuit's average by an independent nodal solve and quadrature is the figure to 1e-9; R_F alone its closed form; the form the
  pin form with its capacitance as the source; the figure a knob that recalibrates; every refusal; with its switch off nothing
  calibrated; a stated 0 a noiseless TIA that keeps its knob. Its output buffer's pole: its rational form
  the loop's times the pole's closed form to 1e-12, its whole response with the quoted source 1 kohm and -3 dB at the quoted
  bandwidth by the nodal solve (the pole an RC stage) to 1e-9, the loop's Q kept and its f0 the closed form's; loop and pole to the
  whole response and back, from Q and from the peaking, for every circuit form at three poles, the closed forms against a dense scan;
  the calibration through the whole response (the buffer's own noise in it) against the nodal solve to 1e-9, a buffer's own noise
  its closed form, ``from_shunt_feedback`` with a pole calibrating through it; with the pole off, the earlier block to
  the bit; each ratio deriving the loop again and recalibrating; every refusal; the walk and the time domain with the pole. Also:
  the nodal check's photocurrent beside C_pd behind the bond, a buffer's own noise with no pole and a
  bonded quoted source beside a circuit that holds its C_pd refused, and a link's warning where a source side's file data
  end below the front end's -3 dB point or resonance. Its planted faults, thirty-three, each caught.

Not modelled
------------

From the docstring: with the gain and pole, the frequency shape of real TIA noise (give form 2 or 3, or build the TIA from its
circuit), input capacitance and source impedance (the bandwidth is given, not derived), a second pole and peaking; with the circuit,
a second amplifier pole inside the loop, the amplifier's output resistance, peaking inductors, a differential stage, and correlation
between :math:`e_n` and :math:`i_n` (the source admittance is the pin form's); with either, shot noise of its own beyond a gate current's, output swing limits and compression of its
own (a curve is given), and DC offset. One figure for the one-pole stand-in of a circuit: for a white input
current at the same DC transimpedance and -3 dB bandwidth, a pole reads the output noise :math:`\sqrt{2}` high in continuous time
against a Butterworth circuit (noise bandwidths :math:`\pi/2` and 1.11 times :math:`f_{3dB}`).

A negative ``z_t_ohm`` is taken as given: it inverts the link after the photodiode, so the received levels fall as the
symbol rises on the link's own axis; the receiver corrects that polarity in every engine and says so, as the :doc:`DecisionFeedback
<decision_feedback>` page says.

Also: a settable gain (a flat gain is the :doc:`Vga <vga>`'s job) and any supply noise.

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import Tia
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
>>> tia = Tia("tia", tb, z_t_ohm=1e3, bandwidth_hz=40e9, noise_a_per_rthz=12e-12)
>>> round(float(abs(tia.z_t(0.0))), 6)
1000.0
>>> r = tia.process(Chunk(np.full(4, 1e-3), 0, tb, "waveform", "A"), tia.init_state(tb, None))
>>> r.out.unit
'V'
>>> [d.source_id for d in tia.block_noise().resolve([0.0, 1e9], 1e9)[0]]
['tia.input_noise']

Built from its circuit:

>>> c = Tia.from_shunt_feedback("tia", tb, r_f_ohm=400.0, a0=8.0, f_a_hz=45e9, c_pd_f=60e-15, c_in_f=40e-15, c_f_f=2e-15,
...                             e_n_v_per_rthz=0.58e-9)
>>> round(c.circuit.dc_transimpedance_ohm, 3), round(c.circuit.q, 4), round(c.circuit.bandwidth_hz / 1e9, 2)
(355.556, 0.7103, 39.93)
>>> [d.source_id for d in c.block_noise().resolve([0.0, 1e9], 1e9)[0]]
['tia.output_noise']

A section closed by a current-sensing port gives it its input:

>>> from linkelf.blocks import BoardNetwork, NetworkSection, RxPort
>>> line = BoardNetwork("line", 50.0, 100.0, [0.0, 0.0, 0.0], 0.0064 / 2)
>>> NetworkSection("sec", [line], tb, load=RxPort("tia_in", r_ohm=25.0, sense="current")).output_unit
'A'
