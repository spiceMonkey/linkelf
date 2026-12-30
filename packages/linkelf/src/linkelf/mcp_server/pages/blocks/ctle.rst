Ctle
====

:class:`~linkelf.blocks.analog.Ctle` and :class:`~linkelf.blocks.analog.CtleStage` are in ``linkelf.blocks.analog``. Its adapter is
:doc:`CtleAdaptation <ctle_adaptation>`.

What it models
--------------

The continuous-time linear equalizer of the receiver, on the waveform, between the channel (or the VGA) and the
sampler. In its first form it is a thin wrapper over :func:`~linkelf.core.signal.analog.filters.ctle_zpk` and :class:`~linkelf.blocks.linear.RationalFilter`, with the family's
settings as knobs. The transfer function is the one the statistical engine uses: ``ctle_zpk`` of the selected setting,
nothing added.

It can also be built from its circuit: a source-degenerated differential pair
(:meth:`~linkelf.blocks.analog.Ctle.from_source_degenerated`), the pair derived from a family setting's response and its load
capacitance (:meth:`~linkelf.blocks.analog.Ctle.from_response`), the passive RC network
(:meth:`~linkelf.blocks.analog.Ctle.from_passive_rc`) or a cascade of pairs
(:class:`~linkelf.core.signal.analog.ctle_circuit.CtleCascade`, given as ``circuit``). Its transfer is then the circuit's exact
one, its noise comes from the circuit's sources, and a pair with a tail current limits its current as the pair does. In either form
the block may carry noise of its own in three forms, and it draws that noise itself. The guide's page
(:doc:`/guide/ctle_circuit`) walks through one circuit.

Model and equations
-------------------

One stage, IEEE 802.3 Eq. (93A-22):

.. math::

   H(s) = \frac{g + s / \omega_z}{(1 + s / \omega_{p1})(1 + s / \omega_{p2})}, \qquad g = 10^{g_{DC} / 20}.

The block is the main stage and, with ``shelf``, the low-frequency stage in cascade. In Eq. (93A-22) that stage is
:math:`(10^{g_{DC2}/20} + j f / f_{LF}) / (1 + j f / f_{LF})`, read against the text of Annex 93A. A CL120d
shelf is ``CtleStage(f_lf, f_lf, np.inf, g_dc2)``. A CL120e shelf is ``CtleStage(f_hp_z, f_hp_p)``; its clause is not available to check against, so that form was not read against the text.

In this family :math:`g_{DC}` is the peaking knob: it lowers DC and leaves the high-frequency gain alone, so a stage has
one knob, not two. A flat gain is the VGA's job. :attr:`~linkelf.blocks.analog.Ctle.peaking_db` reads the peaking of a setting,
the largest gain from 0 to :math:`f_b` against the DC gain: the peaking in the link's band. A circuit's own ``peaking_db``
(:attr:`SourceDegeneratedCtle.peaking_db <linkelf.core.signal.analog.ctle_circuit.SourceDegeneratedCtle.peaking_db>` and the
others') is the device's figure, the response's rise over every frequency. The two agree where the peak lies below :math:`f_b`, as a
pair's does with its second pole near :math:`f_b`; the block's is lower where the response still rises at :math:`f_b` (the passive
network of the example below, 3.517 dB against its own 3.522 dB, which it approaches only far above its pole).

The manual names a setting by that peaking, the height of the response's peak over DC, and gives the standard's :math:`g_{DC}`
beside it. They are different numbers, related through the zero and the poles. With the zero and the first pole
together at :math:`f_b / 4` and the second pole at :math:`f_b` (the form of IEEE 802.3 Table 93-8, the reference designs' CTLE),
:math:`g_{DC}` sets DC against the gain the response would reach at high frequency, and the second pole turns it down near
:math:`f_b / 2` before it gets there: the peak lies 1.85 dB below that gain at :math:`g_{DC}` = -11 dB, 9.15 dB of peaking
(g_DC -11 dB), and the table's settings give 0 to 10.13 dB of peaking (g_DC 0 to -12 dB), whatever :math:`f_b`. With the zero below
the first pole, as in the gallery's example, the response rises by :math:`f_{p1} / f_z` before the second pole turns it down, and
the peaking exceeds :math:`|g_{DC}|`.

**From its circuit** (:mod:`linkelf.core.signal.analog.ctle_circuit`, after S. Palermo, lecture 18 of ECEN 689, Texas A&M,
slides 11 to 15). Half of the source-degenerated pair has a transconductance :math:`g_m`, half the degeneration between its source
and the virtual ground of the middle (:math:`R_S / 2` with :math:`2 C_S`, :math:`R_S` and :math:`C_S` the totals between the two
sources), a load :math:`R_D` with :math:`C_L` and an optional output resistance :math:`r_o`. With :math:`Y_S = (2/R_S)(1 + s R_S
C_S)`, :math:`Y_L = 1/R_D + s C_L` and :math:`g_o = 1/r_o`, the nodal solve of the half circuit gives the exact transfer

.. math::

   H(s) = \frac{g_m Y_S}{Y_L (Y_S + g_m + g_o) + g_o Y_S}.

With :math:`r_o` infinite it is the textbook's: a zero at :math:`1/(R_S C_S)`, a first pole :math:`(1 + g_m R_S / 2)` times higher,
a second pole at :math:`1/(R_D C_L)`, DC gain :math:`g_m R_D / (1 + g_m R_S / 2)`, an ideal peak gain :math:`g_m R_D` and an ideal
peaking of :math:`1 + g_m R_S / 2` (:meth:`~linkelf.core.signal.analog.ctle_circuit.SourceDegeneratedCtle.textbook`). The actual
peak falls short of the ideal where the poles are close (2.6 dB short for the guide's example, whose poles are 15 and 40 GHz); a
finite :math:`r_o` lowers the DC gain to :math:`g_m R_D / (1 + (g_m + g_o) R_S / 2 + g_o R_D)` and moves both poles. :math:`C_L` is
the output node's whole capacitance, with what the stage drives, counted once: in a cascade
(:class:`~linkelf.core.signal.analog.ctle_circuit.CtleCascade`) a stage's ``c_in_f`` joins the stage before it and nothing else, and
the first stage's input capacitance belongs to the section before the block (its ``input_port``), so the first stage takes no
``c_in_f``. The passive network (slide 12), R1 with C1 in series and R2 with C2 in shunt, has :math:`H(s) = R_2 (1 + s R_1 C_1) /
((R_1 + R_2) + s R_1 R_2 (C_1 + C_2))`: DC gain :math:`R_2 / (R_1 + R_2)`, high-frequency gain :math:`C_1 / (C_1 + C_2)`. Any of the
values may be a table, one value per setting: ``index`` selects one, and :meth:`~linkelf.blocks.analog.Ctle.with_setting` and the
adaptation move along it as along ``main``'s (for a pair, tuned by :math:`R_S` with :math:`C_S` keeping the zero). A capacitance
:math:`C_{dd}` between the two drains counts as :math:`2 C_{dd}` in each side's :math:`C_L`. A stage's ``c_in_f`` is taken to ground;
a gate's :math:`C_{gs}` to a degenerated source is partly bootstrapped by the source's following, so give the load the gate
presents.

**From the system's response**. Given a family setting's :math:`f_z`, :math:`f_{p1}`, :math:`f_{p2}` and
:math:`g_{DC}` (the form above) and the load capacitance :math:`C_L`,
:meth:`~linkelf.core.signal.analog.ctle_circuit.SourceDegeneratedCtle.from_response` derives the pair whose transfer is exactly that
setting's, with :math:`r_o` infinite:

.. math::

   R_D = \frac{1}{2\pi f_{p2} C_L}, \quad g_m = \frac{f_{p1} / f_z}{R_D}, \quad R_S = \frac{2}{g_m}\left(\frac{f_{p1}}{g f_z} - 1\right),
   \quad C_S = \frac{1}{2\pi g f_z R_S}.

A table of :math:`g_{DC}` moves :math:`R_S` and :math:`C_S` per setting and keeps :math:`g_m`, :math:`R_D` and :math:`C_L`. A
setting whose first pole lies below its zero, :math:`f_{p1} < g f_z`, would need :math:`R_S` below 0 and is refused with that
reason; at :math:`f_{p1} = g f_z` the pair has no degeneration. The noise then follows from the derived circuit (:math:`\gamma` 2/3
and an ideal tail by default). The 100G pluggable's table on 59.917 fF, the load that makes :math:`R_D` 50.000 Ω, gives
:math:`R_D` 50 Ω and :math:`g_m` 20 mS, and at :math:`g_{DC}` -11 dB :math:`R_S` 255 Ω and :math:`C_S` 167 fF. :math:`C_S` holds
the zero at :math:`g f_z` and grows as :math:`1 / (B - 1)`, :math:`B = f_{p1} / (g f_z)`, as a setting's peaking nears 0 dB (on
that pair 1.10 pF at -1 dB, 104 pF at -0.01 dB): a setting whose :math:`C_S` exceeds 100 :math:`C_L` is warned of
(:class:`~linkelf.core.signal.analog.ctle_circuit.CtleDegenerationCapacitanceWarning`), a capacitor that large being none the
circuit can be built with (its plates' parasitics, a few percent of its value, are left out). A peaking within 1e-5 dB of 0 dB is
taken as no degeneration.

**Compression**. A pair given a tail current :math:`I_T` (``i_tail_a``) limits its differential current to
:math:`\pm I_T`: the square law :math:`F(x) = I_T (u/2) \sqrt{4 - u^2}`, :math:`u = x / V^*`, :math:`V^* = I_T / g_m`, saturating
beyond :math:`\sqrt{2} V^*`, or :math:`I_T \tanh(x / V^*)`
(:class:`~linkelf.core.operators.transfer_curves.DifferentialPairLaw`). The law sits on the pair's current, inside the loop the
degeneration closes and before the load's filter: :math:`C_S\, dv/dt + v / R_S = F(u - v) / 2` per half, and the load is linear. The
block solves that loop sample by sample, by the same discretization as its filter
(:func:`~linkelf.core.signal.analog.ctle_circuit.pair_output`); its small-signal limit is the linear filter, to rounding. Against a
transient solve of the same half circuit's two differential equations, at three amplitudes (current peaks of 0.3, 0.7 and 1.2
:math:`I_T`) and three frequencies (1, 8.7 and 26.6 GHz), the block's path is within the discretization's own error, 1.2e-7 to 6.3e-4
of the output's RMS; a static curve on the small-signal current before the load, the degenerated pair's DC curve or the bare pair's
law, is off by 0.05 % to 7.4 % (record below). Where :math:`C_S` bypasses the degeneration the pair sees the whole input, so the high
frequencies compress at an input about :math:`1 + g_m R_S / 2` smaller than DC does. A grid too coarse for the degeneration's loop
(its pole above about :math:`f_s / \pi`) is refused. The loop is solved by Newton steps, each a first-order recursion over the chunk,
with the plain passes' stopping test. A step that would not shrink the largest move is halved, up to 8 times; if no half does, a
plain pass from the last point taken, which contracts. On a heavily degenerated pair (:math:`g_m R_S / 2` = 20) driven
into its limit by a square wave, 11 passes where plain passes took 423, the same output to 1e-11; on a drive that changes level
every UI, 12 to 91 passes at :math:`g_m R_S / 2` of 20 to 2,000, where the plain pass from the failed step took up to 394.
In a cascade each compressing stage runs its own loop, in order.

**Two switches**. ``circuit_compression`` (default on; ``compression``, its old name, accepted) is the pair's
large-signal path, which acts only when the circuit has a tail current: off, the circuit runs linear, its transfer only, with no loop to solve, the statistical engine takes it, and
``i_tail_a`` stays on the circuit for its power figure; a run is the same, to the bit, as with no ``i_tail_a``. ``circuit_noise``
(default on) is the circuit's own noise: off, the block computes no noise spectrum or FIR for its circuit, draws none, recomputes
none when its setting moves, and the walk weighs none; a run is the same, to the bit, as with the circuit at 0 K. It switches the
circuit's noise only: the three forms' fields and the sources of ``noise`` are given apart from the circuit and are drawn whatever it
says. The circuit's own noise is keyed after every other source the block draws, so a run with it on is the run with it off plus
the circuit's own stream.

The block runs as a discrete filter by the bilinear transform, the statistical engine's operator. A setting that changes
during a run keeps the filter's state (:func:`~linkelf.core.operators.sampled_filters.sos_df2_chunk`). Where the poles stay, as they do
when only :math:`g_{DC}` moves, the output steps at once onto what the new setting gives on the same input, and nothing
rings.

**A setting that moves recomputes the circuit**. A CTLE whose circuit is derived takes, at each setting :math:`k`, the
circuit ``circuit.at(k)``: its transfer, its large-signal path and its own noise spectrum, in both engines.
:meth:`~linkelf.blocks.analog.Ctle.with_setting`, a Fixed adaptation and a search build the block again at the new setting. Under a
Live setting the block draws, from the sample where a setting takes over, that setting's output noise: one white sequence, from a
seed the block takes once from its own generator, shaped by the FIR of the setting in force (each setting's spectrum and FIR built
when the setting is first reached, and kept), read at the output's own sample index. A switch so starts no new stream and has no
start-up; the draws do not depend on how the run is cut into chunks; no other block's draws move. A span at a setting is the same,
sample for sample, as in a run held at that setting throughout: the noise switches as if the new setting had always been in force,
while the signal carries its filter's state across the switch. The transfer's own recompute is closed form and always follows the
setting. A Live setting on a pair that compresses is refused: the pair's large-signal state across a change of its sections is not
built (give ``circuit_compression=False``, or a fixed setting).

**Two levels**. A CTLE is first a system level: a response per setting (``main`` and
``shelf``), the capacitance its output drives (``loading``), a stated noise and a stated curve, each with where it came from
(``noise_source``, the curve's ``source``; :class:`~linkelf.core.types.FigureSource`). Its circuit level is a topology derived from
that response and loading, :meth:`~linkelf.blocks.analog.Ctle.with_circuit` (or ``Ctle.from_response(..., topology=...)`` in one
call), reached only through the contract :class:`~linkelf.core.signal.analog.ctle_contract.CtleCircuit`: a topology builds itself from
the response and its loading or refuses with the reason
(:class:`~linkelf.core.signal.analog.circuit_contract.UnrealizableResponse`), gives its transfer per setting, its own noise, its
large-signal path and its swing and power. A new topology is a class of its own; the block needs no edit. The source-degenerated pair
derives :math:`R_D = 1 / (\omega_{p2} C_L)`, :math:`g_m R_D = f_{p1} / f_z` and :math:`R_S`, :math:`C_S` per setting; given the
devices' transit frequency :math:`\omega_T` (``omega_t_rad_per_s``), their own capacitance :math:`g_m / \omega_T` joins the load,
:math:`g_m = A \omega_{p2} C_L / (1 - A \omega_{p2} / \omega_T)` with :math:`A = f_{p1} / f_z`, and a response whose gain-bandwidth
reaches :math:`\omega_T` is refused.

Where the circuit models a property with its switch on, the stated figure moves into ``stated`` and is compared, not run: the noise
the circuit's own, the curve its large-signal path. Where it does not (a topology with no noise, a pair with no tail current), the
stated figure stays in the run, and a :class:`~linkelf.warn.NotFromCircuitWarning` says which property is not from the circuit and
where it came from. With the switch off the system level answers, as before, and nothing is said.
:meth:`~linkelf.blocks.analog.Ctle.figures` gives the circuit's values per setting, each marked given or derived, with its swing,
power and input 1 dB point at DC and at the tones asked for, beside what was stated.

The system level's curve is one memoryless model on the filter's output,
:math:`y = L(\tanh u + b \tanh^2 u)`, :math:`u = g x / L`
(:meth:`TransferCurve.saturation <linkelf.blocks.stages.TransferCurve.saturation>`), fitted from whichever figures are given: the
output swing is :math:`L`, the input 1 dB point :math:`0.6125\, L / g`, the intercept :math:`2 L / g`, a THD at an amplitude by its
harmonics, and an HD2 the even term :math:`b`. Figures that disagree by more than 5 % are refused with both values and the tolerance.
Because the curve limits the output, the input 1 dB point follows the setting by the gain: :math:`0.6125\, L / |H(f)|`. A curve
stated at the input is carried to the output by the gain (:meth:`~linkelf.blocks.analog.Ctle.curve_from_input`). Whichever level
gives it, the block reports one large-signal path, :meth:`~linkelf.blocks.analog.Ctle.large_signal_path`. A curve beside a circuit
that has a law of its own counts the compression twice, and is warned of
(:class:`~linkelf.blocks.analog.CtleNonlinearityDoubleCountWarning`) unless ``curve_outside_circuit`` says it models a stage outside
the circuit.

Knobs
-----

Settings go by index (the fields below) or by value: :meth:`~linkelf.blocks.analog.Ctle.with_setting` takes ``index``, ``shelf_index``,
``dc_gain_db``, ``shelf_dc_gain_db``, ``peaking_db`` and ``bypass`` and returns a new block. With a one-value stage
``dc_gain_db`` is a continuous knob. ``peaking_db`` picks the table entry nearest in peaking.

Ctle
~~~~

.. block-knobs: Ctle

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
     - The engine grid. A run on another grid is refused.
   * - ``main``
     - —
     - ``None``
     - :class:`~linkelf.blocks.analog.CtleStage`; required without ``sparams``
     - The main stage, a value or a table per field.
   * - ``shelf``
     - —
     - ``None``
     - :class:`~linkelf.blocks.analog.CtleStage`
     - The low-frequency stage. None: CL93, the main stage alone.
   * - ``index``
     - —
     - ``0``
     - 0 to ``n_settings - 1``
     - Setting of the main stage, 0-based.
   * - ``shelf_index``
     - —
     - ``None``
     - within the shelf's table
     - Setting of the shelf. None: the same as ``index``, or its only setting.
   * - ``setting_input``
     - —
     - ``False``
     - needs a Live loop; refused in a section
     - The main stage's setting comes per UI from :doc:`CtleAdaptation <ctle_adaptation>`.
   * - ``ui0_sample``
     - samples
     - ``None``
     - —
     - The waveform sample of UI 0. None: the engine sets it to the sampling instant of UI 0.
   * - ``noise``
     - —
     - ``()``
     - voltage sources
     - Sources at the block's output, output-referred. The block draws them with its own noise, and the walk weighs
       them; with another form beside them, warned.
   * - ``filter``
     - —
     - derived
     - —
     - The :class:`~linkelf.blocks.linear.RationalFilter` of the selected setting, None with ``sparams``.
   * - ``sparams``
     - —
     - ``None``
     - path, two-port block, or a table of them
     - One measurement per setting: ``{index: file}``, or ``{(index, shelf_index): file}`` when ``shelf_index`` is set.
   * - ``input_port``
     - —
     - ``None``
     - :class:`~linkelf.blocks.network.RxPort`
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
   * - ``discretization``
     - —
     - ``'prewarp'``
     - ``"prewarp"`` or ``"bilinear"``
     - How the analog stages become discrete sections: the bilinear transform prewarped at half the symbol rate, where the response is then exact, or the plain bilinear transform, whose frequency axis is warped (the statistical engine's operator on sampled responses, which a sheet's reference link keeps).
   * - ``circuit``
     - —
     - ``None``
     - any :class:`~linkelf.core.signal.analog.ctle_contract.CtleCircuit`: a
       :class:`~linkelf.core.signal.analog.ctle_circuit.SourceDegeneratedCtle`, :class:`~linkelf.core.signal.analog.ctle_circuit.PassiveRcCtle`,
       a :class:`~linkelf.core.signal.analog.ctle_circuit.CtleCascade` or a topology of one's own; not with ``main``, ``shelf`` or
       ``sparams``; keyword only
     - The circuit the CTLE is built from: its transfer at ``index`` is the block's, its noise the block's form 3, and its
       large-signal path (a pair's, with a tail current) the block's compression.
   * - ``circuit_noise``
     - —
     - ``True``
     - read only with ``circuit``; keyword only
     - The circuit's own noise drawn and weighed; False: none, the same to the bit as the circuit at 0 K, and a stated
       noise the circuit took over runs again.
   * - ``circuit_compression``
     - —
     - ``True``
     - read only with ``circuit``; keyword only
     - The circuit's large-signal path; False: linear, the same to the bit as with no ``i_tail_a``, and a stated curve
       the circuit took over runs again.
   * - ``compression``
     - —
     - ``None``
     - ``None``, True or False; keyword only
     - The old name of ``circuit_compression``, accepted: False switches the path off; ``None``, not given.
   * - ``loading``
     - —
     - ``None``
     - a :class:`~linkelf.core.signal.analog.ctle_contract.CtleLoading`; keyword only
     - The capacitance the output node drives, C_L, what :meth:`~linkelf.blocks.analog.Ctle.with_circuit` derives a circuit for.
       None: a link takes it from the next block's input where that block's circuit offers one.
   * - ``noise_source``
     - —
     - ``None``
     - a :class:`~linkelf.core.types.FigureSource` or a short text; keyword only
     - Where the stated noise came from, named in its warnings and its figures.
   * - ``curve_outside_circuit``
     - —
     - ``False``
     - keyword only
     - True: ``transfer_curve`` models a stage outside the circuit (a buffer after it), so beside a circuit's law it is not a double
       count and is not warned of.
   * - ``stated``
     - —
     - ``None``
     - a :class:`~linkelf.blocks.analog.StatedFigures`, set by :meth:`~linkelf.blocks.analog.Ctle.with_circuit`; keyword only
     - What the system level stated before the circuit was attached (its response, noise and curve, each with its source), compared
       with the circuit's figures by :meth:`~linkelf.blocks.analog.Ctle.figures` and run where the circuit does not model it.
   * - ``noise_v_per_rthz``
     - V/√Hz
     - ``0.0``
     - 0 or more; refused with ``sparams``; keyword only
     - Form 1: an input-referred differential voltage density, flat, through the CTLE's own transfer.
   * - ``noise_input_v2_per_hz``
     - V²/Hz
     - ``None``
     - a :class:`~linkelf.core.noise.declarations.Psd`, a table ``(f_hz, density)`` or a callable; refused with ``sparams``; keyword only
     - Form 2: an input-referred spectrum, one-sided, through the CTLE's own transfer.
   * - ``noise_output_v2_per_hz``
     - V²/Hz
     - ``None``
     - as above
     - Form 3: an output-referred spectrum, one-sided, added at the output as given; beside ``circuit``, what lies outside it (an
       output buffer's noise).

CtleStage
~~~~~~~~~

Each field is one value or one value per setting, and a one-value field holds for every setting. The
``(f_z, f_p1, f_p2, g_dc_db)`` tuples of :func:`~linkelf.engines.statistical.chain.ctle_settings` have this form.

.. block-knobs: CtleStage

.. list-table::
   :header-rows: 1
   :widths: 16 8 14 22 40

   * - Field
     - Unit
     - Default
     - Range
     - Meaning
   * - ``f_zero_hz``
     - Hz
     - required
     - not checked
     - Zero frequency :math:`f_z`. The actual zero sits at :math:`g f_z`.
   * - ``f_pole1_hz``
     - Hz
     - required
     - ``inf`` removes it
     - First pole.
   * - ``f_pole2_hz``
     - Hz
     - ``inf``
     - ``inf`` removes it
     - Second pole.
   * - ``dc_gain_db``
     - dB
     - ``0.0``
     - negative for peaking; not checked
     - DC gain :math:`g_{DC}`.

Noise
-----

With no form given the block is noiseless, value for value. Receiver noise declared at
``Node("ctle", "input")`` runs through it with the signal, which is how Annex 178A's S_rn reaches the slicer in the
physical bench.

**Its own noise, three forms** (the forms, as a :doc:`Tia <tia>`'s):

1. ``noise_v_per_rthz``, an input-referred density, flat;
2. ``noise_input_v2_per_hz``, an input-referred spectrum (with form 1 summed into one source, ``<name>.input_noise``);
3. ``noise_output_v2_per_hz``, an output-referred spectrum, or the circuit's own noise, summed into ``<name>.output_noise``; and the
   sources of ``noise``, at the output as given.

**The circuit's noise** (:func:`~linkelf.core.noise.devices.ctle_noise`) comes from its sources, each through its own transfer to the
output: the input pair's channel noise :math:`4kT\gamma g_m` (with a flicker corner if given), the degeneration's :math:`4kT/R_S`, the
tail current sources' :math:`4kT\gamma g_{m,tail}` (none by default, an ideal tail) and the loads' :math:`4kT/R_D`, for the passive
network its two resistors'. The input pair's noise is flat when referred to the input; the others are not. Each source's output
density is checked against an independent nodal solve of the whole differential circuit to 1e-9, and the sum against K. Jung, Y. Lu
and E. Alon's closed form for the integrated output noise (IEEE MWSCAS 2011, Equation (13)), which holds with the tail's
:math:`g_m` equal to the pair's: exactly at three boosts, and its large-boost limit, Equation (14). With an ideal tail the limit is
:math:`(2kT/C_L)(1 + \gamma A/2)`, :math:`A` the ideal peak gain. On the run's grid the circuit's form 3 is its input-referred
spectrum through the block's own sampled response, the transfer the signal takes. So it is the sampled (prewarped) circuit's noise,
not the analog circuit's: the 100G pluggable's pair at :math:`g_{DC}` -11 dB, at 32 samples per UI, holds 0.946 of the analog
circuit's variance integrated to :math:`f_s / 2` and 0.9995 of it within :math:`f_b`, the bilinear map compressing the analog
frequencies above its prewarp frequency into those below :math:`f_s / 2`. Both engines take the same spectrum.

**The block draws it.** Unlike a TIA, whose noise ``configure`` places, a CTLE draws its own noise, as a :doc:`Vga <vga>` does: in a
time-domain run the input-referred forms join its input, before the filter (and before the pair's law, so they compress with the
signal), and the output-referred ones its output, after the large-signal path, uncompressed. A statistical run weighs them all
referred to its output, on a grid of 4,097 points from 0 to :math:`f_s / 2`, joined after its filter. Each block draws from its own
stream, so a CTLE's noise moves no other block's draws. :meth:`~linkelf.blocks.analog.Ctle.quiet` gives the same CTLE with none
(``circuit_noise`` off, so no stage of a cascade draws; no other form; the same circuit, transfer and compression). A bypassed CTLE
draws nothing. A measured CTLE (``sparams``) refuses every form, the sources of ``noise`` among them: a section draws no noise, so
declare it at the block after the section.
A source in ``noise`` that is not a voltage is refused: jitter goes to a sampler or a transmitter.

The flicker term of a circuit's noise is 0 at :math:`f = 0` and read on the grid's points: the time domain draws it on its shaper's
bins, spaced :math:`f_s / 4096` (415 MHz at 32 samples per UI of 53.125 GBd), and the walk weighs it on its 4,097 points, linear
between 0 and :math:`f_s / 8192`. What lies below the first bin above 0 is neither drawn nor weighed, so a flicker corner far above
that bin is cut there in both engines alike.

**Counted once.** Two forms on the one block (two of ``noise_v_per_rthz``, ``noise_input_v2_per_hz``, ``noise_output_v2_per_hz``,
``noise`` and the circuit's own) may describe the same noise, and each is drawn and added: the block warns when it is built
(:class:`~linkelf.blocks.analog.CtleNoiseDoubleCountWarning`), once: a copy at another setting with the same forms does not warn again.
An output spectrum beside a circuit is not warned: it is what lies outside the circuit, an output buffer's noise. A voltage noise
declared through ``configure`` at the CTLE's input (where Annex 178A's receiver noise joins by default) or output, beside a CTLE that
draws noise of its own, is placed and added too, and the placement warns with the same warning.

Engine views
------------

**Time-domain engine (process view).** A ``"waveform"`` chunk in and out. With ``bypass=True`` it returns the chunk. With
``setting_input=True`` it holds back input it has no setting for and emits it when the setting arrives: UI k covers the
waveform samples from ``k M + ui0_sample``. Observable ``"setting"``. Its own noise is drawn here, as the Noise section says, a
circuit's at the setting in force; a pair that compresses runs its large-signal path. A Live setting on a pair that
compresses is refused when the block is built.

**Statistical engine, on a sheet.** A sheet's link reaches the engine as the sheet's setup, which :func:`~linkelf.system.lower.lower`
makes from the link, and the engine searches the CTLE table itself, in ``engines/statistical/search.py``, with the same
``ctle_zpk`` and the same sections. The stages' frequencies are the block's: the mapping table's rows read them into the run (``f_z``,
``f_p1``, ``f_p2``, and the shelf's ``f_HP_PZ``, or ``f_HP_Z`` and ``f_HP_P``). Their DC gains are the search's axes (``g_DC``,
``g_DC_HP``), compared with the sheet's and refused, naming the setting, when they differ; ``index`` and ``shelf_index`` are the
search's own, set again at every candidate; a bypassed CTLE is refused, since the run would take the sheet's whatever the bypass says. :func:`~linkelf.system.run.run_system` gives the setting the search chose as the block's own
(``result.settings``, and ``result.link`` at it).

**Statistical engine, on a link.** The setting the block holds shapes the pulse by its sampled form, and the spectrum of a source before it by its analytical H(f). Its own noise is a source at its output, referred there, carried through what follows it. A CTLE whose pair compresses is a curve that is not linear: the walk refuses the link and names the block; the same circuit without ``i_tail_a`` is its small-signal transfer, which the walk takes.

**Linear view.** The discretized filter, what the process view does; h = 1 when bypassed. Its note states the
discretization error. Its noise is the block's own, referred to its output; for a pair that compresses its note says it is the
small-signal response. No engine calls it today; tests do.

**Two-port view.** With ``sparams`` and only then. :meth:`~linkelf.blocks.analog.Ctle.with_setting` moves along the table without reading a file
again, the section is cascaded with the setting it finds when it is built, and a setting the table does not have is an
error. Without ``sparams`` the block has no two-port view and ends a section.

.. list-table::
   :header-rows: 1
   :widths: 22 30 24 24

   * - Setting
     - ``process``
     - ``linear()``
     - Statistical engine
   * - ``main``, ``shelf``
     - The stages.
     - The stages.
     - On a sheet, the stages' frequencies are the block's, read into the run by the mapping table's rows; their DC gains, the
       search's axes, are compared with the sheet's ``g_DC`` and ``g_DC_HP`` and refused, naming the setting, when they differ. On a
       link, the stages of the setting held: the pulse by their sampled form, a source's spectrum by H(f).
   * - ``index``, ``shelf_index``
     - The selected setting.
     - The selected setting.
     - On a sheet, the search's own (over ``g_DC``, and ``g_DC_HP`` for a shelf with a setting of its own), set again at every
       candidate and given back as the block's. On a link, the setting held.
   * - ``bypass``
     - A through.
     - h = 1.
     - On a sheet, refused: the run would take the sheet's CTLE whatever the bypass says. On a link, a through.
   * - ``setting_input``
     - Setting per UI.
     - The first setting.
     - On a sheet, refused when set (only a time-domain run reads it). On a link, no effect: the walk takes the setting the block
       holds, as with no loop.
   * - ``discretization``
     - The sections.
     - The sections.
     - On a sheet, refused when it is not the sheet's reference link's (the bilinear transform). On a link, the sections the block
       runs, as the time domain does.
   * - ``circuit``
     - Its transfer at ``index``; with a tail current, the pair's large-signal path; its noise drawn.
     - Its transfer, and its noise at the output.
     - On a sheet, refused: :func:`~linkelf.system.lower.lower` names it, and ``main`` and ``shelf``, as settings the sheet's run would
       leave out. On a link, its transfer on the pulse and its noise as form 3; a pair that compresses refused.
   * - ``noise_v_per_rthz``, ``noise_input_v2_per_hz``
     - Drawn at the input, through the filter.
     - Through h, at the output.
     - On a sheet, refused as a setting the sheet's run would leave out. On a link, referred to the output through the block's
       response, a source carried through what follows it.
   * - ``noise_output_v2_per_hz``, ``noise``
     - Drawn at the output.
     - At the output.
     - On a sheet, refused as a setting the sheet's run would leave out. On a link, a source at the output carried through what
       follows it.

Loop and modes
--------------

Driven by :doc:`CtleAdaptation <ctle_adaptation>`, through ``link.add_route("loop", "ctle", "setting", latency_ui)``:

- **Off**: the CTLE keeps its own setting, or is bypassed.
- **Fixed**: the engine sets ``index`` before the run, in either engine mode.
- **Live**: needs ``setting_input=True``, a CTLE that is not bypassed, and closed-loop mode.

Selecting the best setting is not this block's work: it provides knobs. The search of 93A.1.6 is the statistical
engine's for now.

Relation to the standard
------------------------

The receiver equalizer of 93A.1.4.3, Eq. (93A-22), searched in 93A.1.6. Sheet parameters: ``g_DC``, ``f_z``, ``f_p1``,
``f_p2``, ``g_DC_HP``, ``f_HP_PZ``, ``f_HP_Z``, ``f_HP_P``, ``CTLE_type`` (CL93, CL120d, CL120e), ``G_Qual`` and
``G2_Qual``. The block holds each type of the sheet's table.

A setting with no second pole has :math:`f_{p2}` infinite. In the figure of merit (93A-36) no term depends on the absolute level
after the CTLE. That is a property of the search, not of this block.

Verification switches (``noise-ctle-first-element``, ``noise-srn-ctf-cl120e``). Both are on the statistical engine's receiver-noise path, which takes the setting evaluated, with its shelf (:func:`~linkelf.engines.statistical.noise.rx_noise_ctf`). Blocks
always use the selected setting's terms.

Validation
----------

Unit tests:

- 62 tests, with :doc:`Tia <tia>` and :doc:`TxDriver <tx_driver>`: exactly the
  family's filter, every type of the engine's table, the engine's tuples as they are, settings by index and by value,
  peaking, chunk-size independence, linear view against the process view, bypass, the setting per UI with nothing ringing.
- 33 tests: a table of measurements per setting.
- 58 tests: with its loop.

- The
  loop's Newton steps against the plain passes
  (the same output, 11 passes where 423 were taken); ``from_response`` against the pluggable's table, its round trip to 1e-12 and its
  refusals; a tabled circuit's noise at its own setting; a compressing pair's noise added after its large-signal path; ``quiet`` on a
  cascade; the two switches off, each the same to the bit as the circuit at 0 K or without ``i_tail_a``; a Live setting's noise at
  the setting in force (spans switched back and forth, each span the same as a run held at its setting); the two
  engines alike after an adaptation moves the setting; a voltage placed beside a CTLE's own noise warned. Also:
  a drive that changes level every UI, at 0.7 of full switching on a pair degenerated 50 and 200 times, by both laws, whose Newton
  steps are halved (the plain passes' answer, 20 to 53 passes, fewer than with the plain pass alone); the tanh law's slope far past
  its limit; ``from_response`` taking a gain within 1e-5 dB of its peaking as no degeneration and refusing tables of unequal
  length; ``circuit_noise`` on, the run with it off plus the circuit's own stream, every other source as it was.

Saved results:

- the step's known answers, the compression table against the two
  static curves, and its five planted faults, each caught.
- a later rerun, with
  the loop's passes before and after, a Live setting's noise span by span, ``from_response`` against the closed form, and twelve
  planted faults, each caught.
- the same again, with the
  loop's passes on the drives held per UI, and its planted faults, each caught.
- 16 of 16 cases. At 32 samples per UI the bilinear CTLE is within
  0.0087 dB and 0.16 degrees of the analog response up to :math:`f_b`.
- 55 of 55 cases. A setting change: output against the new setting's own
  output, 5.3e-16 V.

Not modelled
------------

From the docstring: real silicon's pole and zero movement with the setting is there only if the table (or the circuit's tables)
says so. A real circuit's step on a setting change has a settling time of its own, which is not modelled. With a circuit: its DC
offset and mismatch, its process, voltage and temperature corners, inductive or active-inductor loads (shunt peaking), the devices'
own capacitances beyond :math:`C_L` and ``c_in_f``, a tail's capacitance, the pair's compression of its own output-referred noise
(an output-referred noise joins after the large-signal path and after a ``with_curve`` output curve), a passive network's compression, and a Live setting on a pair that compresses. Its power is an estimate,
:math:`I_T V_{DD}` for the pair (the tail current from the supply;
:meth:`~linkelf.core.signal.analog.ctle_circuit.SourceDegeneratedCtle.power_w`), not a figure any run reads.

**Output compression** of a CTLE without a circuit is the block's transfer curve, on its output after the filter:
``ctle.with_curve(TransferCurve.compression(input_1db_v=..., source=...))`` gives y = L tanh(x / L) on what the filter makes, and a
time-domain run applies it sample by sample (a steady 1 V through a curve whose 1 dB point is 0.3 V comes out at 0.474 V). The
curve takes what the filter makes, the input-referred noise with the signal, and the output-referred noise joins after it.
With no curve and no tail current the block is linear,
with no swing limit. Such a curve sits after the filter, where a pair's does not: for
a pair, give its circuit a tail current.

Also: a Live change of the shelf's setting, and DC offset.

Example
-------

>>> from linkelf.core.types import TimeBase
>>> from linkelf.blocks import Ctle, CtleStage
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
>>> c = Ctle("ctle", tb, CtleStage(10.625e9, 26.5625e9, 53.125e9, (-9.0, -6.0, -3.0, 0.0)), index=1)
>>> c.dc_gain_db, c.with_setting(index=3).dc_gain_db, c.with_setting(dc_gain_db=-9.0).index
(-6.0, 0.0, 0)
>>> bool(c.with_setting(index=0).peaking_db > c.peaking_db > c.with_setting(index=3).peaking_db)
True
>>> c.with_setting(bypass=True).linear([1e9]).h.tolist()
[(1+0j)]

Gallery: :ref:`sphx_glr_auto_examples_filters_plot_ctle_family.py`,
:ref:`sphx_glr_auto_examples_td_plot_ctle_discretization.py`, :ref:`sphx_glr_auto_examples_guide_plot_guide_ctle_circuit.py`.
