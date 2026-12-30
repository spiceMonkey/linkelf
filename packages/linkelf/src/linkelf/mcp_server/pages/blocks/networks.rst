S-parameter networks
====================

The blocks are in ``linkelf.blocks.network``: :class:`~linkelf.blocks.network.S2pNetwork`, :class:`~linkelf.blocks.network.TouchstoneNetwork`,
:class:`~linkelf.blocks.network.PackageNetwork`, :class:`~linkelf.blocks.network.BoardNetwork`, :class:`~linkelf.blocks.network.ConnectorNetwork`, :class:`~linkelf.blocks.network.RlgcLine`, the pad's ESD network :class:`~linkelf.blocks.network.EsdNetwork`, the passive parts :class:`~linkelf.blocks.network.SeriesImpedance` and :class:`~linkelf.blocks.network.ShuntAdmittance`, the terminations :class:`~linkelf.blocks.network.TxPort` and :class:`~linkelf.blocks.network.RxPort`, and
:class:`~linkelf.blocks.network.NetworkSection`, with the function :func:`~linkelf.blocks.network.network_section`.

What it models
--------------

A link's passive structure: packages, board traces and channels, and the impedances at the two ends of a run of
them. Reflections belong to a network, not to a block, so these blocks have no transfer function of their own.
Each offers a two-port view (one differential port per side, physically four pins), a four-port view (those pins in both modes, ``ports=4``), or a one-port view at the end of a network. Adjacent blocks cascade
into one S-parameter network first, and only that network becomes a transfer function, once. A
:class:`~linkelf.blocks.network.NetworkSection` is that result as a block, in the through path or on an aggressor path.

Everything here is one differential pair, as a first version. The reference is 2 ``z0_ohm``, an impedance is
differential, a current is the loop current of the pair, and ``r_ohm`` and ``c_f`` of a port are per leg, as 802.3's
R_d and C_d. A passive part says which it is, in ``per_leg``.

Model and equations
-------------------

**Cascade.** Two two-ports join by the cascade of IEEE 802.3 Eq. (93A-4) to (93A-7), for example

.. math::

   s_{21}^{(z)} = \frac{s_{21}^{(x)} s_{21}^{(y)}}{1 - s_{22}^{(x)} s_{11}^{(y)}},

(:func:`~linkelf.core.signal.analog.sparams.cascade_s2p`). :func:`~linkelf.core.signal.analog.network.cascade_network` is its left fold. It
keeps every reflection between the blocks, which a product of each block's S21 cannot.

**Terminations.** With Z the termination and :math:`R_0` = ``z0_ohm``, as in Eq. (93A-17):

.. math::

   \Gamma = \frac{Z - R_0}{Z + R_0}, \qquad Z = \frac{R}{1 + j \omega R C} \ \text{(per leg)}.

Eq. (93A-17) has a resistor. A frequency-dependent Z is the same formula with Gamma as an array.

**The one conversion.** Eq. (93A-18), with :math:`\Delta S = s_{11} s_{22} - s_{12} s_{21}` and the drive h of the
source:

.. math::

   H(f) = h(f) \, \frac{s_{21} (1 - \Gamma_1)(1 + \Gamma_2)}
   {1 - s_{11} \Gamma_1 - s_{22} \Gamma_2 + \Gamma_1 \Gamma_2 \Delta S}.

There is no other conversion anywhere (:func:`~linkelf.core.signal.analog.channel.voltage_transfer`).

**The source** (:meth:`~linkelf.blocks.network.TxPort.drive`). In every case h takes the input waveform to half the open-circuit voltage at
the port, so matched ends give S21 exactly:

.. list-table::
   :header-rows: 1
   :widths: 24 46 10 20

   * - Source
     - The waveform
     - Unit
     - h
   * - ``"thevenin"``, R
     - half the voltage behind R
     - V
     - 1
   * - ``"thevenin"``, R and C
     - half the voltage behind R, with C at the port as in 802.3's die model
     - V
     - :math:`1 / (1 + j \omega R C)`
   * - ``"thevenin"``, file
     - half the open-circuit voltage at the port: a file says nothing of what is behind it
     - V
     - 1
   * - ``"norton"``
     - the source current
     - A
     - :math:`Z(f) / 2`

**The load.** With ``sense="current"`` the output is H divided by the load's impedance at each frequency, in A, so
with a C it is the current into R and C together.

**A port from a .s1p**. A ``.s1p`` is one port, and the reference on its option line (50 ohm when it states
none) says what it holds. In ``z0_ohm`` it is one leg's reflection, the usual way a photodiode's or a TIA's port is written: for
two equal legs one leg's reflection in ``z0_ohm`` is the pair's in 2 ``z0_ohm``, the same number, so it is taken as is. In
2 ``z0_ohm`` it is the pair's port. In any other reference it is read as one leg, renormalized to ``z0_ohm``, and a warning
names the reference, the reading taken and the other. ``s1p_as`` (``"single_ended"`` or ``"differential"``) reads a file the
other way, in any reference, and warns where the reference is not that reading's. The reading matters: a leg's 50 ohm file read
as the pair's puts the pair at one leg's impedance, half the true one (on the 100G pluggable's photodiode, 10 kohm across 40 fF
per leg, its reflection more than 0.5 off), and a pair's file read as one leg puts it at twice. A ``.s1p`` has no common mode.

**Blocks.** :class:`~linkelf.blocks.network.PackageNetwork` is :func:`~linkelf.core.signal.analog.channel.package_chain_s2p`: shunt capacitances (93A-8), a
series inductance (93A-9a, 802.3ck), transmission lines (93A-9 to 93A-14), assembled as in (93A-15), (93A-16) and,
with 802.3ck, (93A-15a), (93A-16a) to (93A-16c). The die's resistor is not in it: that is a port.
:class:`~linkelf.blocks.network.BoardNetwork` is :func:`~linkelf.core.signal.analog.channel.board_s2p`, a shunt C, a line and a shunt C. All these
equations were read against the text of Annex 93A and its 802.3ck amendment.

**Passive parts.** A resistor, inductor or capacitor is a network too, so it cascades with what is around it and its
reflections are kept. With :math:`Z_d` = 2 ``z0_ohm``, a series impedance Z and a shunt admittance Y give

.. math::

   S_{11}^{\mathrm{series}} = \frac{Z}{Z + 2 Z_d}, \quad S_{21}^{\mathrm{series}} = \frac{2 Z_d}{Z + 2 Z_d}, \qquad
   S_{11}^{\mathrm{shunt}} = \frac{-Y Z_d}{Y Z_d + 2}, \quad S_{21}^{\mathrm{shunt}} = \frac{2}{Y Z_d + 2},

with S22 = S11 and S12 = S21 (:func:`~linkelf.core.signal.analog.sparams.series_impedance_s2p`,
:func:`~linkelf.core.signal.analog.sparams.shunt_admittance_s2p`). The series inductance of Eq. (93A-9a) and the shunt capacitance of
Eq. (93A-8) are two cases of these.

Z(f) and Y(f) are data, so that a link can be written out (:doc:`index`, "Links as data"), and take one of two forms. Three
numbers, R, L and C, in series for a series part (:func:`~linkelf.core.signal.analog.network.series_rlc_impedance`) and in parallel for a shunt
part (:func:`~linkelf.core.signal.analog.network.parallel_rlc_admittance`), which are the block's knobs. Or a table, a
:class:`~linkelf.core.types.Response` of kind ``"frequency"`` in ohm or siemens, which reaches any Z(f). The numbers take any grid. A
table has a range, so it gives its grid as ``measured_f_hz``, and a section is never extended past it.

Z and Y are what the differential mode sees. ``per_leg=True`` says the values are one part on each leg, as a data sheet
gives them, and :func:`~linkelf.blocks.network.ac_cap` is built that way. With ``ports=4`` both legs are equal, so nothing
converts:

.. list-table::
   :header-rows: 1
   :widths: 34 22 22 22

   * - Part
     - The differential mode sees
     - The common mode sees
     - SCC
   * - Series, ``per_leg=False``: Z / 2 on each leg
     - Z
     - Z / 4, in ``z0_ohm`` / 2
     - equals SDD
   * - Series, ``per_leg=True``: Z on each leg
     - 2 Z
     - Z / 2, in ``z0_ohm`` / 2
     - equals SDD
   * - Shunt, ``per_leg=False``: Y between the legs
     - Y
     - nothing
     - a through
   * - Shunt, ``per_leg=True``: Y from each leg to ground
     - Y / 2
     - 2 Y, in ``z0_ohm`` / 2
     - equals SDD

**AC coupling.** AC coupling blocks DC, with a corner far below a section's grid step. :func:`~linkelf.blocks.network.ac_cap` is a
capacitor with its ESR and ESL on each leg, so its corner in a matched path is :math:`1 / (2 \pi Z_d C)`, 16 kHz for 100 nF in 100 ohm, and a
bias-tee inductor to ground blocks DC the same way. The section keeps the S-parameters, but a corner that far below the step does not fit in
the section's FIR, whose window is 1 / (step): a bin at or near 0 at DC would fold the whole tail into 100 ns, as a false baseline. So when
H(0) is at most 1 % of H at the grid's first step, and H(f) is flat to 1 % from that step to its second, the FIR takes H(f) above DC and
treats DC as a grid with no DC point does, and a run warns. ``NetworkSection.dc_null_omitted`` reports this: a read-only result worked out
from the response, not a setting. It is per section, so one such part in a cascade sets it for the whole section, and data with no DC point
never sets it, having no H(0) to read. A corner the window can hold keeps its null. A section therefore has no baseline wander of its own.

A configured link holds the corner in a slow filter beside the section. :func:`~linkelf.system.config.configure` puts a
:class:`~linkelf.blocks.linear.SlowCorner` after the section of an ``ac_cap``, or of a measured network whose ``ac_coupled`` states the capacitor and the
load, by its knob or by a profile's parameter of that name. Measured data that starts above the corner cannot show a capacitor, so nothing detects one: not
stated behaves as off, and an explicit off beside an ``ac_cap`` is a conflict. A shelf is such a corner that is not a null: H(0) above that 1 % and at most 90 %
of H at the grid's first step, flat from there. ``NetworkSection.dc_shelf`` names it. The FIR keeps that bin, so a run warns of a false baseline, until the path
states AC coupling, when the bin goes and the corner holds the shelf.

**Sections.** The rules, from :meth:`~linkelf.blocks.link.Link.network_spans` and :meth:`~linkelf.blocks.link.Link.with_sections`:

- Adjacent blocks with a two-port view form one section on their path. A block without that view ends it. A
  load closes it, so what follows a load is a new section.
- The source is a :class:`~linkelf.blocks.network.TxPort` at the head of the run, or the ``output_port`` of the block before. The load is an
  :class:`~linkelf.blocks.network.RxPort` at the end of the run, or the ``input_port`` of the block after. With neither, that end is matched
  to the reference, a source is Thevenin and a load senses voltage.
- A section's name is the block's own for one block, ``first..last`` for several.
- Refused, each with a message: two declarations of one end, a port declared by a member, a source termination
  inside a section, a member with noise, a live setting on a member, a route to a member, a block on two paths, and
  an aggressor that joins inside a section. An aggressor may join at a section's input or after it.

**Grid** (:func:`~linkelf.core.signal.analog.network.section_grid`). Computed blocks take any grid. All measured grids equal: that
grid, unchanged, so nothing is interpolated. Different grids: the overlap of their ranges at the smallest step of
any of them, never extrapolated. No measured block: 0 to the engine's Nyquist frequency at 10 MHz or less.

**Time domain.** H(f) becomes a long FIR (:func:`~linkelf.core.signal.analog.network.impulse_of_response`) under
:class:`~linkelf.core.signal.analog.network.ResponseRules`, whose defaults are a COM sheet's: truncation at 1e-3 of the peak, no length
limit, causality measured but not enforced.

**Truncation**. The tail is cut by a threshold and a length limit in UI, counted from the response's first sample, and
the length used is the shorter of the two. Both are profile values (:func:`~linkelf.profiles.design.section_rules`), and a run gives
each section its profile's rule:

.. list-table::
   :header-rows: 1
   :widths: 40 20 40

   * - Rule
     - Threshold
     - Length limit
   * - Standard profile, the sheet's
     - 1e-3
     - None
   * - Design profile
     - 1e-5
     - 4096 UI
   * - No profile: ``with_sections()`` or ``NetworkSection`` on its own
     - 1e-3
     - None

A design's values are ``section_truncation_threshold`` and ``section_truncation_length_ui``, None for no limit; a standard's threshold
is its sheet's when the sheet states one. On a 40 mm lossy line 1e-3 keeps 90 taps and loses 2.6 % of the DC gain to the slow skin-effect
tail; 1e-5 keeps 761 taps, 95 UI at 8 samples per UI, and loses 0.2 %. Each run reports every section in
``values["sections"]`` (:class:`~linkelf.blocks.network.SectionTruncation`: the length, what the threshold alone keeps, whether the limit
cut, the tail energy dropped, and the dropped tail read as ISI: the sum of magnitudes and the RMS of its UI-spaced samples at the
cursor's phase, over the cursor of the section's own pulse). It warns when the limit cuts, and when the dropped tail's sum is above
0.05 of the cursor (a 100 mm board at 1e-3 drops 0.074 and a 250 mm one 0.19, and both keep it at a design's 1e-5), so a
cut is never silent. ``with_sections()`` called by hand takes the
no-profile row unless it is given the profile's rules, ``with_sections(rules=section_rules(profile))``, and a link that holds its
sections runs with them, so sections built by hand with no rules can give another figure than the run's (:doc:`/guide/block_link`).

**A precursor that wraps**. The inverse transform is circular: whatever the response holds before time 0 lands at
the end of the record. A delay that falls between samples, or an inductance whose response is still large at half the sample rate,
gives a sinc-like ripple on both sides of the main sample, and the part before it wraps. Above the threshold at the record's end,
it used to keep the whole record: a FIR as long as the FFT window (5,312 UI at 53.125 GBd with a 10 MHz step) with the precursor a
window late. A section now tapers such a response over the top eighth of its band (a raised cosine to half the sample rate), finds
the precursor (the run above the threshold that reaches the record's end), drops it there and puts its sum and its first moment on the first
two taps, which keeps the DC gain and the low-frequency delay; the error grows as the frequency squared. The FIR is then as long
as the response. Measured against the section's own H(f), as the largest distance over H's peak: a lossless line of 136.5 samples
2e-5 up to 1.5 :math:`f_b`, in 18 UI; a bond wire's 0.3 nH in series, in a 100 ohm differential reference, 7e-4 up to :math:`f_b / 2` and 7e-3 up to 1.5
:math:`f_b` at 16 samples per UI (0.1 nH: 1.3e-3 and 1.2e-2, and 5e-3 and 4e-2 at 8 samples per UI, where its response is still
large at half the sample rate: such a section wants 16 samples per UI or more). A section whose record does not wrap is
transformed as before, to the bit. ``SectionTruncation`` reports the precursor (``wrapped_samples``, ``wrapped_abs_sum``).

Only a precursor is folded. A first moment is a lever: content k samples before the record's end puts k times its
size on the first two taps, so a stray sample of 2e-5 of the peak at 0.7 of a measured file's record, taken for a precursor, gave
taps of half the peak, and an echo of 1e-3 at 0.6 of the record +16.6 dB at :math:`f_b / 2`. The run at the record's end is folded
only if it is what the taper's own kernel can leave before time 0: every sample under four times the kernel's envelope (so no
longer than 41 samples at a threshold of 1e-3, 193 at 1e-5), its sum and first moment within a quarter of the peak (a unit sample's
are at most 0.21 and 0.14), and a stretch below the threshold before it that is longer than the run and the response together.
Otherwise the record is left as it was (``SectionTruncation.unfolded_samples`` counts the run), and a run warns whenever the
threshold's cut falls in the second half of the record (``late_ui``): an echo that long, a spur of a measured file, or a response
the record does not hold; a higher threshold or a length limit drops it, a finer frequency step gives a response room to end. With
the precursor gone the threshold cuts such a section like any other, so its DC gain is short by its dropped tail (below).

**The cut and the DC gain**. A lossy line's response falls as t\ :sup:`-3/2` (the skin effect), so what a threshold
drops is small sample by sample and not in sum, and the FIR reads a constant level, and content below about 1 / (its length), low
by that sum. ``SectionTruncation.dc_shortfall`` is the dropped samples' signed sum over the response's largest gain, and a run
warns once per section above 1 % (``SECTION_DC_LIMIT``); the linear view is exact, and a link that is AC coupled after the
section is unaffected. A lower threshold or a longer limit keeps more of the response.

.. list-table:: The DC gain a section's FIR keeps (a board of the loss the tests use, 53.125 GBd)
   :header-rows: 1

   * - section, threshold
     - samples per UI
     - taps
     - DC gain kept
   * - 10 mm of board, 1e-3
     - 16
     - 84
     - 0.9816
   * - 10 mm of board, 1e-3
     - 32
     - 145
     - 0.9755
   * - 10 mm of board, 1e-5
     - 16
     - 450
     - 0.9956
   * - 40 mm of board, 1e-3
     - 16
     - 312
     - 0.9630
   * - 40 mm of board, 1e-5
     - 16
     - 2,095
     - 0.9923
   * - 250 mm of board, 1e-3
     - 16
     - 2,676
     - 0.9432
   * - the 100G pluggable's host channel, 1e-5
     - 16
     - 8,096
     - 0.9925

**The DC gain against H(0), and a resonance near the half rate**. ``dc_shortfall`` is a share of the response's
largest gain, so a section that peaks far above its H(0) reads small there however far its DC gain is off. A photodiode's 25 fF
and 10 kΩ, a bond of 15 pH a leg and a TIA's 20 fF input resonate at 392 GHz, a gain of 19.9 against an H(0) of 0.990. At
53.125 GBd and 16 samples per UI the half rate is 425 GHz, so the resonance lies in the band's top eighth, and the response
there is 2.5 times H(0). Its precursor wraps to the record's end, but its sum, -0.250, is above the fold's bound (0.25 of the
tapered peak, 0.220), so the record is left as it is; the threshold keeps the whole record and the limit of 4,096 UI cuts it,
dropping the wrapped precursor, whose sum is -0.145. The FIR's DC gain is then 1.135, 14.6 % over H(0), while ``dc_shortfall``
reads -0.0073, under the limit. The record itself sums to H(0): what is off is a response the grid does not hold. At 32 samples
per UI the resonance is below the top eighth, the fold takes the precursor, and the FIR's DC gain is H(0) to 3e-7.

Two fields and two notes follow from it. ``SectionTruncation.dc_error`` is the FIR's DC gain less H(0), over :math:`|H(0)|`;
H(0) is the response's own value, or where it has no DC point the value the section's rules carry it to. Where :math:`|H(0)|` is
under 1 % of the response's largest up to the symbol rate (a null at DC: a path that blocks DC, a crosstalk path) the share is
over that largest instead; a resonance above the band does not make H(0) a null. A run warns above 1 % in either sign, says over
or short, and parts the cut's share from the rest. ``SectionTruncation.half_rate_share`` is the response's largest magnitude over
the band's top eighth (the band the fold tapers), as the record holds it, over its largest to the half rate. ``peak_over_band``
is the response's largest to twice the half rate over the larger of its largest up to the symbol rate and its value at twice the
half rate: above 1 where the response peaks and falls again, a resonance, and 1 on a response flat or falling from its band or
rising to a plateau. A run warns of a resonance near the half rate where ``peak_over_band`` is above 1.1
(``SECTION_RESONANCE_OVER_BAND``) and ``half_rate_share`` above 0.02 (``SECTION_HALF_RATE_LIMIT``), says the sample rate is too
low for the section's response, and names the fewest samples per UI that hold it
(:meth:`~linkelf.blocks.network.NetworkSection.half_rate_clearance`: 25 for the section above).

The note asks for a resonance because size at the half rate alone does not part the sections the fold holds from those it does
not. A lossless line is as large at the half rate as at DC, a shunt inductor of 0.1 nH rises to its plateau there, a 0.3 nH bond
is 0.24 of its gain there at 16 samples per UI, and the fold holds each within the accuracy above. Of a sweep of 385 series-L,
shunt-C sections from 12 to 64 samples per UI, the fold could not hold 33, each a resonance in or just above the top eighth that
peaks 4.2 times or more over its band; the note warns of all 33, and every section it leaves quiet is within 1.3e-3 of
:math:`|H(0)|` up to :math:`f_b / 2` and 1.2e-2 up to :math:`1.5 f_b`, as the 0.1 nH bond at 16 samples per UI on which the
fold's accuracy was accepted. At 0.05 in place of 0.02 the quiet ones would reach 2.9e-3 and 2.6e-2. The DC note fires on the same 33 and no other.
Every design's sections are quiet at their 32 samples per UI, the fields are reported for every section, and no tap moves; the
micro-ring design's 2.5D interposer crossing, its default, is the exception: its receive side's microbumps
resonate with the pads near 480 GHz, which leaves 2.3 % of the peak in the grid's top eighth, so a run warns (34 samples per UI
clear it; the TIA's own response holds the resonance far below the slicer's band).

**A sheet's channel is cut as before**. The fold is for the sections of a design's or a hand-built link. The
channel of a sheet, a :class:`~linkelf.blocks.channel.PackagedChannel` (what a sheet lowers or configures into a link, each
crosstalk path of it too), follows the truncation the annex's method states: its record as the inverse transform gives it, cut at
the threshold (``wrapped_precursor="keep"`` is that class's default), so a sheet's figures are to the bit what they were. The same
networks in a ``NetworkSection`` get the fold, and either class takes the other's rule by that parameter. A run gives the notes
above (content late in the record, a DC gain off, a resonance near the half rate) only for a section that folds.

**A piece from data**. A package, a board trace, a connector or a passive part is its parametric model or
its S-parameters from data, never both and never neither: the same class, given its values or ``sparams=``. ``sparams=`` takes a
path, a :class:`~linkelf.blocks.network.TouchstoneFile` entry (its path, port order, ``s2p_as``, upper frequency and ``reverse``) or a
mapping of its fields, a network block already in memory, or a list of those, which the piece cascades in signal order as a
:class:`~linkelf.blocks.network.NetworkGroup`. Each file is read as :class:`~linkelf.blocks.network.TouchstoneNetwork` reads one and
renormalized to the piece's ``z0_ohm``, and a ``.s2p`` reads the way the piece's numbers read: one leg's,
``single_ended``, for a lumped part with ``per_leg=True``, and a pair's, ``differential``, elsewhere, unless its entry's ``s2p_as``
says otherwise; a 50 ohm two-port read as a pair's warns that each impedance in it then acts at half its value on each leg; ``ports=4`` asks for both modes of every part and a differential two-port refuses it;
``flip`` turns the whole piece round, its parts in reverse order and each turned, and an entry's ``reverse`` turns that file only. A
piece from data has no knob but ``bypass``: its values are the data's, so a search cannot move them. Its ``measured_f_hz`` is its
data's grid (several files: their overlap), and its section works on the overlap of its measured grids, as any section does.
:class:`~linkelf.blocks.network.ConnectorNetwork` is a connector's parametric model, a series inductance then a shunt capacitance,
or its data. :func:`~linkelf.blocks.network.touchstone_checks` says what a link's or a piece's files hold, and a run puts the same
sentences in its warnings, with each piece's model and each section's modes in ``provenance.methods``: each file's span against the
run's half sample rate, its lowest frequency and how the section's rules extend it to DC, its reference, its port order (given,
detected, or doubted where the through paths do not tell), its passivity (the largest singular value of S over 1 by more than 1e-3),
the phase step of its through path (a median turn between points of more than a quarter turn, or a phase that rises with
frequency, says the grid is too coarse for the delay), and the passivity of each section's cascade of pieces in the modes it is
cascaded in. Nothing is repaired, and causality is not checked. The user guide's page :doc:`/guide/sparameter_sections` shows the
whole flow.

Knobs
-----

The settings of a block are read when its section is built. To change one, build the section again.

S2pNetwork
~~~~~~~~~~

.. block-knobs: S2pNetwork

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
   * - ``f_hz``
     - Hz
     - required
     - increasing
     - The measured frequencies.
   * - ``s``
     - —
     - required
     - :class:`~linkelf.core.signal.analog.sparams.S2p` on ``f_hz``
     - S-parameters, port 1 towards the source, in a reference of 2 ``z0_ohm``.
   * - ``z0_ohm``
     - ohm
     - ``50.0``
     - one value per section
     - Single-ended reference.
   * - ``kappa1``
     - —
     - ``1.0``
     - not checked
     - Scale factor of the reflection at port 1 (802.3 kappa_1).
   * - ``kappa2``
     - —
     - ``1.0``
     - not checked
     - Scale factor of the reflection at port 2 (802.3 kappa_2).
   * - ``flip``
     - —
     - ``False``
     - —
     - Swap the ports.
   * - ``noise``
     - —
     - ``()``
     - must stay empty in a section
     - A section realizes no noise.
   * - ``ac_coupled``
     - —
     - ``None``
     - :class:`~linkelf.blocks.linear.AcCoupling`, ``False``, or ``None``
     - What is stated of a capacitor inside this data: its values, off, or not stated, which behaves as off. Data that starts above the corner cannot show it, so nothing detects it.

S4pNetwork
~~~~~~~~~~

.. block-knobs: S4pNetwork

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
     - text
     - The block's name in a link.
   * - ``f_hz``
     - Hz
     - required
     - increasing
     - The measured frequencies.
   * - ``s``
     - —
     - required
     - MixedS4p on ``f_hz``
     - All 16 mixed-mode terms, side 1 towards the source; differential in a reference of 2 ``z0_ohm``, common mode in ``z0_ohm`` / 2.
   * - ``z0_ohm``
     - ohm
     - ``50.0``
     - >0
     - Single-ended reference impedance.
   * - ``kappa1``
     - —
     - ``1.0``
     - >=0
     - Scales SDD11 only.
   * - ``kappa2``
     - —
     - ``1.0``
     - >=0
     - Scales SDD22 only.
   * - ``flip``
     - —
     - ``False``
     - bool
     - Swap the sides.
   * - ``noise``
     - —
     - ``()``
     - must stay empty in a section
     - A section realizes no noise.
   * - ``ac_coupled``
     - —
     - ``None``
     - :class:`~linkelf.blocks.linear.AcCoupling`, ``False``, or ``None``
     - What is stated of a capacitor inside this data: its values, off, or not stated, which behaves as off. Data that starts above the corner cannot show it, so nothing detects it.
   * - ``ports``
     - —
     - derived
     - 2 or 4
     - How the block joins a section.

TouchstoneNetwork
~~~~~~~~~~~~~~~~~

.. block-knobs: TouchstoneNetwork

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
   * - ``path``
     - —
     - required
     - a ``.s4p`` file
     - Read once. A ``.s2p`` file is one differential pair, so it goes to a port.
   * - ``z0_ohm``
     - ohm
     - ``50.0``
     - one value per section
     - Single-ended reference the file is renormalized to.
   * - ``f_max_hz``
     - Hz
     - ``inf``
     - not checked
     - Keep the data up to the first frequency at or above this.
   * - ``port_order``
     - —
     - ``None``
     - four 0-based indices
     - Order making the ports (in+, in-, out+, out-); detected when not given.
   * - ``port_delay_s``
     - s
     - ``None``
     - one per port
     - Per-port skew (:func:`~linkelf.io.touchstone.mixed_mode`).
   * - ``mode``
     - —
     - ``'dd'``
     - ``"dd"``
     - Which mixed-mode part a two-port view reads. Use ``ports=4`` for all of them.
   * - ``kappa1``
     - —
     - ``1.0``
     - not checked
     - As :class:`~linkelf.blocks.network.S2pNetwork`.
   * - ``kappa2``
     - —
     - ``1.0``
     - not checked
     - As :class:`~linkelf.blocks.network.S2pNetwork`.
   * - ``flip``
     - —
     - ``False``
     - —
     - Swap the ports.
   * - ``noise``
     - —
     - ``()``
     - must stay empty in a section
     - A section realizes no noise.
   * - ``ac_coupled``
     - —
     - ``None``
     - :class:`~linkelf.blocks.linear.AcCoupling`, ``False``, or ``None``
     - What is stated of a capacitor inside this data: its values, off, or not stated, which behaves as off. Data that starts above the corner cannot show it, so nothing detects it.
   * - ``data``
     - —
     - derived
     - —
     - The file as an :class:`~linkelf.blocks.network.S2pNetwork`.
   * - ``port_order_used``
     - —
     - derived
     - —
     - The order applied, recorded when the block is built.
   * - ``port_order_origin``
     - —
     - derived
     - —
     - Where that order came from: given, or detected.
   * - ``ports``
     - —
     - ``2``
     - 2 or 4, or ``None``
     - How many ports its measured data has per block: 2 is one differential port per side, 4 is the four pins in both modes. ``None`` takes it from the data.
   * - ``s2p_as``
     - —
     - ``'differential'``
     - ``"differential"``, ``"single_ended"``
     - How a ``.s2p`` file reads: one differential port per side, or one single-ended line.

PackageNetwork
~~~~~~~~~~~~~~

.. block-knobs: PackageNetwork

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
   * - ``length_mm``
     - mm
     - ``None``
     - per segment, die side first; 0 leaves the line out
     - Trace length.
   * - ``z_pkg_ohm``
     - ohm
     - ``None``
     - per segment
     - Differential trace impedance.
   * - ``gamma_coeffs_per_mm``
     - —
     - ``None``
     - ``[gamma_0, a_1, a_2]``
     - Loss, see :func:`~linkelf.core.signal.analog.sparams.line_propagation_per_mm`.
   * - ``tau_ns_per_mm``
     - ns/mm
     - ``None``
     - not checked
     - Trace delay.
   * - ``c_pad_f``
     - F
     - ``0.0``
     - per segment
     - Pad shunt capacitance.
   * - ``c_ball_f``
     - F
     - ``0.0``
     - per segment
     - Ball shunt capacitance.
   * - ``l_comp_h``
     - H
     - ``0.0``
     - per segment
     - Series inductance.
   * - ``c_bump_f``
     - F
     - ``0.0``
     - per segment
     - Bump capacitance.
   * - ``z0_ohm``
     - ohm
     - ``50.0``
     - one value per section
     - Single-ended reference.
   * - ``flip``
     - —
     - ``False``
     - —
     - False: the die is on port 1, a Tx package in signal order. True: an Rx package in signal order.
   * - ``noise``
     - —
     - ``()``
     - must stay empty in a section
     - A section realizes no noise.
   * - ``ports``
     - —
     - ``2``
     - 2 or 4, or ``None``
     - How many ports its measured data has per block: 2 is one differential port per side, 4 is the four pins in both modes. ``None`` takes it from the data.
   * - ``z_cm_ohm``
     - ohm
     - ``None``
     - >0, or ``None``
     - Common-mode impedance of the trace. ``None`` uses ``z_pkg_ohm``.
   * - ``sparams``
     - —
     - ``None``
     - keyword only
     - The piece's S-parameters from data in place of its parametric model: a path, a :class:`~linkelf.blocks.network.TouchstoneFile` entry or a mapping of its fields, a network block in memory, or a list of those cascaded in signal order. Its parametric model or this, never both; from data it has only ``bypass``. See "A piece from data" under "Model and equations" and :doc:`/guide/sparameter_sections`.

BoardNetwork
~~~~~~~~~~~~

.. block-knobs: BoardNetwork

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
   * - ``length_mm``
     - mm
     - ``None``
     - 0 leaves the line out
     - Trace length.
   * - ``z_c_ohm``
     - ohm
     - ``None``
     - not checked
     - Differential trace impedance.
   * - ``gamma_coeffs_per_mm``
     - —
     - ``None``
     - ``[gamma_0, a_1, a_2]``
     - Loss, see :func:`~linkelf.core.signal.analog.sparams.line_propagation_per_mm`.
   * - ``tau_ns_per_mm``
     - ns/mm
     - ``None``
     - not checked
     - Trace delay.
   * - ``c_near_f``
     - F
     - ``0.0``
     - not checked
     - Shunt capacitance at port 1 (802.3 C_0 at the device).
   * - ``c_far_f``
     - F
     - ``0.0``
     - not checked
     - Shunt capacitance at port 2 (802.3 C_1 at the connector).
   * - ``z0_ohm``
     - ohm
     - ``50.0``
     - one value per section
     - Single-ended reference.
   * - ``flip``
     - —
     - ``False``
     - —
     - False: port 1 is the device side, a Tx board in signal order. True: an Rx board in signal order.
   * - ``noise``
     - —
     - ``()``
     - must stay empty in a section
     - A section realizes no noise.
   * - ``ports``
     - —
     - ``2``
     - 2 or 4, or ``None``
     - How many ports its measured data has per block: 2 is one differential port per side, 4 is the four pins in both modes. ``None`` takes it from the data.
   * - ``z_cm_ohm``
     - ohm
     - ``None``
     - >0, or ``None``
     - Common-mode impedance of the trace. ``None`` uses ``z_c_ohm``.
   * - ``sparams``
     - —
     - ``None``
     - keyword only
     - The piece's S-parameters from data in place of its parametric model: a path, a :class:`~linkelf.blocks.network.TouchstoneFile` entry or a mapping of its fields, a network block in memory, or a list of those cascaded in signal order. Its parametric model or this, never both; from data it has only ``bypass``. See "A piece from data" under "Model and equations" and :doc:`/guide/sparameter_sections`.

ConnectorNetwork
~~~~~~~~~~~~~~~~

A connector: a series inductance then a shunt capacitance across the pair, the host's side first
(:func:`~linkelf.blocks.network.series_l` then :func:`~linkelf.blocks.network.shunt_c`, the same to the bit), or its S-parameters
from data. Both values are what the differential mode sees, as the passive parts' are by default. A section folds the parametric
model as its two parts, in the section's order, so it is bit for bit the two parts in a row; a connector from data is one block.

.. block-knobs: ConnectorNetwork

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
   * - ``l_h``
     - H
     - ``None``
     - finite, not negative
     - Series inductance, what the differential mode sees. Required without ``sparams``.
   * - ``c_f``
     - F
     - ``None``
     - finite, not negative
     - Shunt capacitance across the pair, after the inductance. Required without ``sparams``.
   * - ``z0_ohm``
     - ohm
     - ``50.0``
     - one value per section
     - Single-ended reference; with ``sparams``, the reference every file is renormalized to.
   * - ``flip``
     - —
     - ``False``
     - —
     - False: port 1 is the host's side, the inductance first. True: turned round, the capacitance first, a receive side's connector in signal order.
   * - ``noise``
     - —
     - ``()``
     - must stay empty in a section
     - A section realizes no noise.
   * - ``ports``
     - —
     - ``2``
     - 2 or 4
     - 4 adds the four-port view.
   * - ``sparams``
     - —
     - ``None``
     - keyword only
     - The connector's S-parameters from data in place of ``l_h`` and ``c_f``, as :class:`PackageNetwork`'s.

RlgcLine
~~~~~~~~

A short uniform line from its per-length RLGC law, exact at every frequency: an interposer's redistribution line,
whose characteristic impedance rises towards DC where a thin line's resistance dominates, which a line of one impedance does not
hold. The law is :math:`Z'(f) = R_{dc}\sqrt{1 + j f/f_d} + j 2\pi f L` and :math:`Y'(f) = 2\pi f C (\tan\delta + j)` per mm,
causal, and the line's ABCD matrix is taken whole, :math:`A = D = \cosh\gamma l`, :math:`B = Z' l\,\sinh(\gamma l)/(\gamma l)`,
:math:`C = Y' l\,\sinh(\gamma l)/(\gamma l)`, :math:`\gamma = \sqrt{Z'Y'}`
(:func:`~linkelf.core.signal.analog.sparams.rlgc_line_s2p`); a lossless line in its own impedance is a delay of
:math:`l\sqrt{LC}`, and at DC it is :math:`R_{dc} l` in series. Its tests check it against an independent cascade (scikit-rf's
defined-gamma line) to 1e-14. It holds no noise of its own (its thermal noise through its loss is not modelled), no coupling to a
neighbour, and nothing past a uniform line: the bumps' pads at its ends are parts of their own.

.. block-knobs: RlgcLine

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
   * - ``length_mm``
     - mm
     - required
     - 0 or more
     - The line's length; 0 is a through. A knob.
   * - ``r_dc_ohm_per_mm``
     - ohm/mm
     - required
     - 0 or more
     - Series resistance at DC, per mm.
   * - ``l_h_per_mm``
     - H/mm
     - required
     - 0 or more
     - Series inductance at high frequency, per mm.
   * - ``c_f_per_mm``
     - F/mm
     - required
     - 0 or more
     - Shunt capacitance, per mm.
   * - ``skin_corner_hz``
     - Hz
     - ``None``
     - above 0
     - :math:`f_d`, where the skin effect starts; None: :math:`R_{dc}` at every frequency.
   * - ``tan_delta``
     - —
     - ``0.0``
     - 0 or more
     - The dielectric's loss tangent.
   * - ``z0_ohm``
     - ohm
     - ``50.0``
     - one value per section
     - Single-ended reference.
   * - ``per_leg``
     - —
     - ``False``
     - —
     - False: the numbers are the differential mode's line. True: one line on each leg, as a single-ended drive's, the
       differential mode seeing twice its :math:`Z'` and half its :math:`Y'`.
   * - ``noise``
     - —
     - ``()``
     - must stay empty in a section
     - A section realizes no noise.
   * - ``ports``
     - —
     - ``2``
     - 2 or 4
     - 4 adds the four-port view, the two legs uncoupled.

EsdNetwork
~~~~~~~~~~

A pad's ESD network: the clamp a high-speed pad needs against electrostatic discharge and the network that hides its
capacitance, built from the pad's specification over a topology contract
(:class:`~linkelf.core.signal.analog.esd_contract.EsdCircuit`), not from element values. Its system level
is the clamp's capacitance, the pad's and the core's own, the termination it is designed against and a damping; the topology's
element values follow in closed form or the block refuses with the reason. Four topologies:
``"lumped"`` (:class:`~linkelf.core.signal.analog.esd_circuit.LumpedEsd`, the clamp and pad as one shunt capacitance, the earlier build), ``"peaking"`` (:class:`~linkelf.core.signal.analog.esd_circuit.SeriesPeakingEsd`, a series coil between the clamp
and the core), ``"tcoil"``, the default (:class:`~linkelf.core.signal.analog.esd_circuit.BridgedTCoilEsd`, the bridged T-coil of
Galal and Razavi, 2003: for a load C and termination R at damping :math:`\zeta`,
:math:`L_1 = L_2 = (C R^2 / 4)(1 + 1 / (4\zeta^2))`, :math:`k = (4\zeta^2 - 1) / (4\zeta^2 + 1)`,
:math:`C_B = C / (16\zeta^2)`, its input a constant R at every frequency for ideal coils) and ``"distributed"``
(:class:`~linkelf.core.signal.analog.esd_circuit.DistributedEsd`, the clamp split into sections of an artificial line). Each is
one leg's two-port, cascaded with the crossing's other pieces in 2 ``z0_ohm`` as :class:`ShuntAdmittance` with ``per_leg=True``.
A coil-bearing topology takes its coils' Q in ``device``. ``figures()`` gives the element values, the bandwidth ratio over the
lumped clamp, the return loss over ``band_hz`` and the group delay's ripple. Its law and tests are in
each topology against an independent nodal solve, the T-coil's constant input
resistance, its closed form's round trip, the refusals, planted faults.

What a TIA sees through the network is :func:`~linkelf.blocks.network.network_norton`: the source through the section's pieces
as its exact Norton equivalent per frequency, its admittance :math:`Y_s(f)` and its current gain :math:`H(f)`
from the pieces' chain matrices, not a sum of capacitances; a TIA is solved on it by
:meth:`~linkelf.blocks.analog.Tia.from_network` (:doc:`tia`).

.. block-knobs: EsdNetwork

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
   * - ``c_esd_f``
     - F
     - required
     - 0 or more
     - The clamp's capacitance its protection needs.
   * - ``termination_ohm``
     - ohm
     - required
     - above 0
     - The resistance the network is designed against: a source-series-terminated driver's output resistance, a TIA's input resistance.
   * - ``c_pad_f``
     - F
     - ``0.0``
     - 0 or more
     - The pad's own capacitance, at the pad's side.
   * - ``c_core_f``
     - F
     - ``0.0``
     - 0 or more
     - The core's own capacitance at its terminal; the core holds it (a TIA's ``c_in_f``), the T-coil's closed form counts it at its centre tap.
   * - ``topology``
     - —
     - ``'tcoil'``
     - ``"lumped"``, ``"peaking"``, ``"tcoil"``, ``"distributed"`` or a class
     - The network's topology over the contract.
   * - ``damping``
     - —
     - ``0.8660254037844386``
     - 0.6 to 1 for the T-coil
     - The response target's damping, sqrt(3) / 2 the T-coil's maximally flat group delay.
   * - ``sections``
     - —
     - ``4``
     - 1 or more
     - A distributed network's sections.
   * - ``band_hz``
     - Hz
     - ``None``
     - above 0
     - The band of its return-loss figure.
   * - ``device``
     - —
     - ``None``
     - a mapping
     - The topology's device values: a coil's ``coil_q`` at ``coil_q_f_hz``.
   * - ``core_port``
     - —
     - ``2``
     - 2 or 1
     - The core's terminal: 2 for a receiver's input, 1 for a transmitter's output.
   * - ``z0_ohm``
     - ohm
     - ``50.0``
     - one value per section
     - Single-ended reference.
   * - ``noise``
     - —
     - ``()``
     - must stay empty in a section
     - A section realizes no noise.
   * - ``ports``
     - —
     - ``2``
     - 2 or 4
     - 4 adds the four-port view, the two legs uncoupled.

NetworkGroup
~~~~~~~~~~~~

Networks that cascade as one block, so that a section's fold takes them as a group. The star product is associative as mathematics and
not bit for bit, so where a cascade must match another exactly the grouping has to be the same. :doc:`PackagedChannel <packaged_channel>` holds
its boards and its file in one.

.. block-knobs: NetworkGroup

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
   * - ``blocks``
     - —
     - required
     - networks on one reference
     - The members in signal order.
   * - ``kappa1``
     - —
     - ``1.0``
     - any
     - 802.3 kappa_1, on the reflection of the group at port 1.
   * - ``kappa2``
     - —
     - ``1.0``
     - any
     - 802.3 kappa_2, at port 2.
   * - ``noise``
     - —
     - ``()``
     - —
     - A section realizes none.
   * - ``ports``
     - —
     - ``2``
     - 2, 4
     - 4: adds the four-port view, with every member in both modes. kappa_1 and kappa_2 have no rule there.

SeriesImpedance
~~~~~~~~~~~~~~~

A part in series with the pair. Build one with :func:`~linkelf.blocks.network.series_r`, :func:`~linkelf.blocks.network.series_l`, :func:`~linkelf.blocks.network.series_c` or
:func:`~linkelf.blocks.network.ac_cap`.

.. block-knobs: SeriesImpedance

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
   * - ``r_ohm``
     - ohm
     - ``0.0``
     - finite, >= 0
     - Series resistance; a knob.
   * - ``l_h``
     - H
     - ``0.0``
     - finite, >= 0
     - Series inductance; a knob.
   * - ``c_f``
     - F
     - ``inf``
     - > 0
     - Series capacitance, ``inf`` for none; a knob.
   * - ``table``
     - —
     - ``None``
     - a ``Response`` of kind ``"frequency"`` in ``"ohm"``
     - Z(f) instead of the numbers.
   * - ``z0_ohm``
     - ohm
     - ``50.0``
     - one value per section
     - Single-ended reference.
   * - ``per_leg``
     - —
     - ``False``
     - —
     - True: the values are one part on each leg, so the differential mode sees 2 Z.
   * - ``ports``
     - —
     - ``2``
     - 2 or 4
     - 4 adds the four-port view.
   * - ``sparams``
     - —
     - ``None``
     - keyword only
     - The part's S-parameters from data in place of its numbers or table, as :class:`PackageNetwork`'s; give no numbers or table with it. ``per_leg=True`` reads its files as one leg's. A part has no ``flip``: an entry's ``reverse`` turns a file.

ShuntAdmittance
~~~~~~~~~~~~~~~

A part across the pair, or from each leg to ground. Build one with :func:`~linkelf.blocks.network.shunt_r`, :func:`~linkelf.blocks.network.shunt_l` or
:func:`~linkelf.blocks.network.shunt_c`.

.. block-knobs: ShuntAdmittance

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
   * - ``r_ohm``
     - ohm
     - ``inf``
     - > 0
     - Parallel resistance, ``inf`` for none; a knob.
   * - ``l_h``
     - H
     - ``inf``
     - > 0
     - Parallel inductance, ``inf`` for none; a knob.
   * - ``c_f``
     - F
     - ``0.0``
     - finite, >= 0
     - Parallel capacitance; a knob.
   * - ``table``
     - —
     - ``None``
     - a ``Response`` of kind ``"frequency"`` in ``"S"``
     - Y(f) instead of the numbers.
   * - ``z0_ohm``
     - ohm
     - ``50.0``
     - one value per section
     - Single-ended reference.
   * - ``per_leg``
     - —
     - ``False``
     - —
     - False: one part between the legs. True: one part from each leg to ground, so the differential mode sees Y / 2.
   * - ``ports``
     - —
     - ``2``
     - 2 or 4
     - 4 adds the four-port view.
   * - ``sparams``
     - —
     - ``None``
     - keyword only
     - The part's S-parameters from data in place of its numbers or table, as :class:`PackageNetwork`'s; give no numbers or table with it. ``per_leg=True`` reads its files as one leg's. A part has no ``flip``: an entry's ``reverse`` turns a file.

TxPort
~~~~~~

.. block-knobs: TxPort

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
   * - ``r_ohm``
     - ohm
     - ``None``
     - finite, not negative; 0 is an ideal voltage source
     - Termination per leg (802.3 R_d). Give this or ``sparams``.
   * - ``c_f``
     - F
     - ``0.0``
     - not negative; with ``r_ohm`` only
     - Shunt capacitance per leg (802.3 C_d), at the port, behind the resistor.
   * - ``sparams``
     - —
     - ``None``
     - a ``.s1p`` or ``.s2p`` file; keyword only
     - Instead of ``r_ohm`` and ``c_f``. A ``.s1p`` is one leg's or the pair's by its reference, see ``s1p_as``.
   * - ``path``
     - —
     - ``None``
     - as ``sparams``
     - The old name of ``sparams``, still accepted.
   * - ``z0_ohm``
     - ohm
     - ``50.0``
     - one value per section
     - Single-ended reference.
   * - ``f_max_hz``
     - Hz
     - ``inf``
     - not checked
     - Keep a file's data up to the first frequency at or above this.
   * - ``noise``
     - —
     - ``()``
     - must stay empty in a section
     - A section realizes no noise.
   * - ``measured``
     - —
     - derived
     - —
     - ``(f_hz, gamma)`` read from a file.
   * - ``kind``
     - —
     - ``'thevenin'``
     - ``"thevenin"``, ``"norton"``; Norton needs ``r_ohm`` above 0
     - What the input waveform is, see Model and equations.
   * - ``edge``
     - —
     - ``None``
     - :class:`~linkelf.blocks.network.GaussianEdge`, Thevenin only
     - The driver's transition, Eq. (93A-46), in the section's one transfer function: a sheet's reference link's (its die port,
       whenever the sheet gives T_r above 0). A transmitter's own edge lives on the transmitter
       (:class:`~linkelf.blocks.transmitter.PamTransmitter` ``edge``); both on one lane warn
       (:class:`~linkelf.blocks.analog.TxFrontEndDoubleCountWarning`).
   * - ``side``
     - —
     - derived
     - —
     - ``"source"``.
   * - ``port_order_used``
     - —
     - derived
     - —
     - The order applied to a file, recorded when the block is built.
   * - ``port_order``
     - —
     - ``None``
     - indices or named pins
     - Which file ports are (in+, in-, out+, out-), given as indices or as pin names. Detected from the file when not given, and the order used is recorded.
   * - ``r_cm_ohm``
     - ohm
     - ``None``
     - >0, or ``None``
     - Common-mode termination. ``None`` follows the differential one.
   * - ``c_cm_f``
     - F
     - ``None``
     - >=0, or ``None``
     - Common-mode capacitance. ``None`` follows ``c_f``.
   * - ``z_ohm``
     - ohm
     - ``None``
     - a function of frequency or a circuit; keyword only
     - The impedance per leg as a function of frequency, in place of ``r_ohm`` and ``c_f`` or a file; one leg's, so no common mode.
   * - ``s1p_as``
     - —
     - ``None``
     - ``"single_ended"``, ``"differential"``, or ``None``; a ``.s1p`` only; keyword only
     - What a ``.s1p`` holds: one leg's reflection, or the pair's port. ``None``: its reference says, one leg's in ``z0_ohm``, the pair's in 2 ``z0_ohm``, one leg's with a warning in any other.

RxPort
~~~~~~

.. block-knobs: RxPort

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
   * - ``r_ohm``
     - ohm
     - ``None``
     - positive and finite
     - Termination per leg (802.3 R_d). A virtual ground is a small value, a high-impedance input a large one.
   * - ``c_f``
     - F
     - ``0.0``
     - not negative; with ``r_ohm`` only
     - Shunt capacitance per leg (802.3 C_d).
   * - ``sparams``
     - —
     - ``None``
     - a ``.s1p`` or ``.s2p`` file; keyword only
     - Instead of ``r_ohm`` and ``c_f``. A ``.s1p`` is one leg's or the pair's by its reference, see ``s1p_as``.
   * - ``path``
     - —
     - ``None``
     - as ``sparams``
     - The old name of ``sparams``, still accepted.
   * - ``z0_ohm``
     - ohm
     - ``50.0``
     - one value per section
     - Single-ended reference.
   * - ``f_max_hz``
     - Hz
     - ``inf``
     - not checked
     - Keep a file's data up to the first frequency at or above this.
   * - ``noise``
     - —
     - ``()``
     - must stay empty in a section
     - A section realizes no noise.
   * - ``measured``
     - —
     - derived
     - —
     - ``(f_hz, gamma)`` read from a file.
   * - ``sense``
     - —
     - ``'voltage'``
     - ``"voltage"``, ``"current"``
     - What the receiver reads. The section's output is in V or in A accordingly.
   * - ``side``
     - —
     - derived
     - —
     - ``"load"``.
   * - ``port_order_used``
     - —
     - derived
     - —
     - The order applied to a file, recorded when the block is built.
   * - ``port_order``
     - —
     - ``None``
     - indices or named pins
     - Which file ports are (in+, in-, out+, out-), given as indices or as pin names. Detected from the file when not given, and the order used is recorded.
   * - ``r_cm_ohm``
     - ohm
     - ``None``
     - >0, or ``None``
     - Common-mode termination. ``None`` follows the differential one.
   * - ``c_cm_f``
     - F
     - ``None``
     - >=0, or ``None``
     - Common-mode capacitance. ``None`` follows ``c_f``.
   * - ``z_ohm``
     - ohm
     - ``None``
     - a function of frequency or a circuit; keyword only
     - The impedance per leg as a function of frequency, in place of ``r_ohm`` and ``c_f`` or a file: a modelled input, a shunt-feedback TIA's Z_in(f), which :meth:`Tia.from_shunt_feedback <linkelf.blocks.analog.Tia.from_shunt_feedback>` gives its own port. No port carries thermal noise here: a modelled input carries none, the TIA's own noise being its own.
   * - ``s1p_as``
     - —
     - ``None``
     - ``"single_ended"``, ``"differential"``, or ``None``; a ``.s1p`` only; keyword only
     - What a ``.s1p`` holds: one leg's reflection, or the pair's port. ``None``: its reference says, one leg's in ``z0_ohm``, the pair's in 2 ``z0_ohm``, one leg's with a warning in any other.

NetworkSection
~~~~~~~~~~~~~~

.. block-knobs: NetworkSection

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
   * - ``blocks``
     - —
     - required
     - two-port blocks in signal order, one reference
     - What it cascades.
   * - ``timebase``
     - —
     - required
     - :class:`~linkelf.core.types.TimeBase`
     - The engine's grid.
   * - ``source``
     - —
     - ``None``
     - :class:`~linkelf.blocks.network.TxPort`
     - None: a Thevenin source matched to the reference.
   * - ``load``
     - —
     - ``None``
     - :class:`~linkelf.blocks.network.RxPort`
     - None: a load matched to the reference, voltage sensed.
   * - ``f_hz``
     - Hz
     - ``None``
     - increasing
     - The grid to work on. None: :func:`~linkelf.core.signal.analog.network.section_grid`.
   * - ``f_step_hz``
     - Hz
     - ``10000000.0``
     - positive
     - Largest step when no block is measured. It sets how long a reflection tail the section can hold.
   * - ``rules``
     - —
     - ``ResponseRules()``
     - :class:`~linkelf.core.signal.analog.network.ResponseRules`
     - How H(f) leaves the grid, and how its tail is cut: a threshold and a length limit in UI. A run gives the profile's.
   * - ``block_len``
     - samples
     - ``None``
     - positive integer
     - FFT block of the overlap-save filter, as :class:`~linkelf.blocks.linear.ConvolutionFIR`.
   * - ``noise``
     - —
     - ``()``
     - —
     - Passed to the linear view. No engine takes it: a time-domain run does not draw it and a statistical run does not weigh
       it, and each raises a :class:`~linkelf.blocks.noise.BlockNoiseNotTakenWarning` and says so in its result's warnings.
   * - ``wrapped_precursor``
     - —
     - ``'fold'``
     - ``"fold"``, ``"keep"``
     - A precursor that wraps to the record's end is folded onto the first taps before the cut, or the record is kept as
       the inverse transform gives it (a sheet's channel's rule).
   * - ``response``
     - —
     - derived
     - —
     - The :class:`~linkelf.blocks.network.NetworkResponse`: the cascade and H(f).
   * - ``impulse``
     - —
     - derived
     - —
     - The FIR, with the correction and truncation levels of the response step.
   * - ``fir``
     - —
     - derived
     - —
     - The :class:`~linkelf.blocks.linear.ConvolutionFIR` the process view runs.
   * - ``ports``
     - —
     - ``None``
     - 2 or 4, or ``None``
     - ``None``: 2, or 4 as soon as a member has ``ports=4``. ``ports=2`` gives the differential-only cascade of the same blocks.

Noise
-----

None. A network section realizes no noise, so the noise of a lossy network is left out. Noise declared on a member
is refused (``Link.check``), and noise placed inside a section is refused by the engine. Declare it on the far side
of the block that closes the section.

Engine views
------------

**Time-domain engine (process view).** A run calls :meth:`~linkelf.blocks.link.Link.with_sections` after it has settled Off and Fixed loops,
so a setting they hold is what the section cascades, with the truncation of the run's profile (the table above). The members have no
process view: only the section does. It runs the FIR by overlap-save, checks the input's unit against its source's and tags the
output with its load's.

**Statistical engine, on a sheet.** A sheet's link reaches the engine as the sheet's setup, which :func:`~linkelf.system.lower.lower`
makes from the link. The setup assembles the same structure from the COM config sheet's parameters (``channels._packaged``,
``_add_boards``, :func:`~linkelf.core.signal.analog.channel.packaged_channel_s2p`), with the same functions underneath, and a test
holds the two paths equal. A :doc:`PackagedChannel <packaged_channel>` is the sheet's channel as blocks: it is compared with what the sheet's
reader gives, as a whole, and refused when it differs. Any other network block on a sheet's link is not the sheet's, and is refused,
naming it.

**Statistical engine, on a link.** A walk builds the sections at its start as the time domain does, with the same truncation. A section's FIR shapes the pulse and its H(f) the spectrum of a source before it. ``ac_coupled`` puts a :class:`~linkelf.blocks.linear.SlowCorner` after the section, through :func:`~linkelf.system.config.configure`.

**Linear view.** Only :class:`~linkelf.blocks.network.NetworkSection` has one: H(f) as cascaded, and moved by ``rules`` onto any other grid, so a
measured block is never extended on its own. Its note states the FIR's truncation against it. No engine calls
it today; tests do.

**Two-port and one-port views.** ``two_port(f_hz)`` gives an :class:`~linkelf.core.signal.analog.sparams.S2p`, port 1 towards the
source. ``reflection(f_hz)`` and ``impedance(f_hz)`` give a termination's Gamma and differential impedance. A measured
block gives its own data on its own grid and interpolates inside its range otherwise.
``measured_f_hz`` is its grid, or None for a computed block.

**Four-port view.** ``four_port(f_hz)`` gives a :class:`~linkelf.core.signal.analog.sparams.MixedS4p`: all 16 mixed-mode terms, so conversion in one block can pass through or reflect off the next and come back as differential signal. A section with ``ports=4`` cascades them and converts once, and its through includes what went to common mode and came back. What stays in common mode at the load reaches no waveform, because the receiver reads the differential mode; it is available as ``section.modes``. With no conversion the result equals the two-port path. ``ports=2``, the default, runs the differential and common-mode passes separately.

.. list-table::
   :header-rows: 1
   :widths: 22 30 24 24

   * - Setting
     - ``process``
     - ``linear()``
     - Statistical engine
   * - Trace, capacitor and inductor values
     - In the section's FIR.
     - In H(f).
     - On a sheet, a network block that is not a :doc:`PackagedChannel <packaged_channel>` is refused, whatever its values (the sheet's
       package and board are the PackagedChannel's, compared with the sheet's as a whole). On a link, in the section a walk builds as
       the time domain does: its FIR on the pulse, its H(f) on a source's spectrum.
   * - ``kappa1``, ``kappa2``
     - In the cascade.
     - In H(f).
     - On a sheet, the block is refused (a PackagedChannel's are compared with the sheet's ``kappa1``, ``kappa2``). On a link, in the
       section's cascade.
   * - ``r_ohm``, ``c_f``
     - In the conversion.
     - In H(f).
     - On a sheet, a port of its own is refused (a PackagedChannel's die is compared with the sheet's ``R_d``, ``C_d``). On a link,
       in the section's conversion.
   * - ``kind``, ``sense``
     - Drive, output unit.
     - Unit of H(f).
     - On a sheet, a port of its own is refused (the sheet's channel is driven Thevenin and sensed in volts). On a link, the
       section's drive and the unit of its output, as in the time domain.
   * - ``rules``
     - Impulse response and its truncation.
     - Moves H(f) to another grid.
     - On a sheet, a section of its own is refused; a PackagedChannel's truncation is compared with the sheet's, or held to the
       profile's by configure where it names one. On a link, a section the link holds keeps its own; one a walk builds takes the
       profile's (:func:`~linkelf.profiles.design.section_rules`), as a time-domain run does.

Loop and modes
--------------

No loop drives these blocks. A measured :doc:`Ctle <ctle>` or :doc:`Vga <vga>` in a section may be Off or
Fixed: those are settled before the section is built. A Live setting would need the section cascaded again during
the run, so it is refused, and so is a route to a member.

Relation to the standard
------------------------

The section is the assembly of 93A.1.2, the cascade of 93A.1.2.1, the package model of 93A.1.2.4, and the terminations of
93A.1.3. Sheet parameters: ``R_0``, ``R_d``, ``C_d``, ``C_b``, ``L_s``, ``C_p``, ``z_p`` and ``Z_c`` per
package case, ``package_tl_gamma0_a1_a2``, ``board_tl_gamma0_a1_a2``, ``C_0``, ``C_1``, ``z_bp``, ``kappa1``,
``kappa2``. A trace of length 0 leaves the line out, which is the same as a through.

Verification switches (``chan-ht-one-pass``). It is on the statistical engine's Gaussian filter H_t, Eq. (93A-46),
not on these blocks.

Validation
----------

Unit tests:

- 40 tests: terminations, Norton sources and current-sensing loads against
  closed forms in chain matrices, a different route from Eq. (93A-18); the ripple a product per block misses, at the
  right period; the line of total length; order reversal, reciprocity, passivity.
- 23 tests: each block against its function, file reading, settings.
- 33 tests: blocks built from a measurement. With S12 = 0 a downstream mismatch
  leaves the upstream reflection unchanged bit for bit.
- 18 tests: finding sections, refusals, the views.
- 46 tests: the functions underneath.
- 8 tests: sections in a run.
- Tests: a piece from data: every piece class from a path, an entry, a block
  and a list, the list in order, the refusals (both models, neither, a table of settings, a reference that differs, ``ports=4`` on a
  differential two-port), ``flip`` turning the whole piece and ``reverse`` one file, a two-port read differential and single ended,
  the renormalization, the port order given, detected and doubted, the passivity of a file and of a section's cascade at their
  tolerance, the phase step on a coarse long trace and its silence on a short one, and the run's provenance.
  The cascades against scikit-rf's, in the tests only, within
  1e-13. Every parametric piece of the 100G PAM4 pluggable written to a file and read back in
  its place, its sections equal to the bit on the run's grid.
- Their
  planted faults, twenty-one, each caught
  (a
  ``.s1p`` in ``z0_ohm`` read as the pair's, one in
  2 ``z0_ohm`` read as one leg, the warning's condition inverted, ``s1p_as`` ignored).
- Tests: a section's FIR against its response's H(0) and a resonance near the
  half rate, by the items as they apply to a report and two run notes: the DC gain and the resonance
  against closed forms on an RC and a series RLC, the PD-to-TIA section built by hand to the cause's numbers, the old fields
  and the taps to the bit, the reads at 12 to 32 samples per UI and the rate the note names built and one below it, the notes'
  texts in a run, every design's sections quiet at 32 (the micro-ring design's on its recorded crossing, its 2.5D one read on its own), a line, a wire, an RC, a board and a shunt inductor never warned of, a
  null at DC. Its planted faults, nine, each caught; the sweep behind the
  two limits, 385 sections.
- Tests: the passive parts against closed forms, against a single-ended 4-port built by nodal
  analysis and read through :func:`~linkelf.io.touchstone.mixed_mode`, in a section against a cascade by hand, and through a link
  spec.
- Sections against the engine's own assembly, on three channels: bit for bit on ``cov_c2m_fvlms``; bit for bit on
  ``cov_ck_mtf_c2m`` and ``cr_25dB`` with the boards grouped as the engine groups them, and within 1e-14 relative as
  one flat cascade. The impulse response equals ``chain.impulse_response`` bit for bit. A product of each block's
  S21 is off by more than 0.9 dB up to Nyquist on ``cov_c2m_fvlms``.

Saved results: 23 of 23 cases. The truncation: the standard profile's rule on three
throughs keeps 277 to 2,155 UI and loses 1.1 to 2.2 % of the DC gain. A design's rule keeps 1,147 to 4,096 UI and loses 0.5 to
0.7 %. On ``cr_25dB`` the limit cuts, 10,624 UI by the threshold alone, and drops 2.1e-7 of the energy, as it does on the 40 mm line at
53.125 GBd, 8.4e-9. The other saved results for these blocks are the test records.

Not modelled
------------

From the docstrings:

- coupled lanes: 8 ports and more, with crosstalk flowing through one network. An aggressor is a path of its own, and a crosstalk channel a file of its own on that path;
- a common-mode waveform on the path, and finite common-mode rejection at the receiver;
- the noise of a lossy network or trace;
- passivity or causality repair of measured data, and a check of causality; a rational fit of data; de-embedding;
- crosstalk through a piece's 2N-port data: a piece reads one lane of a file;
- anything time-varying in a section;
- vias beyond the two capacitances of a board;
- anything the 93A package model leaves out;
- for :class:`~linkelf.blocks.network.SeriesImpedance` and :class:`~linkelf.blocks.network.ShuntAdmittance`: a difference between the legs and the
  conversion it causes, a common-mode choke, the noise of a resistor, and the layout around the part;
- for :func:`~linkelf.blocks.network.ac_cap`: its corner in a run of a link that was not configured, so no baseline wander there;
- for :class:`~linkelf.blocks.network.TxPort`: an impedance that moves with the data or the swing, common-mode termination, return loss from
  the driver's supply, the driver's own noise;
- for :class:`~linkelf.blocks.network.RxPort`: an impedance that moves with the swing or the gain setting, common-mode termination, the
  receiver's own noise.

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import (BoardNetwork, Link, NetworkSection, PamTransmitter, RxPort, Sampler, TxPort,
...                               network_section)
>>> f = np.array([0.0, 1e9, 2e9])
>>> r = network_section([], TxPort("s", r_ohm=50.0), RxPort("l", r_ohm=150.0), f)
>>> [float(round(x.real, 12)) for x in r.h], r.unit               # 2 R_L / (R_s + R_L)
([1.5, 1.5, 1.5], 'V/V')

A link finds its sections by itself:

>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
>>> line = BoardNetwork("line", 50.0, 100.0, [0.0, 0.0, 0.0], 0.0064 / 2)
>>> link = Link.chain(PamTransmitter("tx", tb), TxPort("tx_out", r_ohm=50.0), line, RxPort("rx_in", r_ohm=50.0),
...                   Sampler("smp", tb, phase_samples=8))
>>> [s.section_name for s in link.network_spans()]
['tx_out..rx_in']
>>> link.with_sections().through
('tx', 'tx_out..rx_in', 'smp')

A passive part is one more network:

>>> from linkelf.blocks import ac_cap, shunt_c
>>> parts = Link.chain(TxPort("tx_out", r_ohm=50.0), ac_cap("cap", 100e-9, 0.02, 300e-12), line,
...                    shunt_c("pad", 80e-15, per_leg=True), RxPort("rx_in", r_ohm=50.0))
>>> [s.section_name for s in parts.network_spans()]
['tx_out..rx_in']
>>> parts.with_settings({"cap.c_f": 220e-9}).blocks["cap"].c_f
2.2e-07

Gallery: :ref:`sphx_glr_auto_examples_plot_network_cascade.py`.
