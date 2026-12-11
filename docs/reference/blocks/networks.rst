S-parameter networks
====================

The blocks are in ``linkelf.blocks.network``: :class:`~linkelf.blocks.network.S2pNetwork`, :class:`~linkelf.blocks.network.TouchstoneNetwork`,
:class:`~linkelf.blocks.network.PackageNetwork`, :class:`~linkelf.blocks.network.BoardNetwork`, the passive parts :class:`~linkelf.blocks.network.SeriesImpedance` and :class:`~linkelf.blocks.network.ShuntAdmittance`, the terminations :class:`~linkelf.blocks.network.TxPort` and :class:`~linkelf.blocks.network.RxPort`, and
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
tail; 1e-5 keeps 21,249 taps, the whole FFT window at the 10 MHz step, and its DC gain is off by 5e-6. Each run reports every section in
``values["sections"]`` (:class:`~linkelf.blocks.network.SectionTruncation`: the length, what the threshold alone keeps, whether the limit
cut, the tail energy dropped) and warns when the limit cuts, so a cut is never silent. ``with_sections()`` called by hand takes the
no-profile row unless it is given the profile's rules, ``with_sections(rules=section_rules(profile))``, and a link that holds its
sections runs with them, so sections built by hand with no rules can give another figure than the run's (:doc:`/guide/block_link`).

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
     - required
     - per segment, die side first; 0 leaves the line out
     - Trace length.
   * - ``z_pkg_ohm``
     - ohm
     - required
     - per segment
     - Differential trace impedance.
   * - ``gamma_coeffs_per_mm``
     - —
     - required
     - ``[gamma_0, a_1, a_2]``
     - Loss, see :func:`~linkelf.core.signal.analog.sparams.line_propagation_per_mm`.
   * - ``tau_ns_per_mm``
     - ns/mm
     - required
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
   * - ``measured_f_hz``
     - Hz
     - derived
     - —
     - None: a computed block takes any grid.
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
     - required
     - 0 leaves the line out
     - Trace length.
   * - ``z_c_ohm``
     - ohm
     - required
     - not checked
     - Differential trace impedance.
   * - ``gamma_coeffs_per_mm``
     - —
     - required
     - ``[gamma_0, a_1, a_2]``
     - Loss, see :func:`~linkelf.core.signal.analog.sparams.line_propagation_per_mm`.
   * - ``tau_ns_per_mm``
     - ns/mm
     - required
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
   * - ``measured_f_hz``
     - Hz
     - derived
     - —
     - None: a computed block takes any grid.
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
     - Termination per leg (802.3 R_d). Give this or ``path``.
   * - ``c_f``
     - F
     - ``0.0``
     - not negative; with ``r_ohm`` only
     - Shunt capacitance per leg (802.3 C_d), at the port, behind the resistor.
   * - ``path``
     - —
     - ``None``
     - a ``.s1p`` or ``.s2p`` file
     - Instead of ``r_ohm`` and ``c_f``.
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
     - The driver's transition, Eq. (93A-46), in the section's one transfer function. A waveform that has its edge needs none.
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
   * - ``path``
     - —
     - ``None``
     - a ``.s1p`` or ``.s2p`` file
     - Instead of ``r_ohm`` and ``c_f``.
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
     - Passed to the linear view. The process view realizes nothing from it, so a run warns.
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
- passivity or causality repair of measured data;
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
