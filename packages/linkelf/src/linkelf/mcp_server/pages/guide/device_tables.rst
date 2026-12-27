Device tables
=============

A circuit built from its response (a TIA's stages, a CTLE's pair, a transmitter's driver) takes a few numbers from the technology
it is drawn in: how fast a device is for its gate capacitance, what its junctions add, its intrinsic gain, its noise, its supply and
how hard a switch pulls its node. A device table holds those numbers for one technology, by class of device (a core device and a
thick-oxide one), each figure by the name the vocabulary gives it, in SI, with the condition it was read at and where it comes from.
The example (:ref:`sphx_glr_auto_examples_guide_plot_guide_device_tables.py`) loads the shipped tables, reads figures from them,
compares a switch's two resistances, and writes, checks and loads a table of its own. The function pages are
:doc:`/api/devices.loader`, :doc:`/api/devices.table`, :doc:`/api/devices.checks` and :doc:`/api/devices.vocabulary`.

.. raw:: html

   <pre class="mermaid">
   flowchart LR
     TB["a process's own models&lt;br/&gt;in its test benches"] -->|"extracted:"| JSON["a table, JSON&lt;br/&gt;(the schema)"]
     PUB["papers, stated guesses"] -->|"public:, guess:"| JSON
     JSON -->|"load_device_table"| T["DeviceTable&lt;br/&gt;(checked)"]
     T -->|"value(class, figure)"| C["a circuit's figures"]
   </pre>

What a table is
---------------

:class:`~linkelf.devices.table.DeviceTable` holds a name, a description, and device classes; each class holds figures, each a
:class:`~linkelf.devices.table.TableFigure` with a value (the n-channel device's, or the one value of a figure both devices share), a
p-channel value where the figure has one, a unit, a condition and a source. :meth:`~linkelf.devices.table.DeviceTable.value` gives a
figure in SI for either device; a figure or a class the table does not hold raises an error that names the table, the class and the
figure. A table is checked when it is made and frozen after, so a table in hand is a valid one.

The figures are those of the vocabulary, :data:`~linkelf.devices.vocabulary.DEVICE_FIGURES`, the same names the circuit model library's
entries use: omega_T (the transit frequency as an angular frequency, at a stated V*), the capacitance ratios rho_dd, rho_gd and
rho_ss, gamma_n, the 1/f corner, the intrinsic gain, V*, the body factor, V_TH and Pelgrom's A_VT, g_m/W, the gate and drain
capacitances per width, the supply and the rated voltage, the channel length, an inductor's Q, and a switch's two resistances times
its width. The two resistances are apart on purpose. ``r_on_w`` is the triode figure, near V_DS = 0: what a switch passing a small
signal shows, and what its thermal noise reads. ``r_sw_w`` is the switching figure, the mean of V/I while the switch pulls its node
from the rail to mid-swing, (3/4) V_DD / I_dsat to first order, read in an inverter-discharge test bench at the class's supply: what an
edge's delay follows. It is some 2 to 3 times the first.

Each source starts with its kind: ``public:`` a published figure, cited by its authors and year; ``guess:`` a stated estimate, with
its reasoning; ``project:`` a value a design already used, kept; ``extracted:`` read from a process's own models.

How a design selects one
------------------------

A design's profile names its tables by rows: ``tx_device_table`` and ``rx_device_table`` for its two sides (a transmitter and a
receiver may be drawn in different technologies), each a shipped table's name (:func:`~linkelf.devices.loader.device_tables` lists
them) or a table file's path. A circuit may take its own over its side's: ``ctle_device_table``, ``tia_device_table`` and
``driver_device_table``, a name or a path as the side's are. Each circuit reads its topology's device class: a CTLE's pair, a TIA's
stages and a stacked or core inverter driver read ``core``, a thick-oxide inverter driver ``thick``, a push-pull pair its side's.
``tx_temperature_k`` and ``rx_temperature_k`` give a side's temperature; where a design leaves them None it is the table's
provenance's ``temperature_k`` (below), else 300 K.

What a circuit reads from its table are its devices' figures: its f_T as omega_T, its capacitance ratios, gamma_n, its 1/f corner,
its intrinsic gain, a driver's switching resistance ``r_sw_w`` with its gate and drain capacitances, its threshold, its supply and
its rating. Its bias stays the design's choice, a row of the design: the CTLE's and the TIA's stages' V*, and the receiver die's
chosen supply, which is checked between its class's ``v_dd`` and ``v_max`` and refused outside them, naming the table and the class.

Every design names its tables. The four designs with a CTLE alone (the two pluggables and the two NRZ reference links) name
``example_finfet`` at their receive side; their CTLE is at its system level by default, so no circuit reads it there, and their
figures are those they gave before. The micro-ring co-packaged design names its own working figures, the ones its device rows held,
kept as shipped tables: ``oci_design_rx`` (its receiver die's, read by the TIA), ``oci_design_ctle`` (its CTLE's pair's, which differ
from the TIA's in their noise coefficient and drain capacitance, so the CTLE names its own) and ``oci_design_tx`` (its transmit die's
core and 1.8 V devices, read by the driver); every circuit value is the one before, to the bit. The receiver die's table holds no
supply or rating, so the die's chosen supply ``die_vdd_v`` is taken as given, as before. Where no table is named the CTLE reads its
design's own rows (``ctle_f_t_hz`` and ``ctle_gamma``) as a table of its own; the TIA and the driver have no rows of their own, and
one built with no table named is refused, naming the rows that name one. ``configure`` loads each table once and names it in the run's record
(:attr:`~linkelf.system.config.ConfigRecord.device_tables`): per circuit built, the table, its digest
(:meth:`~linkelf.devices.table.DeviceTable.digest`, the same for two files that hold the same figures), the row that named it, the
temperature and the table's provenance, each a :class:`~linkelf.system.config.DeviceTableUse`.

A table is also loaded on its own by its name or path, :func:`~linkelf.devices.loader.load_device_table`.

The file and its schema
-----------------------

A table is a JSON file: ``format`` (1), ``name``, ``description``, ``classes``, and optionally ``references``, citation keys with
their authors, venue and year, and ``provenance`` (below). The package ships its schema, JSON Schema draft 2020-12, at
``linkelf/devices/schema/device_table.schema.json`` (:func:`~linkelf.devices.checks.table_schema` reads it), so a tool outside
LinkElf that extracts a table can check its file with any JSON Schema reader before LinkElf sees it. The schema is written from the
vocabulary: each figure's name, its unit, its broad physical range, and whether it takes a p-channel value.
:func:`~linkelf.devices.checks.validate` checks a table against the schema and then what a schema cannot say plainly: a name not in
the vocabulary (with the nearest one), a unit that is not the vocabulary's, a value outside its figure's broad range (stated in one
place, :data:`~linkelf.devices.vocabulary.FIGURE_RANGES`: wide enough for any real device, narrow enough to catch a slip of a unit or
a digit), a p-channel value on a figure that is one for both devices, a source without its kind, and a citation the references do
not give. Every problem is named by where it is, and all of them are reported at once. A ``grid`` over bias and length is reserved
for a later format.

Provenance
----------

A table may say where its figures were read in an optional ``provenance`` block, every field optional
(:data:`~linkelf.devices.vocabulary.PROVENANCE_FIELDS`): ``process`` and ``pdk_version`` as free text, ``corner`` (TT, SS, FF, ...),
``temperature_k`` and ``supply_v`` (numbers, each checked against a broad range,
:data:`~linkelf.devices.vocabulary.PROVENANCE_RANGES`), ``extracted_by`` (the tool and its version) and ``date`` (YYYY-MM-DD). An
extraction tool that runs a process's own models in its test benches fills the block as it writes the table: the kit's name and
version, the corner and temperature its benches ran at, the supply it biased them from, itself, and the day. A run's record carries
the block of every table its circuits read, so a result names the corner it was simulated at.

A table holds one corner. A design that is to be judged at several would name one table per corner, chosen by a row of the design;
that choice is not built yet, and a design names one table per side or circuit today.

The example tables
------------------

Two example tables ship, ``example_finfet`` and ``example_planar``, each with a core class and a thick-oxide class, every figure
present (beside them the micro-ring design's own three, above).
They are examples of assumed and published figures, not any process's data: each figure is from a published source where one was
found (scaled to the class where the description says so) and a stated guess otherwise, and its source says which. Real use extracts
a table per process, from that process's own models in its own test benches. The tables agree with themselves: their figures were
checked against each other (f_T against g_m/W and the gate capacitance, the junction ratios against the drain capacitance, the
intrinsic gain against DIBL, the 1/f corner against its coefficient, a switch's time constant, the headroom), and the manual's tests
repeat those checks on the shipped files. Most guesses are on the thick-oxide classes, for which fewer figures are published (their
junction ratios, gamma_n, the 1/f corner, the intrinsic gain, V*, the body factor, A_VT, r_on_w and a p-channel g_m/W), and on every
class's rated voltage and an inductor's Q. ``r_sw_w`` is from the first-order form on published saturation currents where those were
found (the thick classes, the planar core) and a value a design already used on the FinFET core, 0.6 kohm um, near the published 0.48
and 0.55 for n and p. Their provenance blocks leave ``process`` and ``pdk_version`` empty and call their corner typical, at
300 K.
