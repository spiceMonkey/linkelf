Give a link's pieces as S-parameter files
=========================================

A package, a board trace, a connector or a bond wire is a piece of a link's electrical chain. Each is either its parametric model or
its S-parameters from data, a vendor's or a field solver's Touchstone files: the same class, given its values
or ``sparams=``. The pieces of a link, from files or not, are cascaded with every reflection into one network section between its
terminations, as any run of S-parameter blocks is (:doc:`/blocks/networks`), so a link can mix files with parametric pieces freely.
A design profile names a piece's files by a parameter of its own, ``<piece>_sparams``. The example
(:ref:`sphx_glr_auto_examples_guide_plot_guide_sparameter_sections.py`) writes a trace with a skew, a connector and a package as a
user's tools would hand them over, gives them to the 100G PAM4 pluggable's receive side, and compares the link's samples at the
decision and its count of errors with the parametric link's, in the time domain.

.. raw:: html

   <pre class="mermaid">
   flowchart LR
     subgraph E["a piece's sparams="]
       F1["file 1&lt;br/&gt;path, port order,&lt;br/&gt;s2p_as, f_max_hz, reverse"]
       F2["file 2"]
     end
     F1 -->|"read: ports in order,&lt;br/&gt;renormalized to z0_ohm"| C["the piece's cascade&lt;br/&gt;in signal order"]
     F2 --> C
     C -->|"flip: the whole piece turned"| P["the piece&lt;br/&gt;PackageNetwork, BoardNetwork,&lt;br/&gt;ConnectorNetwork, a part"]
     Q["parametric pieces"] --> S
     P --> S["network section&lt;br/&gt;star product between&lt;br/&gt;its terminations"]
     S --> R["run: H(f), the pulse,&lt;br/&gt;both engines"]
     S -.->|"checks: span, DC, reference, port order,&lt;br/&gt;passivity, phase step"| W["provenance:&lt;br/&gt;warnings and methods"]
   </pre>

One piece, two models
---------------------

A piece takes its parametric values or ``sparams=``, never both and never neither; each refusal names the piece. The parametric
values keep their places, so ``PackageNetwork("pkg", 12.0, 90.0, [0.0, 1e-3, 1e-4], 0.006, c_pad_f=60e-15)`` is what it was, and
``PackageNetwork("pkg", sparams=["pkg.s2p"])`` is the same package from its file. The example builds the pluggable's host package both
ways from a file that holds the model's own values, and the two are equal on the file's grid:

.. code-block:: python

   model = PackageNetwork("host_rx_pkg", v("host_package_length_mm"), v("host_package_z_ohm"), list(v("host_package_gamma")),
                          v("host_package_tau_ns_per_mm"), c_pad_f=v("host_package_c_pad_f"))
   data = PackageNetwork("host_rx_pkg", sparams=[package])
   print("package, model and file equal on the file's grid:", np.array_equal(model.two_port(f).s21, data.two_port(f).s21))
   print("knobs:", sorted(model.knobs()), "and from data", sorted(data.knobs()))

``sparams=`` takes:

- a path;
- a :class:`~linkelf.blocks.network.TouchstoneFile` entry, or a mapping of its fields: ``path``, ``port_order``, ``s2p_as``,
  ``f_max_hz`` (keep the data up to that frequency) and ``reverse`` (read the file turned round);
- a network block already in memory (an :class:`~linkelf.blocks.network.S2pNetwork`, a
  :class:`~linkelf.blocks.network.TouchstoneNetwork`), which must be in the piece's reference;
- a list of those, cascaded in signal order inside the piece (a :class:`~linkelf.blocks.network.NetworkGroup`): a package and its
  socket, a trace and its vias, as separate files.

A mapping without a ``path`` is refused: a piece from data has no settings, so ``sparams=`` takes no table of them. A piece from data
has no knob but ``bypass`` (its values are the data's, so a search cannot move them), and asking it for a parametric knob, by
``with_settings`` or by a search, is refused as measured. :class:`~linkelf.blocks.network.ConnectorNetwork` is a connector's piece, a
series inductance then a shunt capacitance, or its data; the passive parts :class:`~linkelf.blocks.network.SeriesImpedance` and
:class:`~linkelf.blocks.network.ShuntAdmittance` (a bond wire, a pad) take ``sparams=`` too.

Port orders
-----------

LinkElf reads a four-port's ports as (in+, in-, out+, out-). A file in another order gives ``port_order``, the file's port, from 0,
for each of those in turn: a file in (in+, out+, in-, out-), as many channel files come, is ``port_order=(0, 2, 1, 3)``. Without it
a four-port's order is detected from its through paths (:func:`~linkelf.io.touchstone.detect_port_order`), and a file whose through
paths do not tell is refused; a file of more than four ports, several lanes, needs ``port_order`` to pick its lane. A given order is
checked against the through paths, and one they disagree with is kept as given and warned of
(:func:`~linkelf.io.touchstone.port_order_doubt`). Check what a piece read with :func:`~linkelf.blocks.network.touchstone_checks`,
which says the order given or detected and the doubt, and in a run's ``provenance.methods``, which names each piece's files, grids,
references and port orders:

.. code-block:: python

   board = BoardNetwork("host_rx_board", sparams=TouchstoneFile(trace, port_order=(0, 2, 1, 3)))
   for said in touchstone_checks(board):
       print(" -", said)

The reference
-------------

A piece's ``z0_ohm`` (50 ohm by default, single ended) is the reference of everything it holds: each file is renormalized to it from
the reference its option line states, and the run says so. A four-port is renormalized port by port, in ``z0_ohm``, before its modes
are taken (the differential mode in 2 ``z0_ohm``, the common mode in ``z0_ohm`` / 2). A block in memory is not renormalized: one in
another reference is refused.

Two-port files
--------------

A ``.s2p`` file is one mode of a pair. ``s2p_as="differential"`` reads it as the pair's differential mode in 2 ``z0_ohm``;
``s2p_as="single_ended"`` reads it as one of two equal legs in ``z0_ohm``, whose differential mode is the same S-parameters. Left
unsaid, a file reads the way the piece's numbers read: one leg's for a lumped part with ``per_leg=True`` (a bond
wire, a pad), a pair's elsewhere. A file in 50 ohm read as a pair's is renormalized to 100 ohm, and the run warns that each impedance
in it then acts at half its value on each leg: most 50 ohm two-ports are one leg's. A differential two-port has no common mode, so a piece with ``ports=4`` refuses it; give the four-port, or leave the
piece at ``ports=2``.

The receive direction
---------------------

A design's receive-side pieces are its transmit side's turned round: ``flip=True`` on the piece. With files, ``flip`` turns the whole
piece: its files cascaded in the reverse order, each turned. So a receive-side piece takes its files as the transmit side's, given from
the SerDes's side, and the design turns them. An entry's ``reverse=True`` turns that one file only, for a file measured the other way
round. On the parametric models ``flip`` is what it was.

Both modes
----------

``ports=4`` on a piece asks for both modes and the conversion between them, from a four-port file (a skew converts the differential
mode to the common mode). A section is cascaded in both modes when a piece of it asks for them and every piece has a four-port view;
otherwise in its differential part. A run's ``provenance.methods`` says which, for each section that holds data, and why.

What is checked, and what is not repaired
-----------------------------------------

:func:`~linkelf.blocks.network.touchstone_checks` and every run (in ``provenance.warnings``) say, for each file:

- its span against what the run needs, half its sample rate: above the data a section's H(f) is the section rules' extension, not data;
- its lowest frequency, and how the section's rules extend it to DC;
- its reference, and the reference it is read in;
- its port order, given or detected, and a doubt where the through paths do not tell;
- its passivity: the largest singular value of S over 1 by more than 1e-3, with the frequency and the value;
- its phase step: where the through path turns by more than a quarter turn between points (the median turn), or its phase rises
  with frequency, the grid is too coarse for the piece's delay, which 1 / (2 x step) bounds, and the phase between points cannot be
  known;

and for each section, the passivity of its cascade of pieces in the modes it is cascaded in. Nothing is repaired: a file that is not
passive is used as it is, and the warning says where. Causality is not checked. Not here: crosstalk through a piece's 2N-port data (a
piece reads one lane), de-embedding, and a rational fit of the data.

A design's pieces
-----------------

The 100G PAM4 pluggable (:doc:`pam4_pluggable`) names each piece of its electrical chain by a parameter, its
profile's ``SPARAMS`` rows (:func:`~linkelf.profiles.pam4_pluggable.pam4_pluggable_profile`): ``host_tx_package_sparams``, ``host_tx_board_sparams``,
``host_tx_connector_sparams``, ``module_bond_sparams``, ``module_package_sparams``, ``pd_bond_sparams``, ``pd_package_sparams`` and the
receive side's three, ``host_rx_connector_sparams``, ``host_rx_board_sparams`` and ``host_rx_package_sparams``, given from the
SerDes's side and turned round on the link. Each is empty in the reference design, the piece's parametric model; a list of entries
gives the piece its files. The optical NRZ reference link's electrical joins take files the same way (:doc:`nrz_optical_link`). The
NRZ electrical reference link keeps its own channel path, a standard's sheet's (:doc:`nrz_link`). On the MCP server a design's values
take the same entries, each file inside the server's allowed folders (:doc:`mcp_server`).

The example gives the pluggable's receive side its three files and leaves the rest of the link parametric:

.. code-block:: python

   files = {"host_rx_package_sparams": [package], "host_rx_board_sparams": [{"path": trace, "port_order": (0, 2, 1, 3)}],
            "host_rx_connector_sparams": [connector]}
   settle = max(20_000, int(8 / (2 * np.pi * v("ac_corner_hz")) * v("f_b") * 1e9))
   runs, links = {}, {}
   for label, p in (("parametric", profile), ("files", pam4_pluggable_profile(**files))):
       links[label] = configure(build_link(p, tx_jitter=False, laser_noise=False), p)
       runs[label] = TimeDomainEngine().run(links[label], Stimulus("random"), 200_000 + settle, seed=1, skip_ui=settle, record=("dfe",))
       e = runs[label].values["errors"]
       lo, hi = clustered_interval(e.bit_errors, e.n_bits, count_dispersion(runs[label].values), 0.99)
       print(f"{label}: " + (f"{e.bit_errors} errors in {e.n_bits:,} bits, BER {e.ber:.2g} (99 %: {lo:.2g} to {hi:.2g})" if e.bit_errors
                             else f"0 errors in {e.n_bits:,} bits, BER below {hi:.2g} at 99 %"))
   for what, how in runs["files"].provenance.methods:
       if what.startswith(("model of host_rx", "modes of")):
           print(f" - {what}: {how}")

Mixing files with parametric pieces
-----------------------------------

Adjacent pieces form one network section whatever their models. A section works on the overlap of its measured grids: its
parametric pieces are evaluated there, and the section's H(f) is moved to the run's grid by its rules, its extension above the data
and to DC (:func:`~linkelf.profiles.design.section_rules`). A file on the run's own grid gives what the parametric model gives: every
parametric piece of the pluggable written to a file on the run's grid and read back in its place gives its sections equal to the bit,
but for the two that hold a host connector, equal to rounding: a section folds a connector's parametric model as its two parts, the
inductance and the capacitance, as the two blocks a design gave before, and a connector's file as one block, and the star product is
associative as mathematics, not bit for bit.

A file that stops short of the run's band leaves the rest to the extension, which falls more slowly than a parametric piece's own
roll-off. The pluggable's run reaches 425 GHz. With every piece on a grid of 10 MHz to 100 GHz, the photodiode's bond has 1.2 dB
more integrated power gain, \|H(f)\|² summed over that band, than its parametric model, all of it above 100 GHz, and the figures
that noise sets move most, the receiver's sensitivity and the power margin; TDECQ moves by 0.04 dB. The same pieces on 50 MHz steps
over the whole band, where the difference is the interpolation's alone, move TDECQ by less. Where a file stops short of the run's band, check what its extension adds there. The step's record holds the
numbers.

Further
-------

- :doc:`/blocks/networks`: the network blocks, the section, the terminations and a piece from data.
- :func:`~linkelf.io.touchstone.write_touchstone` and :func:`~linkelf.io.touchstone.read_touchstone`: write and read a file.
- :doc:`/api/blocks.network`: :class:`~linkelf.blocks.network.TouchstoneFile`, :func:`~linkelf.blocks.network.touchstone_checks`,
  :class:`~linkelf.blocks.network.ConnectorNetwork`.
- :doc:`pam4_pluggable`: the design whose pieces the example gives as files.
