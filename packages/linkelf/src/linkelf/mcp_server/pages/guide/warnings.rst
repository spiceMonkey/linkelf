Warnings
========

LinkElf warns in two ways, and both are meant to be read.

- **Python warnings.** Building a block or a link, or reading a file, in a way worth a second look raises a warning through
  Python's :mod:`warnings`: a jitter given at two levels, an S-parameter file renormalized to another reference or read in a port
  order its data do not agree with, a frequency step coarser than recommended, a test of a compliance list left out for want of an
  input. Every one is of a class under :class:`~linkelf.warn.LinkElfWarning`.
- **A run's warnings.** What a run left out, took at a value a block holds, or read where a model does not hold is said in its
  result's ``provenance.warnings``, a tuple of texts (:doc:`objects`). These are part of the answer and are not raised as Python
  warnings: nothing prints them unless one's own code does.

The example :ref:`sphx_glr_auto_examples_guide_plot_guide_warnings.py` gets one of each from a small link.

One class to filter
-------------------

:class:`~linkelf.warn.LinkElfWarning` is a ``UserWarning``, and the package's own classes derive from it
(:class:`~linkelf.blocks.transmitter.JitterDoubleCountWarning`, :class:`~linkelf.core.noise.declarations.NoiseDeclarationWarning`,
:class:`~linkelf.system.compliance.ComplianceInputWarning`, :class:`~linkelf.system.rx_interference.UnprofiledDeviceWarning`,
:class:`~linkelf.blocks.paths.PulseSpanWarning`, :class:`~linkelf.engines.statistical.walk.EdgeJitterSlopeWarning`,
:class:`~linkelf.blocks.noise.BlockNoiseNotTakenWarning`, :class:`~linkelf.core.noise.jitter.JitterNotTakenWarning`,
:class:`~linkelf.core.noise.jitter.UntrackedJitterWarning`, :class:`~linkelf.core.noise.jitter.JitterBandWarning`, :class:`~linkelf.core.noise.optical.laser.RinDoubleCountWarning`,
:class:`~linkelf.core.signal.optical.depletion.PhaseTableRangeWarning`, :class:`~linkelf.core.noise.streams.StreamRampWarning`,
:class:`~linkelf.core.noise.optical.laser.RinTableRangeWarning`,
:class:`~linkelf.core.noise.optical.laser.FrequencyNoiseTableRangeWarning`,
:class:`~linkelf.core.noise.optical.laser.FrequencyNoiseBandWarning`; and,
runtime warnings too, :class:`~linkelf.core.analysis.optical.tdecq.TdecqNotConvergedWarning` and
:class:`~linkelf.warn.LinkElfRuntimeWarning`). A warning with no class of its own is raised as the base class itself. So one filter
reaches them all, and a filter on ``UserWarning``, or on one of the classes, works as it did:

.. code-block:: python

   with warnings.catch_warnings(record=True) as caught:
       warnings.simplefilter("always")
       tx = transmitter()
   said = caught[0]
   print(f"{said.category.__name__}: {said.message}")
   print("a LinkElfWarning:", issubclass(said.category, LinkElfWarning), " a UserWarning:", issubclass(said.category, UserWarning))

.. code-block:: python

   with warnings.catch_warnings():
       warnings.simplefilter("error", LinkElfWarning)
       try:
           transmitter()
       except LinkElfWarning as stopped:
           print("stopped at:", type(stopped).__name__)

pytest takes the class by its name, on its command line or in its configuration: ``pytest -W error::linkelf.warn.LinkElfWarning``.
Python's own ``-W`` and ``PYTHONWARNINGS`` do not: they are read before an installed package can be imported, so they take
built-in classes only, and ``python -W error::UserWarning script.py`` reaches the package's warnings together with every other
user warning.

Bold and amber on a terminal
----------------------------

On a terminal the package's warnings are printed bold and in amber, so that they stand out from a run's other output. The text is
Python's own, with nothing added or taken away but the colour, and every other warning is printed exactly as Python prints it.
``import linkelf`` sets this up through :func:`warnings.showwarning`, the hook Python documents for it (:mod:`linkelf.warn` says
how). Filters, ``-W``, :func:`warnings.catch_warnings`, ``pytest.warns`` and a notebook's capture see no difference, a
:func:`warnings.formatwarning` of one's own is what gets coloured, and a :func:`warnings.showwarning` of one's own stays in charge
of every warning, the package's too.

Colour is used when the stream is a terminal, and plain text otherwise: a pipe, a file, a log, a notebook. The environment decides
before the stream does:

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Set
     - What it does
   * - ``LINKELF_COLOR=0``
     - Plain text always (also ``false``, ``no``, ``off``, ``never``). The package's own switch, read first.
   * - ``LINKELF_COLOR=1``
     - Colour always, whatever the stream (also ``true``, ``yes``, ``on``, ``always``): for a notebook, or a log viewed with a
       pager that shows colour.
   * - ``NO_COLOR`` (any text)
     - Plain text, as for every program that follows https://no-color.org.
   * - ``FORCE_COLOR`` (any text but ``0`` or ``false``)
     - Colour always; ``NO_COLOR`` is read before it, as Python itself reads the two.
   * - ``TERM=dumb``
     - Plain text.

On Windows a console takes the colour only with virtual-terminal processing on (Windows Terminal has it); one without it gets
plain text, and the console's mode is read, never changed. From Python, :func:`~linkelf.warn.disable_warning_style` turns the
styling off for the process and takes the wrapper off again, and :func:`~linkelf.warn.enable_warning_style` turns it back on.

The same look for a run's warnings
----------------------------------

:func:`~linkelf.warn.style_warning` gives any text the look, for the stream it is bound for, so the warnings one's own code prints
match the others. The example prints a walk's warnings, then shows the codes a terminal would get:

.. code-block:: python

   for text in result.provenance.warnings:
       print(f"warning: {text}")

.. code-block:: python

   text = f"warning: {result.provenance.warnings[0][:57]}..."
   before = os.environ.get("LINKELF_COLOR")
   os.environ["LINKELF_COLOR"] = "1"                   # always: as a terminal gets it
   print(repr(style_warning(text)))
   os.environ["LINKELF_COLOR"] = "0"                   # never: plain text, on a terminal too
   print(repr(style_warning(text)))

On a terminal the loop becomes ``print(style_warning(f"warning: {text}"), file=sys.stderr)``, with no switch to set.

Where the framework writes them
-------------------------------

- A compliance report (:doc:`judge_pmd`) keeps each result's warnings in its evidence (``warnings``), and its page shows them in
  the provenance column in bold and in the page's warning colour, each starting with ``warning:``.
- The MCP server (:doc:`mcp_server`) returns them as text in a ``warnings`` list beside each result, and as ``warning:`` lines in
  the result's text, for the client to show; a Python warning caught while a tool ran is there with its class's name before it
  (``LinkElfWarning: ...``).

Two limits
----------

Both are Python's own for a replaced :func:`warnings.showwarning`. While the styling is on, a ``ResourceWarning`` is shown without
the line that says where its object was allocated (``tracemalloc``'s). And a :func:`warnings.catch_warnings` block that
``import linkelf`` first runs inside takes the styling off again when it ends, since the block restores the hook it found: call
:func:`~linkelf.warn.enable_warning_style` after it. :func:`~linkelf.warn.disable_warning_style` lifts the first.
