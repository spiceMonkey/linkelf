Using LinkElf from an AI assistant
==================================

LinkElf has a server for the Model Context Protocol (MCP), the protocol AI assistants such as Claude Code and Claude Desktop use to
call tools. With it an assistant can read a standard's values and a design's, load a channel's Touchstone files, build a link, change
it, check it, run it in either engine and read the result, by calling LinkElf's own functions: every value in its answers is the
package's, and every figure a run gives is simulated from LinkElf's models. Two examples call the same tools from Python: building and
checking a link (:ref:`sphx_glr_auto_examples_guide_plot_guide_mcp_tools.py`) and running one
(:ref:`sphx_glr_auto_examples_guide_plot_guide_mcp_runs.py`).

What it is, and what it never does
----------------------------------

The server is :mod:`linkelf.mcp_server`, the command ``linkelf-mcp``. It runs on your own machine: the assistant's client starts it
and talks to it over its standard input and output (stdio), so your channel files stay where they are.

- It reads files only in the folders you name when it starts (``--allow``), and writes only in its workspace. A path is resolved
  first, symbolic links and ``..`` included; one that leads outside is refused, whichever tool or block would open it.
- It reaches no network and sends no telemetry.
- It runs no code the assistant writes: a link is changed by typed edits (a setting, a bypass, a block named by its type with its
  fields), never by a script.
- It holds no physics. Each tool calls the package (the catalogs, the profiles, the builders, :func:`~linkelf.system.config.configure`,
  the engines' own checks) and says what it answered.
- It gives no standard's text. A profile's values cite their clause and table; the text is the standard's.

LinkElf is an independent project, not affiliated with, sponsored or endorsed by the IEEE or its 802.3 working group (the
:doc:`introduction </introduction>`); the server says so in the instructions it gives the assistant.

Installing
----------

The server is an extra of the package, since it needs the MCP Python SDK (version 2, pinned), and matplotlib for its plots (the same
as the ``viz`` extra's: ``plot`` is one of its tools, so the extra that installs the server installs what the tool draws with):

.. code-block:: console

   pip install "linkelf[mcp] @ git+https://github.com/spiceMonkey/linkelf#subdirectory=packages/linkelf"

or, from a clone of the repository, ``pip install "./packages/linkelf[mcp]"``.

In this repository's workspace, ``uv sync --all-groups`` installs it with the development tools. Without the extra, ``linkelf-mcp``
says in one line how to install it; ``import linkelf`` never loads the server or the SDK, and the server never loads matplotlib
itself: a run's worker draws its plots. Where matplotlib is missing anyway, a run keeps its figures and ``plot`` says how to install
it.

Setting it up
-------------

The command takes these options:

``--workspace FOLDER``
    Where the server keeps its handles, the links' specs and the jobs with their results. Default: a folder of your user's
    (``~/Library/Application Support/linkelf-mcp`` on macOS, ``%LOCALAPPDATA%\linkelf-mcp`` on Windows,
    ``~/.local/share/linkelf-mcp`` elsewhere).
``--allow FOLDER``
    A folder the tools may read: your channel files and COM config sheets. Give it once per folder. None by default, so a tool
    that reads a file refuses and says to start the server with one.
``--memory-gb GB``
    The memory the running jobs may take together (below, "Jobs"). Default: 60 % of the machine's memory, 9.6 GB on a 16 GB
    machine.
``--cost-gate-minutes MIN``
    A run estimated above this starts only when the assistant asks again with ``accept_cost`` (below, "The cost gate"). Default 10.
``--processes N``
    The worker count of the engines' own process pools inside a job. Default: half the machine's
    processors, at most 4.
``--results-gb GB``
    The size the jobs' folders may reach before the oldest ended jobs are removed (below, "Results"). Default 2.

For **Claude Code**, add it once, with the folders it may read (the paths are examples):

.. code-block:: console

   claude mcp add linkelf -- linkelf-mcp --allow ~/links/channels --allow ~/links/sheets

and check it with ``claude mcp list``. Where ``linkelf-mcp`` is not on the path, give the one in the environment that has the
extra (``<repository>/.venv/bin/linkelf-mcp`` in this workspace). A project can share the same set-up in its ``.mcp.json``.

For **any other MCP client** (Claude Desktop's ``claude_desktop_config.json``, or another client's file of servers), the server is a
command with its arguments, over stdio:

.. code-block:: json

   {
     "mcpServers": {
       "linkelf": {
         "command": "linkelf-mcp",
         "args": ["--allow", "/home/me/links/channels", "--allow", "/home/me/links/sheets"]
       }
     }
   }

``python -m linkelf.mcp_server`` is the same command, for a client that starts a Python with the extra installed.

The tools
---------

In the order an assistant uses them (:doc:`/api/mcp_server.tools`; the handles are :doc:`/api/mcp_server.store`'s). Each takes and gives JSON its schemas describe, with a few lines
of text beside its answer; a refusal says what was wrong and how to put it right.

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Tool
     - What it does
   * - ``list_profiles``
     - The profiles, one line each: a standard's sheet and parameter table (``sheet/802.3ck-KR``), the tests of the optical and electrical PMDs
       (``tdecq/...``, ``stressed_rx/...``, ...) and the reference designs (``design/pam4-100g-pluggable``,
       ``design/pam4-200g-siph-pluggable``, ``design/nrz-200g-mrm-cpo``). An id is ``<family>/<name>``.
   * - ``describe_profile``
     - A profile's values, units, limits and sources. A sheet profile's values come from its config sheet (``sheet=``); without one,
       its clause's parameter table and pass threshold. A design says what it is judged by: for the optical designs the bit
       error ratio, the receiver sensitivity (OMA at the target), the power margin and TDECQ (TDEC for the NRZ micro-ring
       design), and the slicer margin second.
   * - ``list_block_types``, ``describe_block_type``
     - The blocks a link is built from, each with its knobs, its fields (unit, default, range and meaning, from its page of this
       manual), its views and the signals it takes and gives.
   * - ``load_channel``
     - A channel's Touchstone files from an allowed folder (the through file and its crosstalk), kept as a channel handle: each
       file's ports and band, its loss at Nyquist (``nyquist_ghz``) and the through's insertion loss deviation from the fitted loss of
       IEEE 802.3 Annex 93A.3 over a band you give.
   * - ``create_link``
     - A link, kept as a link handle: a standard's reference receiver on a channel (``from="reference"``, with the profile's config
       sheet), the link a design profile describes (``from="profile"``, its values, and as ``options`` the corner, part and variants
       :func:`~linkelf.system.build.build_link` takes), or blocks in signal order (``from="blocks"``). A design's value ending
       ``_sparams`` gives a piece of its electrical chain its Touchstone files, each inside an allowed folder
       (:doc:`sparameter_sections`). The micro-ring design's 3D crossing is ``design_values`` ``{"integration": "3d"}``, which
       brings its own driver edge, 10 ps, unless ``driver_edge_s`` is given with it.
   * - ``describe_link``
     - A link's blocks on each path with their settings and stages, its routes, its edits and its profile.
   * - ``edit_link``
     - Typed edits, in order, giving a new link: ``set``, ``bypass``, ``insert``, ``remove``, ``replace``, and ``swap_channel`` or
       ``swap_profile``, which make the link again on another channel or profile and apply its earlier edits.
   * - ``check_link``
     - Whether the link can be configured with its profile and would run in each engine (the statistical engine on a sheet or a
       linear link, by its walk, and never on a link with a curve that is not linear; the time domain in the mode its loops need),
       with every reason one would refuse; and whether a run of it is a compliance claim.
   * - ``run``
     - One analysis of a link in one engine, as a job: it returns at once with the job's id, its estimate and its memory class
       (below, "Running a link").
   * - ``job_status``, ``cancel_job``
     - Where a job is (queued, running with its phase and its time against its estimate, finished, failed or cancelled); stop it.
   * - ``get_result``
     - A finished job's figures in the terms its field reads, its warnings, its noise budget and settings, its provenance and the
       Python that reruns it (below, "Results").
   * - ``compare_results``
     - Two or more results side by side, with what differs in their links.
   * - ``plot``
     - One of a result's plots, as an image.

The server also gives each profile's table (``linkelf://profile/<family>/<name>``) and each block type's page of this manual
(``linkelf://block/<type>``) as resources, and a finished job's summary, arrays and plots (``linkelf://job/<job>/result``,
``.../data/<name>``, ``.../plot/<kind>``).

Running a link
--------------

``run`` takes a link handle, an analysis and an engine (``statistical`` by default). Each analysis is one function of the package, and
the result is that function's, to the bit:

.. list-table::
   :header-rows: 1
   :widths: 18 16 66

   * - Analysis
     - Engine
     - What it calls, and on which links
   * - ``ber``
     - statistical
     - :func:`~linkelf.system.run.run_system` on a design's link, which searches its receiver's settings first as its profile says;
       on a link of blocks, or one a standard's config sheet configured, the engine's own run at the settings the link holds (its
       walk), with :func:`~linkelf.system.link_analysis.walk_ber` for a link of two, four or eight levels. A link with a curve that is not linear
       (the four optical designs, an optical link of blocks) is refused, naming its curved blocks: it runs in the time domain.
   * - ``ber``
     - time_domain
     - The same, counting errors over ``n_symbols`` (``seed``, and ``pattern`` on a link of blocks or a sheet's), with their 99 %
       interval.
   * - ``sensitivity``
     - time_domain
     - :func:`~linkelf.system.link_analysis.optical_sensitivity` on the optical designs' links: the receiver sensitivity (OMA at the
       target) and the power margin, counted at the target (the pluggables' and the micro-ring link's 2.4e-4), or for the optical NRZ link's 1e-12, which no
       count reaches, by a line of Q against the received power through counted points, labelled an extrapolation. The
       micro-ring link's is read against the OCI's limit, the larger of -8.2 dBm and TDEC less 9.6 dB, at TP3
       (:func:`~linkelf.system.tdec.judge_sensitivity`): met where the sensitivity's interval lies at or below -8.2 dBm, whatever the
       TDEC; above it the rule is given and no verdict, since the transmitter's TDEC is a run of its own.
   * - ``tdecq``
     - time_domain
     - :func:`~linkelf.system.tdecq.run_tdecq` on the pluggable's transmitter (``create_link`` with the option ``part`` set to
       ``transmitter``) through the test its profile names, 100GBASE-DR's or 800GBASE-DR4's.
   * - ``tdec``
     - time_domain
     - :func:`~linkelf.system.tdec.run_tdec` on the micro-ring design's transmitter (the same option) through the OCI's reference
       receiver: TDEC, OMA less TDEC, OMA, extinction ratio, transition time, overshoot and RIN_OMA first, each with its row's limit
       and whether it is met. RIN_OMA is read with the test's 21.4 dB of return loss at eight phases of the reflection; with
       ``rin_test`` false it is read with no reflector, in a fraction of the time, and reported without a verdict.
   * - ``jitter_transfer``, ``jitter_tolerance``
     - either
     - :func:`~linkelf.system.link_analysis.link_jitter_transfer` and :func:`~linkelf.system.link_analysis.link_jitter_tolerance` on
       the links with a clock recovery, the two NRZ reference links (``f_hz``), the tolerance against the mask their profile holds;
       the optical one in the time domain only. ``jitter_transfer`` takes the micro-ring link too, in the time domain at the
       frequencies ``f_hz`` gives (its profile holds no loop bandwidth to take them from, and no jitter mask).

``settings_from`` names a finished job whose settings a run takes instead of searching again: on a linear link, run the time domain
at the settings the statistical engine found, and the two engines are compared at one point; on an optical design, take the settings
one time-domain run's search found into another run. A link an engine would refuse is refused before any job,
with the engine's own reasons, as ``check_link`` gives them. ``estimate_only`` gives the estimate and the memory class and starts
nothing.

A config sheet is an input: the link it configures runs the same analyses as any link, at its settings. No result is a COM figure,
and no verdict is given against a clause's COM requirement; COM is the benchmark LinkElf's engines are checked against
(:doc:`/introduction`).

Jobs
----

Each run is a job, in a worker process of its own, so a run never holds the server. A job's record is kept in the workspace (its
analysis, link, arguments, memory class, estimate, state, process, start and end), so it outlives the call and a restart of the
server: a server that starts again keeps the results of the jobs that finished and marks failed, with the reason, the jobs that were
queued or running when it stopped (a worker still running is stopped first). A server that stops, its client closing it, stops its
running jobs the same way.

Each run has a memory class. **Heavy** (9.5 GB taken): a time-domain count of more than 8 million symbols, whose memory grows with
its length; on the micro-ring link every ``ber``, ``sensitivity`` and ``jitter_transfer`` (its run with its receiver's search held
3.5 GB on the machine this version was built on), and ``tdec`` on its transmitter above 64 samples per UI (3.8 GB at 128). **Light** (3 GB taken): everything else: the other three optical designs' time-domain runs with their
receivers' searches and their sensitivity (on that machine, called directly, the optical NRZ reference link's run held 0.71 GB, the
100G PAM4 pluggable's 1.13 GB and the 200G silicon-photonics pluggable's 1.47 GB), the electrical NRZ reference link's runs, a walk
through the pulse or of a sheet's link, TDECQ, the micro-ring transmitter's TDEC at up to 64 samples per UI, its
profile's grid (2 GB), and the NRZ reference links' jitter sweeps. The queue starts jobs in the order they were asked for, each when its class fits: one heavy job at a time, at most three light ones, and
the running classes within ``--memory-gb``. A light job does not overtake a heavy one that waits for memory. Each job is held to its
class: one whose processes hold more memory than its class is stopped, and fails with what it held. ``cancel_job`` stops a job's worker
and every process it started (an engine's pool workers among them).

The cost gate
-------------

``run`` gives an estimate before anything runs, and says what it is based on: first the times of the same kind of run measured on
this machine (each finished job adds its time to the workspace), otherwise the package's table of timings measured when this version
was built (a reference design's receiver search, one walk, a count per million symbols, the sensitivity search's trials, TDECQ, TDEC; from
seconds for a short count to some 27 minutes for the micro-ring link's sensitivity with its receiver's search). A run estimated above
``--cost-gate-minutes``, or one with no estimate (a link of blocks before its first run of that kind), is refused until the assistant
asks again with ``accept_cost``, so that it tells you the estimate first. The engines report no progress inside a run: ``job_status``
gives the phase and the time against the estimate.

Results
-------

``get_result`` leads with the figures its field reads, each the package's own value, simulated:

- a reference design: its bit error ratio against its target, its slicer margin second;
- an optical link: the bit error ratio against the target, the received OMA, and with ``sensitivity`` the receiver sensitivity (OMA
  at the target) and the power margin; TDECQ, or TDEC, is the transmitter's own run; the slicer margin comes second;
- a transmitter's TDEC: each figure with its row's limit and whether it is met (``limits``), the rows not met named in the verdict;
- a link of blocks or a sheet's link at its settings: its bit error ratio where the walk gives one, the signal's and the noise's
  amplitudes at the decision second;
- a time-domain count: its errors, its bits, its ratio and its 99 % interval;
- the CTLE by its peaking, with its g_DC beside it.

With them come every warning of the run, word for word (each says what the run left out or where a model does not hold), the noise
budget, the settings the run took, and the provenance: the package's version, the link's handle and the digest of its record, the
seeds, the engine and its options, and a short Python snippet that reruns the job without the server (it reads the link's spec from
the workspace; the worker runs exactly that snippet). Arrays (a pulse, a bathtub, a distribution, a jitter curve) are resources, CSV
with every value by its shortest exact decimal, so the summary stays small. A result is kept until you delete its job's folder
(``jobs/<job>`` in the workspace), or until the jobs' folders pass ``--results-gb``, when the jobs that ended first are removed
first; a removed job says so.

``plot`` gives one of a result's plots as an image, drawn by the run's worker with :mod:`linkelf.viz` from the run's own data: the
statistical eye's contour, the bathtub at the slicer, each path's pulse, the noise budget, the equalizers' taps, and the CTLE's
frequency response (or the clock recovery's jitter transfer). ``get_result`` lists those a result has.

From Python
-----------

The tools are Python calls too (:func:`~linkelf.mcp_server.tools.call_tool`), as the examples show. A script that runs jobs this way
starts worker processes by the "spawn" method, so, as for any such Python program, its own code belongs under
``if __name__ == "__main__":``: a worker imports the script that started it.

Handles
-------

The protocol keeps no session, so what the server holds between two calls is a handle the assistant passes back:

- a **link handle** (``link-`` and 24 hexadecimal digits) is the hash of the link's record: its spec
  (:meth:`Link.to_spec <linkelf.blocks.link.Link.to_spec>`), its profile (a standard's with its config sheet's digest, or a design's
  with the values changed), how it was made, and the digest of every file it reads. The same link has the same handle in any
  session; an edit gives another; any handle builds its link again after a restart (:mod:`linkelf.mcp_server.store`);
- a **channel handle** (``chan-...``) is its files' paths and digests; nothing is copied.

A file changed since a link was made, or one outside the folders the server was started with, is refused when the link is built
again, with what to do. Only a standard's reference link, its structure as made (no bypass, insertion, removal or replacement), is
a compliance claim; anything else is a design.

What a client sees (each tool's name, description, schemas and annotations, the resource templates and the instructions) is recorded
with the package, and a change to it is deliberate, as a change to the engines' API is.
