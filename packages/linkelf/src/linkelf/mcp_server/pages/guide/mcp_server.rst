Using LinkElf from an AI assistant
==================================

LinkElf has a server for the Model Context Protocol (MCP), the open protocol AI assistants use to call tools. Any client that speaks it,
with any model behind it, works through the server alone: what an assistant needs to know is in the server's instructions, its tools'
descriptions and their answers, so it needs neither this manual nor Python. With it an assistant can read a standard's values and a design's, load a channel's Touchstone files, build a link, change
it, check it, run it in either engine, sweep or search its settings, judge a PMD's requirements and read the result, by calling LinkElf's own functions: every value in its answers is the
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

For **any MCP client**, the server is a command with its arguments, over stdio. Most clients keep a file of servers in this form (Claude
Desktop's is ``claude_desktop_config.json``; the paths are examples):

.. code-block:: json

   {
     "mcpServers": {
       "linkelf": {
         "command": "linkelf-mcp",
         "args": ["--allow", "/home/me/links/channels", "--allow", "/home/me/links/sheets"]
       }
     }
   }

Where ``linkelf-mcp`` is not on the path, give the one in the environment that has the extra (``<repository>/.venv/bin/linkelf-mcp`` in
this workspace). ``python -m linkelf.mcp_server`` is the same command, for a client that starts a Python with the extra installed.

A client with a command of its own for this takes the same words. Claude Code's:

.. code-block:: console

   claude mcp add linkelf -- linkelf-mcp --allow ~/links/channels --allow ~/links/sheets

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
     - The profiles, one line each: a standard's sheet and parameter table (``sheet/802.3ck-KR``), a PMD's list of requirements
       (``pmd/802.3ck-KR``), the tests of the optical and electrical PMDs (``tdecq/...``, ``stressed_rx/...``, ...) and the reference designs (``design/pam4-100g-pluggable``,
       ``design/pam4-200g-siph-pluggable``, ``design/nrz-200g-mrm-cpo``; and, for exploration, ``design/pam4-400g-cpx-dr-tfln``,
       ``design/nrz-32g-vcsel-npo-mmf`` and ``design/nrz-4g-micro-led-npo``, below). An id is ``<family>/<name>``.
   * - ``describe_profile``
     - A profile's values, units, limits and sources. A sheet profile's values come from its config sheet (``sheet=``); without one,
       its clause's parameter table and pass threshold. A design says what it is judged by: for the optical designs the bit
       error ratio, the receiver sensitivity (OMA at the target), the power margin and TDECQ (TDEC for the NRZ micro-ring
       design), and the slicer margin second. A PMD gives each requirement with the test that judges it and what the test reads. A
       long profile (the micro-ring design's 288 parameters) is given without its sources; ``parameters`` names those to give whole,
       and the profile's resource holds all of it.
   * - ``list_block_types``, ``describe_block_type``
     - The blocks a link is built from, each with its knobs, its fields (unit, default, range and meaning, from its page of this
       manual), its views and the signals it takes and gives; for a block that can run as a circuit, the circuit types it takes (below,
       "Choosing a circuit").
   * - ``compare_circuits``
     - Every circuit type of a block sized on one request, side by side. It changes nothing and picks nothing.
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
       brings its own driver edge, 10 ps, unless ``driver_edge_s`` is given with it. Where its receive front end has to be solved
       first (``rx_front_stale`` set to ``solve`` at changed rows, say), the link is built as a job of several minutes: the answer
       holds the job, and ``job_status`` gives the link's handle when it has finished.
   * - ``describe_link``
     - A link's blocks on each path with their settings and stages, its routes, its edits and its profile.
   * - ``edit_link``
     - Typed edits, in order, giving a new link: ``set``, ``bypass``, ``insert``, ``remove``, ``replace``, ``circuit`` (a block's circuit
       type, sized), and ``swap_channel`` or ``swap_profile``, which make the link again on another channel or profile and apply its earlier edits.
   * - ``check_link``
     - Whether the link can be configured with its profile and would run in each engine (the statistical engine on a sheet or a
       linear link, by its walk, and never on a link with a curve that is not linear; the time domain in the mode its loops need),
       with every reason one would refuse; and whether a run of it is a compliance claim.
   * - ``run``
     - One analysis of a link in one engine, as a job: it returns at once with the job's id, its estimate and its memory class
       (below, "Running a link").
   * - ``sweep``
     - One analysis at each of a list of values of one thing, as one job (below, "Sweeping one thing").
   * - ``optimize``
     - A search of a link's settings for the engine's best figure, which keeps the link it finds (below, "Searching a link's
       settings").
   * - ``judge_pmd``
     - A PMD's compliance report on what is under test (below, "Judging a PMD").
   * - ``job_status``, ``cancel_job``
     - Where a job is (queued, running with its phase and its time against its estimate, finished, failed or cancelled), waiting up
       to ``wait_s`` seconds (50 at most) for it to end; stop it.
   * - ``get_result``
     - A finished job's figures in the terms its field reads, its warnings, its noise budget and settings, its provenance and the
       Python that reruns it (below, "Results").
   * - ``compare_results``
     - Two or more results side by side, with what differs in their links.
   * - ``plot``
     - One of a result's plots, as an image.

The server also gives each profile's table (``linkelf://profile/<family>/<name>``) and each block type's page of this manual
(``linkelf://block/<type>``) as resources, the pages of this user guide with their examples' code (``linkelf://guide/<page>``), and a
finished job's summary, arrays and plots (``linkelf://job/<job>/result``, ``.../data/<name>``, ``.../plot/<kind>``).

Choosing a circuit
------------------

A block runs at its system level, its response and its stated noise, until it is given a circuit. Every block type that takes one takes it the
same way (:mod:`~linkelf.mcp_server.circuits`): ``Ctle``, ``Tia``, a ``PamTransmitter``'s Tx FFE in its driver (its ``ffe``, a ``DriverFfe``), ``AnalogFfe``, the ``AnalogDfe``'s summer,
``DigitalCdr``'s phase interpolator, ``SwitchingDriver`` and ``EsdNetwork``. A request is plain JSON: the type by its key in the
:doc:`circuit model library </circuits/index>`, the loading, and a device table's name for the devices' figures; ``device`` holds values and
biases of your own over the table's.

.. code-block:: json

   {"op": "circuit", "block": "tx", "topology": "driver.shunt_branch",
    "loading": {"c_pad_f": 100e-15}, "device_table": "example_finfet"}

is an edit of ``edit_link``; the same without ``op`` and ``block``, as a block's ``circuit``, builds it with one in ``create_link``,
``insert`` or ``replace``. The package sizes the circuit from the block's response and its loading, or refuses with the reason.
``describe_block_type`` lists each block's types, when to choose each, every value they take with its meaning, and an example to copy.

**The type is your choice.** The server never picks one: a request without a type is refused with the types it could be. The assistant is told
to keep to this:

1. You did not ask for a circuit: it stays at the system level and says so.
2. You named a type: it uses it.
3. You want a circuit and named no type: it calls ``compare_circuits``, shows you every type's power, bandwidth, noise and refusals side by
   side, recommends one with the reason, and you decide.
4. You told it to decide: it picks by the goal you stated, the lowest power say, and reports the type and the reason.

Types of one family can need different values: a settling summer has a time constant and an integrating one a window, and only the
current-summing interpolator takes a swing. ``compare_circuits`` takes those under ``by_topology``. An interpolator's table carries its
circuit's nonlinearity, not its noise: the answer warns with the jitter left out.

The prompts
-----------

A prompt is a workflow you start by name in a client that shows them (Claude Code lists them as slash commands); it tells the
assistant which tools to call, what to ask you and how to report (:doc:`/api/mcp_server.prompts`):

.. list-table::
   :header-rows: 1
   :widths: 24 76

   * - Prompt
     - What it does
   * - ``judge_channel``
     - A channel's files against a PMD's channel rows: its loss, its ERL and, with the clause's config sheet, the clause's own
       channel row.
   * - ``design_receiver``
     - A link's receiver settings searched, the settings found read in the other engine, and what limits the link.
   * - ``compare_engines``
     - Both engines on a linear link at the same settings, and whether the count's interval holds the statistical figure.
   * - ``optical_margin``
     - An optical design's receiver sensitivity and power margin with its transmitter's test, at the design point or over a
       condition.
   * - ``bathtub``
     - How far the sampling phase and the slicer's level may move before the bit error ratio passes a target, with the plots.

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
       on a link of blocks the engine's own run at the settings the link holds (its walk), and on one a standard's config sheet
       configured the same with the sheet's transmitter and receiver noise (:func:`~linkelf.system.sheet_run.run_sheet_link`), with :func:`~linkelf.system.link_analysis.walk_ber` for a link of two, four or eight levels. A link with a curve that is not linear
       (the optical designs, an optical link of blocks) is refused, naming its curved blocks: it runs in the time domain.
   * - ``ber``
     - time_domain
     - The same, counting errors over ``n_symbols`` (``seed``, and ``pattern`` on a link of blocks or a sheet's), with their 99 %
       interval. On the micro-VCSEL and the micro-LED lane it reads the target too, bit by bit, and the verdict is that reading's
       (below, "The designs for exploration").
   * - ``sensitivity``
     - time_domain
     - :func:`~linkelf.system.link_analysis.optical_sensitivity` on the optical designs' links: the receiver sensitivity (OMA at the
       target) and the power margin, counted at the target (the pluggables' and the micro-ring link's 2.4e-4), or for the optical NRZ link's 1e-12, which no
       count reaches, by a line of Q against the received power through counted points, labelled an extrapolation. The
       micro-ring link's is read against the OCI's limit, the larger of -8.2 dBm and TDEC less 9.6 dB, at TP3
       (:func:`~linkelf.system.tdec.judge_sensitivity`): met where the sensitivity's interval lies at or below -8.2 dBm, whatever the
       TDEC; above it the rule is given and no verdict, since the transmitter's TDEC is a run of its own. The 400G link takes it with
       its DFE; the micro-VCSEL and micro-LED lanes do not.
   * - ``tdecq``
     - time_domain
     - :func:`~linkelf.system.tdecq.run_tdecq` on the pluggable's transmitter (``create_link`` with the option ``part`` set to
       ``transmitter``) through the test its profile names, 100GBASE-DR's or 800GBASE-DR4's; on the 400G link's transmitter as an
       exploration figure, through the 200G test scaled to its rate, with no limit judged.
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
with the engine's own reasons, as ``check_link`` gives them. ``estimate_only`` gives the time and the memory it is
expected to take, says what would refuse it, and starts nothing.

A config sheet is an input: the link it configures runs the same analyses as any link, at its settings, and the result says that no
search was made (``optimize`` makes one). No result of ``run``, ``sweep`` or ``optimize`` is a COM figure or a verdict against a
clause's COM requirement; COM is the benchmark LinkElf's engines are checked against (:doc:`/introduction`). A clause that sets its
channel's requirement in COM keeps that row in its compliance report, as :doc:`judge_pmd` describes.

The designs for exploration
---------------------------

Three designs have no standard to be judged by. Each is built from its profile's name like the others, with its own corners, and each result
says in its notes how far to trust it, in the words of the design's own page.

.. list-table::
   :header-rows: 1
   :widths: 24 38 38

   * - Design
     - What it takes
     - What it refuses, and what to ask instead
   * - ``pam4-400g-cpx-dr-tfln``, a 400G co-packaged or near-package link
     - ``ber`` and ``sensitivity`` in the time domain; ``tdecq`` on its transmitter, an exploration figure. The corner ``c2m_5db`` puts
       the module 5 dB further from its host, and the design value ``c2m_loss_db`` any loss between; the option ``detector`` is its 1-tap DFE (``dfe``) or its
       sequence detector (``mlsd``), ``alpha`` their target
     - The statistical engine, since its modulator's and its photodiode's curves are not linear: the time domain. ``sensitivity`` with the
       sequence detector, whose levels would not follow the light: a sweep of ``ber`` over the design value ``channel_loss_db``
   * - ``nrz-32g-vcsel-npo-mmf``, a micro-VCSEL lane (:doc:`vcsel_lane`)
     - ``ber`` in the time domain. Its corners are its driver and package, its least-energy points, a slow drive, and another fiber.
       ``check`` false leaves out the counts that check the reading, most of the run's time
     - ``sensitivity``, the straight line of Q, which leaves out the noise that grows with the light: ``ber``, whose reading gives the
       margin and the sensitivity. ``tdec``, ``tdecq``: no standard's test fits it. Its clock is ideal, so no jitter analysis
   * - ``nrz-4g-micro-led-npo``, a micro-LED lane (:doc:`micro_led_lane`)
     - ``ber`` in the time domain. Its corners are its target (``light_fec``, ``corrected``), its driver and its fiber
     - As the micro-VCSEL lane's; and ``settings_from``, since its run reads its target only where it finds its receiver's settings itself

**The two lanes' verdict** is the reading's, bit by bit: the margin at the target, in dB of received light, and the received OMA there. No
count reaches 1e-12; the errors counted are given second, and can only prove a fail.

**Their runs build the link from its profile**, so a design value changes what runs and an edit of a block would not: a link of these three
that was edited is refused, with the design values to change. The transmitter of the 400G link, which ``tdecq`` runs as it is kept, takes
edits.

**Their times**, each measured once on an arm64 machine with 16 GB that ran other work beside it, with each run's default length: the 400G
link's ``ber`` 9 s, its ``sensitivity`` 25 s and its ``tdecq`` 2.7 minutes; the micro-LED lane's ``ber`` 1.4 minutes; the micro-VCSEL lane's 5
minutes, or 1.6 with ``check`` false. All are light jobs, of 0.7 GB at most.

Sweeping one thing
------------------

``sweep`` runs one of ``run``'s analyses at each of several values of one thing, one point at a time, in one job
(:doc:`/api/mcp_server.sweeps`). ``vary`` says what the values are:

- ``setting``: a block's knob, ``name`` its ``<block>.<knob>``. A reference design's run searches its receiver, and would set the
  swept setting again, so there ``settings_from`` names a finished job of the design and the value is laid over its settings. The
  sampler's ``phase_samples`` gives a timing bathtub on a link with no clock recovery; where a loop times the sampler the run samples
  at its lock, whatever phase the block holds, so that sweep is refused, and the run's own eye width is the opening;
- ``design_value``: a value of the design's profile, a fiber's length say, the design built again at each; its receiver is searched
  again at each too, unless ``settings_from`` holds it;
- ``option``: what the design's builder takes, its corner or the NRZ link's ``length_mm``;
- ``channel``: channel handles, for a loss sweep of a standard's reference link.

Each value's link is kept, so any point can be described, edited or run alone. (``run`` with ``settings_from`` lays the job's settings
over the link's, so a single point of a design's setting sweep is run again by a sweep, not by ``run``.) The result is a table
(also a CSV resource) and a plot (``plot`` with ``kind`` ``sweep``); a point's warnings stand beside it, and a point the package
refuses keeps its reason while the others run. The estimate is the points' own, added up, so a sweep meets the cost gate as a whole.
One sweep takes at most 64 settings, or 20 of anything that builds a link again.

Searching a link's settings
---------------------------

``optimize`` searches settings for the engine's own figure, the slicer margin at the target error ratio in the statistical engine or
the fewest errors counted in the time domain, with :func:`~linkelf.system.run.run_system` and :class:`~linkelf.engines.base.GridSearch`
(every candidate) or :class:`~linkelf.engines.base.BayesianSearch` (a few, chosen as it goes: an estimate, and labelled one;
:doc:`/api/mcp_server.searches`):

- on a link of blocks, the product of the ``knobs`` listed, the other settings as the link holds them;
- on a link a standard's config sheet configured, every setting its sheet permits, or some values of some of the sheet's own axes. The
  equalizer taps are solved at each candidate, and the best is by the sheet's figure of merit for each package case. A run of the
  link it keeps gives the search's margin (within some thousandths of a dB with crosstalk). A whole sheet is
  hundreds of thousands of candidates and takes some minutes.

It keeps the link at the settings found and gives its handle, so the same link can be run in the time domain, checked or edited. A
reference design is not searched here: its own run searches its receiver as its profile says, and ``sweep`` varies its values.

Judging a PMD
-------------

``judge_pmd`` gives a PMD's compliance report (:doc:`judge_pmd`) on what you name as ``subject``: a transmitter's link, a channel handle,
the clause's reference link on its config sheet, Touchstone files of a reflection or a test fixture, a fiber optic channel's elements,
and declared values such as signaling rates and reflectances (:doc:`/api/mcp_server.judging`). It runs each test the PMD's list names
that has its input, and the report is :func:`~linkelf.system.compliance.check_compliance`'s on those tests: each row's measured value,
limit, margin and status, and the verdict. The whole report is a resource, as JSON and as a page.

- Before anything starts (``estimate_only``) it says which tests will run and what each of the others lacks.
- A test that refuses its input is left out with its reason, and the rest are reported.
- The receiver tests under a calibrated stress are not run by the server: their rows stay *not run*, so a whole PMD stays
  *incomplete*. The package's own functions run them (:doc:`judge_pmd`).
- A clause whose channel requirement is COM keeps that row, labelled as the clause labels it, where the subject gives that clause's
  own sheet on its reference link, its structure as made (another clause's sheet, or an edited link, is not taken); it searches every setting the sheet permits, some seven minutes for an 802.3ck KR sheet.

Jobs
----

Each run is a job, in a worker process of its own, so a run never holds the server. A job's record is kept in the workspace (its
analysis, link, arguments, memory class, estimate, state, process, start and end), so it outlives the call and a restart of the
server: a server that starts again keeps the results of the jobs that finished and marks failed, with the reason, the jobs that were
queued or running when it stopped (a worker still running is stopped first). A server that stops, its client closing it, stops its
running jobs the same way: a job lives as long as the session, so an assistant waits for it (``job_status`` with ``wait_s``) before it
answers.

Each run has a memory class. **Heavy** (9.5 GB taken): a time-domain count of more than 8 million symbols, whose memory grows with
its length; on the micro-ring link every ``ber``, ``sensitivity`` and ``jitter_transfer`` (its run with its receiver's search held
3.5 GB on the machine this version was built on), and ``tdec`` on its transmitter above 64 samples per UI (3.8 GB at 128). **Light** (3 GB taken): everything else: the other optical designs' time-domain runs with their
receivers' searches and their sensitivity (on that machine, called directly, the optical NRZ reference link's run held 0.71 GB, the
100G PAM4 pluggable's 1.13 GB and the 200G silicon-photonics pluggable's 1.47 GB), the electrical NRZ reference link's runs, a walk
through the pulse or of a sheet's link, TDECQ, the micro-ring transmitter's TDEC at up to 64 samples per UI, its
profile's grid (2 GB), and the NRZ reference links' jitter sweeps. A sweep is in the class of its points, which run one at a time. A
search of every setting of an 802.3ck KR sheet held 1.2 GB and is light; a compliance report that runs a transmitter in more than one
test is heavy (2.6 GB for the 100G PAM4 pluggable's). A ``tdec`` whose grid would hold more than a heavy job, above 304 samples per UI with the
test's reflector, is refused before it starts. The queue starts jobs in the order they were asked for, each when its class fits: one heavy job at a time, at most three light ones, and
the running classes within ``--memory-gb``. A light job does not overtake a heavy one that waits for memory. Each job is held to its
class: one whose processes hold more memory than its class is stopped, and fails with what it held. ``cancel_job`` stops a job's worker
and every process it started (an engine's pool workers among them).

**What one run is expected to hold** is given before it starts (``memory``), with its basis: the most the last runs of the same kind held on
this machine, otherwise the package's table (what a run of the kind held, and some 0.1 GB more for each further million symbols of a
time-domain count). A run estimated over its class's limit, or whose class is over ``--memory-gb``, is refused with what to change: for a
long count, how many symbols fit. One estimated over the memory the machine has free is started only with ``accept_cost``. The estimate is
of the runs measured, not a bound: a link that keeps more, a longer filter or more loops, can hold more than it says, and the queue's
stop is what protects the machine. While a job runs, ``job_status`` gives the most it has held so far. A job that fails for its memory says
what it held, its limit, its estimate, what the machine had free and what to change, whether the queue stopped it, Python refused it
memory, or the system stopped its worker. On Windows the queue cannot read a job's memory, so it stops none there; on macOS the memory the
system has put away (compressed or on disk) is not counted.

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
- a sweep: a row of these per value, with the plot of the first;
- a search: the figure at the settings found, the settings, and the kept link's handle (``found``);
- a PMD's report: its verdict and the rows its tests judged (``report``), with what was not run and why;
- a link of blocks or a sheet's link at its settings: its bit error ratio where the walk gives one, the signal's and the noise's
  amplitudes at the decision second, and on a sheet's link the slicer margin with them;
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

What a client sees (each tool's name, description, schemas and annotations, the resource templates, the prompts and the instructions) is recorded
with the package, and a change to it is deliberate, as a change to the engines' API is.
