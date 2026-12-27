Judge a PMD
===========

A PMD's requirements are rows of profile data, the builders (the test methods) measure and judge them, and a compliance report
gathers what was run into one verdict. One call does all three: :func:`~linkelf.system.compliance.check_compliance` reads the PMD's
list, runs each test it names on what is under test, and gives the report. The example
(:ref:`sphx_glr_auto_examples_guide_plot_guide_judge_pmd.py`) judges an illustrative transmitter and channel against IEEE Std
802.3ck-2022 Clause 163 (``802.3ck-KR``) with the builders that run in seconds, by hand and then through the one call.

The requirement list
--------------------

:func:`~linkelf.profiles.compliance.compliance_list` gives a PMD's rows (:func:`~linkelf.profiles.compliance.compliance_catalog` lists
the PMDs: the electrical clauses and annexes at 100 Gb/s and 200 Gb/s per lane, and the single-mode optical PMDs). Each row names its
subclause and table, the builder that judges it, the result item it reads, whether it is required or informative, and its standing: built, to build, text needed, or not covered (outside LinkElf's present scope). The limits are read from the builders' own profile data,
never typed twice.

The builders
------------

A builder takes a link or a measured network and the name of a clause's profile, runs what the clause says, and returns a result with
its values, limits, margins and sources (:mod:`linkelf.system`). The example runs four kinds:

.. code-block:: python

   results = [run_tx_characterization(tx, KR, tx_profiles=(PAM4,), periods=6),
              check_signaling_rate(KR, "transmitter", 53.125e9, offset_ppm=20),
              check_signaling_rate(KR, "receiver", 53.125e9, offset_ppm=-60),
              run_insertion_loss_check(channel, KR),
              run_erl_check(channel, KR, "channel")]

A builder refuses what its clause does not allow: Clause 163 fixes the ERL's fixture time at 0 ns, so
:func:`~linkelf.system.electrical_checks.run_erl_check` refuses a fixture delay given for it, naming the table that says so (the
example shows the message). A run away
from the clause's conditions (another pattern, an edited link) says in its provenance that it makes no compliance claim, and the
report reads its rows as not proven.

Other builders of the electrical clauses: the transmitter's equalizer (:func:`~linkelf.system.tx_equalizer.run_tx_equalizer_checks`),
its voltages (:func:`~linkelf.system.tx_voltage.run_tx_voltage_check`), the test fixtures
(:func:`~linkelf.system.electrical_checks.run_fixture_check`), the receiver's interference, jitter and amplitude tolerance
(:func:`~linkelf.system.rx_interference.run_interference_tolerance`, :func:`~linkelf.system.rx_jitter_tolerance.run_jitter_tolerance`,
:func:`~linkelf.system.rx_amplitude_tolerance.run_amplitude_tolerance`), which take minutes, and, where the clause sets a channel's
requirement in COM (Annexes 120F and 176C, Clauses 162, 163, 178 and 179), the channel's row: a run of its sheet (:doc:`sheet_link`)
wrapped by :func:`~linkelf.system.compliance.margin_run`, whose ``margin_db`` the row reports as the clause labels it, against the
clause's threshold. The optical PMDs have theirs: TDECQ (:doc:`optical_link`),
the transmitter checks, the stressed receiver test, the receiver sensitivity and the fiber cabling.

The report and its page
-----------------------

:func:`~linkelf.system.compliance.compliance_report` matches each result to its rows and copies its values; it recomputes nothing.
Each row gets a status (pass, fail, not proven, not run, informative, text needed, not covered), and the PMD a verdict by stated rules:
a fail when a required row in LinkElf's present scope fails, proven; a pass only when every one passes, proven; otherwise incomplete or not proven,
with the rows that keep it from a verdict named. The same rules give each part's verdict (transmitter, receiver, channel).

.. code-block:: python

   rep = compliance_report(PMD, results, commit="", date="")
   print(rep.verdict.text, "\n")
   for r in rep.rows:
       if r.status not in ("not run", "text needed", "not covered"):
           value = "" if r.measured is None else f"{r.measured:.4g} {r.unit}".strip()
           margin = "" if r.margin is None else f"{r.margin:+.3g}"
           print(f"{r.key:22s} {r.subclause:12s} {r.status:12s} {value:>14s} {margin:>9s}")

:meth:`~linkelf.system.compliance.ComplianceReport.write` writes the report as JSON (schema ``linkelf.compliance_report``) and as an
HTML page, one per PMD; :meth:`~linkelf.system.compliance.ComplianceReport.from_json` reads the JSON back.

One call: check_compliance
--------------------------

:func:`~linkelf.system.compliance.check_compliance` takes the PMD (any of its profiles' names, or its list) and a *subject*: a mapping
of what is under test and the test setups, by role (:data:`~linkelf.system.compliance.SUBJECT_KEYS`): ``"transmitter"`` (a link),
``"channel"`` (a network), ``"transmitter_rate"`` and ``"receiver_rate"``, the reflections and the fixture, ``"sheet"`` (the clause's
sheet as a configured link), the receiver and the receiver tests' calibrations, declared values. It runs each test the list names
that the package has a test method for, through that method and on the profile the row's limit is read from, and gives the report
:func:`~linkelf.system.compliance.compliance_report` gives on the same results. A row reaches its test method by its result type; the
call holds nothing per clause. :func:`~linkelf.system.compliance.compliance_tests` lists the runs it would make, each with the
subject's keys it reads and those missing.

- ``tests`` runs a subset, by the list's own names: a test method's (``"run_erl_check"``) or a row's (``"ch.erl"``).
- A test whose input the subject lacks is not run, and its rows stay *not run*; a
  :class:`~linkelf.system.compliance.ComplianceInputWarning` names what it lacks. Nothing is guessed.
- ``options`` gives a test method more keywords, by its name; ``engine`` the engine the time-domain tests run in.
- A clause whose requirement is COM keeps its row and threshold, labelled as the clause labels it; the call runs the clause's sheet
  in the statistical engine (``subject["sheet"]``) and the row's measured value is that run's ``margin_db``.
- Rows that wait for text or are not covered stay so, as in any report.

The example runs the same tests as above, and the ``ch.com`` row by name, whose sheet the subject does not hold:

.. code-block:: python

   subject = {"transmitter": tx, "transmitter_rate": {"baud_hz": 53.125e9, "offset_ppm": 20},
              "receiver_rate": {"baud_hz": 53.125e9, "offset_ppm": -60}, "channel": channel}
   for t in compliance_tests(PMD, subject):
       print(f"{t.method:28s} {', '.join(t.rows)[:48]:48s} {'needs ' + ', '.join(t.missing) if t.missing else 'ready'}")
   with warnings.catch_warnings(record=True) as said:
       warnings.simplefilter("always", ComplianceInputWarning)
       checked = check_compliance(PMD, subject, commit="", date="",
                                  tests=["run_tx_characterization", "check_signaling_rate", "run_insertion_loss_check", "run_erl_check",
                                         "ch.com"],
                                  options={"run_tx_characterization": {"tx_profiles": (PAM4,), "periods": 6}})
   print(f"\n{checked.verdict.text}")
   print("warned:", "; ".join(str(w.message) for w in said))
   same = [(r.key, r.status, r.measured, r.margin) for r in rep.rows]
   assert [(r.key, r.status, r.measured, r.margin) for r in checked.rows] == same      # the report of the same results, row by row

:func:`~linkelf.system.compliance.compliance_report` stays for results already in hand, a run made apart or at another setting
(:class:`~linkelf.system.compliance.Evidence`).

Further
-------

- Function pages: :doc:`/api/profiles.compliance`, :doc:`/api/system.compliance`, :doc:`/api/system.tx_characterization`,
  :doc:`/api/system.electrical_checks`, :doc:`/api/profiles.electrical_limits`, :doc:`/api/profiles.tx_characterization`.
- Examples: :ref:`sphx_glr_auto_examples_guide_plot_guide_judge_pmd.py`,
  :ref:`sphx_glr_auto_examples_profiles_plot_compliance_electrical.py` (Clause 162, with the equalizer's presets),
  :ref:`sphx_glr_auto_examples_optics_plot_compliance_optical.py` (P802.3dj Clause 180, an optical PMD),
  :ref:`sphx_glr_auto_examples_profiles_plot_erl_loss_limits.py` (ERL and the insertion-loss limits).
- From an AI assistant: ``judge_pmd`` (:doc:`mcp_server`).
