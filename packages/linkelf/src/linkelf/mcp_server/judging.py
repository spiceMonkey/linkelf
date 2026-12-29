"""A PMD's compliance report as a job: what ``judge_pmd`` runs.

The report is that of the package's one compliance call, :func:`~linkelf.system.compliance.check_compliance`: the PMD's list of
requirements is read (the profiles of the family ``pmd``), each test the list names is run on what is under test, and every row gets a
status and the PMD a verdict by stated rules. That call stops at the first test that refuses its input; :func:`gather` leaves such a
test out with its reason and reports the rest, the same report ``check_compliance`` gives of the tests that ran. This module makes its
*subject* from what a client can name (:data:`SUBJECT`):

- links: the transmitter under test, and a standard's reference link on its config sheet, whose run judges a clause's channel row;
- files: the channel's through file by its channel handle, and Touchstone files of a reflection or a test fixture in an allowed folder;
- declared values: signaling rates, reflectances, a side-mode suppression ratio, terminations, common-mode voltages, a fiber optic
  channel's elements.

A test whose input is not given is not run and its rows say ``not run``: :func:`plan` names each with what it lacks before anything
starts. The tests of a receiver under a calibrated stress (interference, jitter and amplitude tolerance, a stressed signal) need a
calibration this server does not make (:data:`NOT_TAKEN`), so their rows are not run here; the package's own functions run them.

A clause whose channel requirement is COM keeps its row and its threshold, labelled as the clause labels it: its value is the statistical
engine's slicer margin over every setting the clause's sheet permits, the search ``optimize`` makes of a sheet, some seven minutes. This report is the one place
the server gives a figure against a clause's COM requirement.
"""

from __future__ import annotations

import inspect

from linkelf.mcp_server import library as L
from linkelf.mcp_server.analyses import WORKER_S, _PROFILE, link_kind
from linkelf.mcp_server.jobs import Analysis, Estimate, MemoryNeed
from linkelf.mcp_server.library import ToolError
from linkelf.mcp_server.store import StoreError, digest

__all__ = ["SUBJECT", "NOT_TAKEN", "TEST_S", "pmd_name", "plan", "memory", "need", "estimate", "gather", "snippet", "execute", "JUDGE"]

_LINKS = ("transmitter", "sheet")
_FILES = ("transmitter_reflection", "receiver_reflection", "fixture")
_NUMBERS = ("transmitter_reflectance_db", "receiver_reflectance_db", "transmitter_smsr_db")
_TABLES = {"transmitter_rate": ("baud_hz", "offset_ppm"), "receiver_rate": ("baud_hz", "offset_ppm"),
           "transmitter_termination": ("z_p_ohm", "z_n_ohm", "z_s_ohm", "measured_pct"),
           "receiver_termination": ("z_p_ohm", "z_n_ohm", "z_s_ohm", "measured_pct"),
           "common_mode": ("dc_v", "vcm_lf_pp_v", "vcm_fb_pp_v", "rx_dc_v")}
#: what a client may name as under test, by the keys of the package's subject
SUBJECT = ("transmitter", "channel", "sheet", *_FILES, *_NUMBERS, *_TABLES, "optical_channel")
#: the subject's keys this server does not take: a receiver test's calibration, and what only such a test reads
NOT_TAKEN = ("receiver", "interference_calibrations", "jitter_calibration", "amplitude_setup", "stressed_signal", "sensitivity_signal",
             "stressed_input_calibrations", "transmitter_states", "optical_receiver", "optical_receiver_sensitivity_dbm",
             "crosstalk_channels")
#: a declared value a test takes as a keyword: ``{test: (the subject's key, the keyword, the keywords that make it unneeded)}``
_DECLARED = {"run_transmitter_checks": ("transmitter_smsr_db", "smsr_db", ("smsr_db", "checks"))}
#: an optical channel's elements: the class each kind is
_ELEMENTS = {"fiber": "FiberSection", "connection": "Connection", "splice": "Splice", "reflectance": "DiscreteReflectance"}
#: keywords a client's ``options`` may not give: what holds an object of the package
_NO_OPTION = frozenset({"engine", "tx_profiles", "optimizer", "rules", "fixture", "off", "unmodulated", "boards", "reflection", "tx",
                        "channel", "profile", "f_hz", "tdecq", "solvers", "objective", "stimulus", "link", "receiver", "signal",
                        "choices", *(k for names in _TABLES.values() for k in names)})
#: seconds each test took when this version was built (an arm64 laptop with 16 GB): the optical ones on the 100G pluggable's
#: transmitter, the characterization on one of blocks at 53.125 GBd; a test read from files and declared values takes about a second
TEST_S = {"run_tdecq": 76.6, "run_tx_characterization": 1.9, "run_transmitter_checks": 2.7, "run_rin_check": 10.8}
_CHECK_S = 1.0
#: the tests that run the transmitter in the time domain, and what the optical ones held together, GB, on the 100G pluggable's transmitter
_RUN_THE_TRANSMITTER = frozenset({"run_tdecq", "run_transmitter_checks", "run_rin_check", "run_tx_characterization", "run_tx_voltage_check",
                                  "run_eye_opening", "run_transition_time"})
TX_TESTS_GB = 2.55


def pmd_name(pmd: str) -> str:
    """The PMD's name in the catalog, from its id ``pmd/<name>`` or its name.

    Raises
    ------
    ToolError
        Not a PMD the package holds a list of.
    """
    entries = L.FAMILIES["pmd"].entries()
    name = str(pmd).removeprefix("pmd/")
    if name not in entries:
        raise ToolError(f"no PMD {pmd!r}; list_profiles with family='pmd' gives them: {sorted(entries)}")
    return name


def _link(ws, handle: str, key: str):
    try:
        entry = ws.get("links", handle)
    except StoreError as e:
        raise ToolError(f"{key}: {e}") from None
    return entry, L.rebuild(ws, entry["record"])


def _sheet_table(entry: dict, link) -> str:
    """The clause's table a standard's reference link is judged by, for a link that is still the one its sheet describes.

    Raises
    ------
    ToolError
        Not a config sheet's link, one whose structure was edited, or a sheet whose clause has no table.
    """
    from linkelf.profiles.com_tables import table_for_catalog

    record = entry["record"]
    if link_kind(record) != "reference":
        raise ToolError("sheet: the link a standard's config sheet configured (create_link from='reference'), on the channel to judge")
    claim, why = L.claim(record, link)
    if claim != "compliance":
        raise ToolError(f"sheet: {'; '.join(why)}: judge the reference link as create_link made it")
    try:
        return table_for_catalog(record["profile"]["name"]).name
    except ValueError as e:
        raise ToolError(f"sheet: {e}") from None


def _optical_channel(ws, given: dict) -> dict:
    """An optical channel's description, once the package builds it."""
    from linkelf.system import optical_channel as O

    try:
        made = []
        for e in given["elements"]:
            fields = {k: v for k, v in e.items() if k != "kind"}
            made.append(getattr(O, _ELEMENTS[e["kind"]])(**fields))
        O.OpticalChannel(tuple(made), **{k: v for k, v in given.items() if k != "elements"})
    except (TypeError, ValueError) as e:
        raise ToolError(f"optical_channel: {e}") from None
    return given


def _options(tests, options: dict) -> dict:
    """The keywords given for each test, once each is one the test takes in plain JSON."""
    import importlib

    methods = {t.method: t.builder for t in tests}
    for method, kw in options.items():
        if method == "run_system":
            raise ToolError("options: the clause's sheet is searched over every setting it permits, as its clause says: it takes no options")
        if method not in methods:
            raise ToolError(f"options: this PMD's list has no test {method!r}; its tests are {sorted(methods)}")
        module, _, name = methods[method].rpartition(".")
        takes = {k for k, p in inspect.signature(getattr(importlib.import_module(module), name)).parameters.items()
                 if p.kind is p.KEYWORD_ONLY} - _NO_OPTION
        unknown = sorted(set(kw) - takes)
        if unknown:
            raise ToolError(f"options: {method} does not take {unknown} here; it takes {sorted(takes)}")
        L.data_only(kw, f"options of {method}")
    return options


def plan(ws, args: dict) -> dict:
    """What a ``judge_pmd`` job runs, plain JSON: the PMD, the subject, the tests that will run and those not run with what each lacks.

    Raises
    ------
    ToolError
        A PMD, class, test or option the list does not have; a handle, file or value the package refuses; no test with its inputs.
    """
    import datetime

    from linkelf.profiles.compliance import compliance_list
    from linkelf.system.compliance import compliance_tests

    name = pmd_name(args["pmd"])
    cls = args.get("pmd_class")
    try:
        lst = compliance_list(name, cls=cls)
    except ValueError as e:
        raise ToolError(f"{name}: {e}") from None
    given = dict(args.get("subject") or {})
    unknown = sorted(set(given) - set(SUBJECT))
    if unknown:
        raise ToolError(f"the subject takes {list(SUBJECT)}, not {unknown}")
    subject, files, table = {}, [], ""
    for key, value in given.items():
        if key in _LINKS:
            entry, link = _link(ws, value, key)
            if key == "sheet":
                table = _sheet_table(entry, link)
            subject[key] = value
            files += entry["record"]["files"]
        elif key == "channel":
            try:
                rec = ws.get("channels", value)["record"]
                ws.checked_files([rec["thru"]])
            except StoreError as e:
                raise ToolError(f"channel: {e}") from None
            subject[key] = rec["thru"]["path"]
            files.append(rec["thru"])
        elif key in _FILES:
            try:
                real = ws.readable(value, f"{key} file")
            except StoreError as e:
                raise ToolError(f"{key}: {e}") from None
            from linkelf.mcp_server.store import file_sha256

            subject[key] = str(real)
            files.append({"path": str(real), "sha256": file_sha256(real)})
        elif key == "optical_channel":
            subject[key] = _optical_channel(ws, value)
        else:
            subject[key] = value
    tests = compliance_tests(lst, subject)
    options = {k: dict(v) for k, v in _options(tests, args.get("options") or {}).items()}
    names = args.get("tests")
    if names:
        known = {t.method for t in tests} | {k for t in tests for k in t.rows}
        wrong = [n for n in names if n not in known]
        if wrong:
            raise ToolError(f"{name}'s list has no test or row {wrong} that a test judges; its tests are {sorted({t.method for t in tests})}, "
                            f"and describe_profile pmd/{name} gives its rows")
        tests = tuple(t for t in tests if t.method in names or any(k in names for k in t.rows))
    ready, lacking = [], []
    for t in tests:
        missing = list(t.missing)
        key, keyword, enough = _DECLARED.get(t.method, ("", "", ()))
        if key and not missing:
            if key in subject:
                options.setdefault(t.method, {}).setdefault(keyword, subject[key])
            elif not set(enough) & set(options.get(t.method, {})):
                missing.append(key)
        if t.method == "run_system" and not missing and t.profile != table:
            missing.append(f"sheet (of {t.profile}; the one given is {table}'s)")              # another clause's channel requirement
        line = {"test": t.method, "rows": list(t.rows)}
        if missing:
            lacking.append({**line, "lacks": missing})
        else:
            ready.append(line)
    if not ready:
        lacks = sorted({m for x in lacking for m in x["lacks"]})
        raise ToolError(f"no test of {name} has its inputs: the subject lacks {lacks}; this server takes {list(SUBJECT)}")
    subject.pop("transmitter_smsr_db", None)
    run = {x["test"] for x in ready}
    return {"analysis": "judge_pmd", "engine": "time_domain" if "transmitter" in subject else "statistical", "kind": "pmd", "pmd": name,
            "pmd_class": cls, "subject": subject, "files": files, "table": table, "ready": ready, "lacking": lacking,
            "tests": sorted({x["rows"][0] for x in ready}), "options": {k: v for k, v in options.items() if k in run and v},
            "function": "linkelf.system.compliance.compliance_report", "arguments": {}, "settings_from": None,
            "profile_id": f"pmd/{name}", "link": subject.get("transmitter") or subject.get("sheet"),
            "date": datetime.date.today().isoformat()}


def memory(p: dict) -> tuple[str, str]:
    """``(class, why)``: heavy where two or more tests run a transmitter in the time domain, whose captures are kept together to the
    report."""
    from linkelf.mcp_server.searches import SHEET_PEAK_GB

    runs = [x["test"] for x in p["ready"] if x["test"] in _RUN_THE_TRANSMITTER]
    if len(runs) > 1:
        return "heavy", (f"it runs the transmitter in {len(runs)} tests and keeps their captures to the end: the 100G pluggable's transmitter "
                         f"held {TX_TESTS_GB:g} GB, near a light job's 3 GB")
    if any(x["test"] == "run_system" for x in p["ready"]):
        return "light", f"it searches every setting the clause's sheet permits, which held {SHEET_PEAK_GB:g} GB (an 802.3ck KR sheet)"
    return "light", "one run of a transmitter, or checks of files and declared values"


def _key(p: dict) -> str:
    """What a report's timings and memory are kept under."""
    tests = sorted(x["test"] for x in p["ready"])
    return f"judge_pmd/{p['pmd']}/" + "+".join(tests) + "/" + digest([p["subject"].get("transmitter"), p["options"]])[:12]


def need(queue, p: dict) -> MemoryNeed:
    """What the report is expected to hold: earlier reports of the same tests on this machine; else what its transmitter's tests held
    together, or its sheet's search; none for checks of files and declared values, or for one test of a transmitter."""
    from linkelf.mcp_server.searches import SHEET_PEAK_GB

    advice = "ask for fewer of its tests at once (tests)"
    rows = queue.measured_memory(_key(p))
    if rows:
        return MemoryNeed(rows[0], f"measured on this machine: the most the last {rows[1]} report(s) of this PMD with these tests held", advice)
    tests = [x["test"] for x in p["ready"]]
    if sum(t in _RUN_THE_TRANSMITTER for t in tests) > 1:
        return MemoryNeed(TX_TESTS_GB, "the package's measure of the transmitter's tests together, on the 100G pluggable's transmitter", advice)
    if "run_system" in tests:
        return MemoryNeed(SHEET_PEAK_GB, "the package's measure of one sheet's search (802.3ck KR, four crosstalk paths)", advice)
    return MemoryNeed(None, "the package has no measure of these tests' memory; none measured on this machine yet", advice)


def estimate(queue, ws, p: dict) -> Estimate:
    """The report's estimate: earlier reports of the same PMD and tests on this machine; else its tests' timings added, none where one of
    them has no timing."""
    from linkelf.mcp_server import searches

    tests = [x["test"] for x in p["ready"]]
    given = {t: {k: v for k, v in kw.items() if k != _DECLARED.get(t, ("", "", ()))[1]} for t, kw in p["options"].items()}
    longer = sorted(t for t, kw in given.items() if kw and t in _RUN_THE_TRANSMITTER)        # a capture's length may be among them
    key = _key(p)
    rows = queue.measured(key)
    if rows:
        seconds = sorted(s for _, s in rows)[len(rows) // 2]
        return Estimate(seconds, f"measured on this machine: the median of the last {len(rows)} report(s) of this PMD with these tests", key)
    if longer:
        return Estimate(None, f"options given for {', '.join(longer)} may change how long it runs; none measured on this machine yet", key)
    total, words = WORKER_S, []
    for t in tests:
        if t == "run_system":
            entry, link = _link(ws, p["subject"]["sheet"], "sheet")
            e = searches.estimate(queue, searches.plan(ws, entry, link, {}), entry["record"])
            seconds = e.seconds
        elif t in TEST_S:
            seconds = TEST_S[t]
        elif t.startswith("check_") or t in ("run_erl_check", "run_insertion_loss_check", "run_fixture_check", "run_cabling_check",
                                               "run_link_budget"):
            seconds = _CHECK_S
        else:
            return Estimate(None, f"the package's table has no timing of {t}; none measured on this machine yet", key)
        total += seconds
        words.append(f"{t} {seconds:.3g} s")
    return Estimate(total, "the package's timings of each test when this version was built: " + ", ".join(words), key)


def gather(pmd: str, subject: dict, tests, *, cls: str | None = None, options: dict | None = None, date: str = "") -> tuple:
    """``(report, refused)``: the PMD's report of the ``tests`` (a row's key of each) run on ``subject``, and ``[(test's name, its rows,
    why)]`` of each that refused its input. On the tests that ran it is the report
    :func:`~linkelf.system.compliance.check_compliance` gives, to the bit.

    Examples
    --------
    >>> report, refused = gather("802.3ck-KR", {"transmitter_rate": {"baud_hz": 53.125e9, "offset_ppm": 20.0}}, ["tx.rate"])
    >>> report.row("tx.rate").status, refused
    ('pass', [])
    """
    from linkelf.system.compliance import _run_tests, compliance_report, compliance_tests

    plan = [t for t in compliance_tests(pmd, subject, cls=cls) if not t.missing and any(k in tests for k in t.rows)]
    refused: list = []
    results = _run_tests(plan, subject, None, options, refused)
    return compliance_report(pmd, results, cls=cls, commit="", date=date), [(t.method, t.rows, why) for t, why in refused]


def snippet(ws, p: dict, workers: int) -> str:
    """The Python that reruns the report without the server; it leaves the report in ``result`` and the tests that refused
    their input in ``refused``."""
    s = p["subject"]
    imports, body = ["from linkelf.mcp_server.judging import gather"], ["subject = {}"]
    options = {k: dict(v) for k, v in p["options"].items()}
    lines = {k: repr(v) for k, v in options.items()}
    if any(k in s for k in _LINKS):
        imports = ["import json", "from pathlib import Path", "", "from linkelf.blocks import Link", "from linkelf.blocks.spec import decode",
                   *imports]
    for key in _LINKS:
        if key not in s:
            continue
        ref = ws.get("links", s[key])["record"]["profile"]
        body += [f"kept = json.loads(Path({str(ws.root / 'links' / (s[key] + '.json'))!r}).read_text(encoding='ascii'))['record']",
                 "link = Link.from_spec(kept['link'])"]
        if key == "sheet":
            imports += ["from linkelf.engines.base import GridSearch", "from linkelf.profiles import catalog_profile",
                        "from linkelf.system import configure"]
            body += [f"profile = catalog_profile({ref['name']!r}, {ref['sheet']['path']!r}, values={ref['values']!r})",
                     f"subject['sheet'] = {{{p['table']!r}: configure(link, profile)}}"]
            lines["run_system"] = f"{{'optimizer': GridSearch(), 'workers': 1}}"
            continue
        body.append("subject['transmitter'] = link")
        if ref is not None and ref["family"] == "design" and ws.get("links", s[key])["record"]["base"]["kind"] == "blocks":
            module, maker = _PROFILE[ref["name"]]                      # a transmitter of blocks takes its design profile's levels and noise
            imports.append(f"from {module} import {maker}")
            body.append(f"device = {maker}(**{{k: decode(v) for k, v in kept['profile']['values'].items()}})")
            for t in sorted({x["test"] for x in p["ready"]}):
                if t in _RUN_THE_TRANSMITTER:
                    lines[t] = f"{{**{options.get(t, {})!r}, 'tx_profiles': (device,)}}"
    if "optical_channel" in s:
        o = s["optical_channel"]
        kinds = sorted({_ELEMENTS[e["kind"]] for e in o["elements"]})
        imports.append(f"from linkelf.system.optical_channel import {', '.join([*kinds, 'OpticalChannel'])}")
        made = ", ".join(f"{_ELEMENTS[e['kind']]}(" + ", ".join(f"{k}={v!r}" for k, v in e.items() if k != "kind") + ")" for e in o["elements"])
        rest = "".join(f", {k}={v!r}" for k, v in o.items() if k != "elements")
        body.append(f"subject['optical_channel'] = OpticalChannel(({made},){rest})")
    for key in ("channel", *_FILES, *_NUMBERS, *_TABLES):
        if key in s:
            body.append(f"subject[{key!r}] = {s[key]!r}")
    body.append("options = {" + ", ".join(f"{k!r}: {v}" for k, v in lines.items()) + "}")
    body.append(f"result, refused = gather({p['pmd']!r}, subject, {p['tests']!r}, cls={p['pmd_class']!r}, options=options, date={p['date']!r})")
    return "\n".join([*dict.fromkeys(i for i in imports if i), "", *body, ""])


def report_view(p: dict, report, refused=()) -> dict:
    """What ``get_result`` says of a report: its verdict and each part's, the rows a test reached, and the rows that keep it from a verdict."""
    from linkelf.mcp_server.views import plain

    rows = [{"row": r.key, "title": r.title, "subclause": r.subclause, "requirement": r.requirement, "status": r.status,
             "measured": plain(r.measured), "limit": r.limit_text or plain(r.limit), "margin": plain(r.margin), "unit": r.unit,
             **({"notes": list(r.notes)} if r.notes else {})} for r in report.rows if r.evidence is not None]
    v = report.verdict
    return {"pmd": report.name, "pmd_class": p["pmd_class"], "document": f"{report.pmd['document']}, {report.pmd['status']}",
            "verdict": v.verdict, "text": v.text, "parts": {k: x.verdict for k, x in report.parts.items()},
            "counts": {k: n for k, n in report.counts().items() if n}, "rows": rows,
            "not_run": [{"rows": x["rows"], "test": x["test"], "lacks": x["lacks"]} for x in p["lacking"]],
            "refused": [{"rows": list(rows_), "test": test, "why": why} for test, rows_, why in refused],
            "deciding": list(v.deciding)}


def execute(ctx) -> None:
    """A report in its worker: the job's snippet run, the report kept whole beside its view."""
    from linkelf.mcp_server import results

    p = ctx.record["plan"]
    ctx.workspace.checked_files(p["files"])
    ctx.phase(f"running {', '.join(dict.fromkeys(x['test'] for x in p['ready']))}")
    namespace: dict = {"__name__": "linkelf_mcp_job"}
    _, said = L.captured(exec, compile(ctx.record["snippet"], f"<{ctx.record['job']}>", "exec"), namespace)
    if not namespace["result"].evidence:
        raise ValueError("every test refused its input: " + "; ".join(f"{t}: {why}" for t, _, why in namespace["refused"]))
    results.write_report(ctx, namespace["result"], said, report_view(p, namespace["result"], namespace["refused"]))


#: the analysis every ``judge_pmd`` job is
JUDGE = Analysis("judge_pmd", "a PMD's compliance report on what is under test", execute)
