"""The analyses ``run`` starts, each one function of the package on a kept link, with its memory class, its estimate and the Python
that reruns it.

**The analyses** (:data:`ANALYSES`), by the link they run on (:func:`link_kind`: a link a standard's config sheet configured, the
link a design profile describes, or a link of blocks), each the package's own generic function: none names a design. A sheet is an input only: its link runs the same
analyses as any link, at its settings, and no result is a COM figure or a verdict against a clause's COM requirement.

.. list-table::
   :header-rows: 1
   :widths: 18 18 64

   * - analysis
     - engine
     - the package's function, by link
   * - ``ber``
     - statistical
     - :func:`~linkelf.system.run.run_system` on a reference design's link (its profile's own receiver search first, unless
       ``settings_from`` names a run's settings, :class:`~linkelf.engines.base.NoSearch`); on a link of blocks or a link a standard's
       sheet configured, the engine's own run at the link's settings, :meth:`StatisticalEngine.run
       <linkelf.engines.statistical.engine.StatisticalEngine.run>` on the configured link (the walk, or the pattern path where a curve
       is not linear; never a sheet's search), and on a linear link of two levels :func:`~linkelf.system.link_analysis.walk_ber` of
       its walk
   * - ``ber``
     - time_domain
     - :func:`~linkelf.system.run.run_system` with the time-domain engine: errors counted over ``n_symbols``, with their 99 %
       interval; with a :class:`~linkelf.core.types.Stimulus` on a link of blocks or a sheet's link
   * - ``sensitivity``
     - statistical
     - :func:`~linkelf.system.link_analysis.optical_sensitivity` on the optical designs' links: the receiver sensitivity (OMA at the
       target) and the power margin
   * - ``tdecq``
     - time_domain
     - :func:`~linkelf.system.tdecq.run_tdecq` on a design's transmitter (``options`` ``{"part": "transmitter"}``) through the test
       its profile names (the pluggable's: 100GBASE-DR)
   * - ``jitter_transfer``, ``jitter_tolerance``
     - either
     - :func:`~linkelf.system.link_analysis.link_jitter_transfer` and :func:`~linkelf.system.link_analysis.link_jitter_tolerance` on
       the links with a clock recovery (the two NRZ reference links), the tolerance against the profile's mask

Any other pairing is refused with what to run instead. Before a job is queued, a link the engine would refuse is refused with the
engine's own reasons (:func:`~linkelf.mcp_server.checks.engine_checks`, as ``check_link`` reads them).

**Memory classes** (:func:`memory_class`, the classes of :data:`~linkelf.mcp_server.jobs.MEMORY_GB`): heavy for the pluggable's
statistical runs while its link carries the transmitter's jitter or the laser's noise (its full-model run held 9.0 GB as a job, 8.3 GB
called directly; with the jitter alone 5.3 GB; with neither 2.9 GB, light), for a pattern walk of a link of blocks that carries either
(taken as the pluggable's, none measured), and for a time-domain count longer than :data:`TD_HEAVY_SYMBOLS` symbols, what it keeps growing with
its length; light for everything else (the electrical NRZ link's runs under 0.4 GB, the optical NRZ link's up to 2.1 GB, a walk
through the pulse, the walk of a sheet's link at its settings up to 2.5 GB, TDECQ 0.6 GB, and the jitter sweeps, which run one count or
one walk at a time). The queue holds each job to its class (:mod:`~linkelf.mcp_server.jobs`). No analysis runs a search over every
point a sheet permits (:class:`~linkelf.engines.base.GridSearch` evaluates them all at once, beyond a heavy job on a sheet's link).

**Estimates** (:func:`estimate`): first the timings measured on this machine and kept in the workspace, the median of the last runs
of the same key (the analysis, the engine, the link's kind and model, whether it searches, the symbols or frequencies it runs);
otherwise the package's table (:data:`TIMINGS`), timings measured when this version was built on an arm64 laptop with 16 GB, or stated in
the package's own notes, combined by what the run does (its receiver's search, its walk, its symbols, its frequencies, its trials);
where neither gives a basis, none, and the run starts only with ``accept_cost``.

**The snippet** (:func:`snippet`) is the Python that reruns a job without the server: it reads the link's spec from the workspace,
makes the profile again and calls the same function with the same arguments. The worker runs exactly that text, so a result and its
snippet cannot part; every value written into it is a number, a name the tool's schema allows, or a path the server resolved.
"""

from __future__ import annotations

from linkelf.mcp_server import library as L
from linkelf.mcp_server.jobs import Analysis, Estimate
from linkelf.mcp_server.library import ToolError

__all__ = ["ANALYSES", "ENGINES", "KINDS", "TD_HEAVY_SYMBOLS", "TIMINGS", "link_kind", "memory_class", "plan", "estimate", "snippet",
           "execute", "ANALYSIS"]

#: the analyses ``run`` takes, with the engines each runs in
ANALYSES = {"ber": ("statistical", "time_domain"), "sensitivity": ("statistical",),
            "tdecq": ("time_domain",), "jitter_transfer": ("statistical", "time_domain"),
            "jitter_tolerance": ("statistical", "time_domain")}
#: the engines
ENGINES = ("statistical", "time_domain")
#: the kinds of link (:func:`link_kind`)
KINDS = ("reference", "nrz", "nrz_optical", "pluggable", "pluggable_tx", "blocks")
#: a time-domain count longer than this, in symbols, is heavy
TD_HEAVY_SYMBOLS = 8_000_000

#: the kinds the estimates and the memory classes are keyed by: what was measured, by the profile a link was built from
_DESIGN_KIND = {"nrz-25g-reference": "nrz", "nrz-optical-reference": "nrz_optical", "pam4-100g-pluggable": "pluggable"}
_PROFILE = {"nrz": ("linkelf.profiles.nrz_reference", "nrz_reference_profile"),
            "nrz_optical": ("linkelf.profiles.nrz_reference", "nrz_optical_reference_profile"),
            "pluggable": ("linkelf.profiles.pam4_pluggable", "pam4_pluggable_profile")}
_TD_DEFAULT_SYMBOLS = 1_000_000

#: the package's table of timings, seconds, measured on the machine this version was built on (an arm64 laptop with 16 GB, one run
#: alone) unless the note says the package's own notes state it: per kind of link, its receiver's search before a run with no
#: settings given, one walk at the found settings by model (``quiet``: the transmitter's jitter and the laser's noise off), a
#: time-domain count per million symbols, the sensitivity search's trials, TDECQ, and the walks' jitter sweeps
TIMINGS = {
    "nrz": {"search_s": 59.9, "walk_s": {"model": 0.7}, "td_s_per_msym": {"model": 8.2},
            "jitter_transfer_s": {"statistical": 0.7}, "jitter_tolerance_s_per_f": {"statistical": 23.5}},
    "nrz_optical": {"search_s": 127.2, "walk_s": {"model": 10.1}, "td_s_per_msym": {"model": 7.3}, "sensitivity_s": 53.0},
    "pluggable": {"search_s": 77.4, "walk_s": {"quiet": 4.3, "jitter": 94.8, "full": 265.0},
                  "td_s_per_msym": {"quiet": 4.1, "jitter": 6.4, "full": 6.4},
                  "trials": {"quiet": 7, "jitter": 5, "full": 5}, "trial_s": {"quiet": 3.4, "jitter": 94.8, "full": 264.0}},
    "pluggable_tx": {"tdecq_s": 26.7},
}
#: where an entry of :data:`TIMINGS` does not come from a run measured when this version was built, what it comes from
TIMING_NOTES = {
    "pluggable.walk_s.full": "the package's notes: a pattern walk of the full model takes 240 to 290 s, about 264 s a trial",
    "pluggable.trials.full": "the package's notes: five trials on the full model",
    "pluggable.trials.quiet": "the package's notes: seven trials in 24 s with the jitter and the laser's noise off",
    "pluggable.trial_s.full": "the package's notes: about 264 s a trial on the full model",
    "pluggable.trial_s.quiet": "the package's notes: seven trials in 24 s",
    "pluggable.trials.jitter": "taken as the full model's five trials, none measured with the jitter alone",
    "pluggable.td_s_per_msym.jitter": "measured on the full model, none with the jitter alone",
}
#: the jitter sweeps' frequencies by default (:func:`~linkelf.system.link_analysis.link_jitter_tolerance`: seven)
_JTOL_DEFAULT_F = 7
#: a worker's own time, seconds: its start, its imports and its result written, measured on a link of three blocks (a workspace's
#: first job also builds matplotlib's font cache, some 8 s more)
WORKER_S = 1.2


# ------------------------------------------------------------------ the kind of link

def link_kind(record: dict) -> str:
    """The kind of a kept link (:data:`KINDS`), from how it was made and its profile."""
    base, ref = record["base"], record["profile"]
    if base["kind"] == "reference":
        return "reference"
    if base["kind"] == "profile":
        kind = _DESIGN_KIND[ref["name"]]
        if kind == "pluggable" and base.get("options", {}).get("part") == "transmitter":
            return "pluggable_tx"
        return kind
    return "blocks"


def _model(link) -> str:
    """The pluggable's model as its link carries it: ``full`` (the laser's noise), ``jitter`` (the transmitter's jitter alone) or
    ``quiet`` (neither)."""
    if _laser_noise(link):
        return "full"
    return "jitter" if _tx_jitter(link) else "quiet"


def _laser_noise(link) -> bool:
    return any((getattr(b, "linewidth_hz", 0) or 0) > 0 or getattr(b, "rin_db_per_hz", None) is not None for b in link.blocks.values())


def _tx_jitter(link) -> bool:
    return any(bool(getattr(b, "has_jitter", False)) for b in link.blocks.values() if type(b).__name__ == "PamTransmitter")


def _by_patterns(link) -> bool:
    from linkelf.engines.statistical.patterns import by_patterns

    return bool(by_patterns(link))


# ------------------------------------------------------------------ the plan: what a job runs

def _refuse_pairing(analysis: str, engine: str, kind: str) -> None:
    where = {"sensitivity": "the optical reference designs (design/nrz-optical-reference, design/pam4-100g-pluggable)",
             "tdecq": "the pluggable's transmitter (create_link from='profile', profile design/pam4-100g-pluggable, options "
                      "{'part': 'transmitter'})",
             "jitter_transfer": "the NRZ reference links (design/nrz-25g-reference, design/nrz-optical-reference)",
             "jitter_tolerance": "the NRZ reference links (design/nrz-25g-reference, design/nrz-optical-reference)",
             "ber": "a reference design's link, a link of blocks or a sheet's link"}
    if engine not in ANALYSES[analysis]:
        raise ToolError(f"{analysis} runs with engine={' or '.join(repr(e) for e in ANALYSES[analysis])}, not {engine!r}")
    ok = {"ber": ("nrz", "nrz_optical", "pluggable", "blocks", "reference"),
          "sensitivity": ("nrz_optical", "pluggable"), "tdecq": ("pluggable_tx",), "jitter_transfer": ("nrz", "nrz_optical"),
          "jitter_tolerance": ("nrz", "nrz_optical")}[analysis]
    if analysis == "ber" and kind == "pluggable_tx":
        raise ToolError("the pluggable's transmitter alone ends in light, with no receiver: judge it by analysis='tdecq', or run "
                        "the link end to end (options {'part': 'link'})")
    if kind not in ok:
        raise ToolError(f"{analysis} runs on {where[analysis]}; this link is {_KIND_WORDS[kind]}")


_KIND_WORDS = {"reference": "a link a standard's sheet configured", "nrz": "the NRZ reference link", "nrz_optical": "the optical NRZ reference link",
               "pluggable": "the pluggable's end-to-end link", "pluggable_tx": "the pluggable's transmitter", "blocks": "a link of blocks"}


def plan(ws, entry: dict, link, analysis: str, engine: str, args: dict, settings_job: dict | None = None) -> dict:
    """What a job of ``analysis`` on a kept link runs: the function, its arguments, its kind and model (plain JSON, kept in the job's
    record). ``settings_job`` is the record of the finished job ``settings_from`` names.

    Raises
    ------
    ToolError
        An analysis the link or the engine does not take, an argument it does not take, or settings from a job that has none.
    """
    if analysis not in ANALYSES:
        raise ToolError(f"no analysis {analysis!r}; the analyses are {sorted(ANALYSES)}")
    if engine not in ENGINES:
        raise ToolError(f"no engine {engine!r}; the engines are {list(ENGINES)}")
    record = entry["record"]
    kind = link_kind(record)
    _refuse_pairing(analysis, engine, kind)
    td = engine == "time_domain"
    allowed = set()
    if analysis == "ber" and td:
        allowed |= {"n_symbols", "seed"} | ({"pattern"} if kind in ("blocks", "reference") else set())
    if analysis in ("jitter_transfer", "jitter_tolerance"):
        allowed.add("f_hz")
    if kind in ("nrz", "nrz_optical", "pluggable") and analysis in ("ber", "sensitivity", "jitter_transfer", "jitter_tolerance"):
        allowed.add("settings_from")
    given = {k for k, v in args.items() if v is not None}
    if given - allowed:
        raise ToolError(f"{analysis} in the {engine} engine on {_KIND_WORDS[kind]} takes {sorted(allowed) or 'no arguments'}; not "
                        f"{sorted(given - allowed)}")
    if settings_job is not None:
        if settings_job.get("link") != entry["handle"] and not _same_design(ws, settings_job, record):
            raise ToolError(f"settings_from {settings_job['job']} ran on another design's link: give a job of a link of the same design")
    model = _model(link) if kind in ("pluggable", "blocks", "reference") else "model"
    at_settings = kind in ("blocks", "reference") and engine == "statistical"
    patterns = _by_patterns(link) if at_settings else None
    p = {"analysis": analysis, "engine": engine, "kind": kind, "model": model, "link": entry["handle"], "patterns": patterns,
         "walk_ber": bool(at_settings and not patterns and _two_levels(link)), "arguments": {},
         "settings_from": None if settings_job is None else settings_job["job"],
         "profile_id": L.profile_id_of(record["profile"])}
    a = p["arguments"]
    if td and analysis == "ber":
        a["n_symbols"] = int(args.get("n_symbols") or _TD_DEFAULT_SYMBOLS)
        if args.get("seed") is not None:
            a["seed"] = int(args["seed"])
        if kind in ("blocks", "reference"):
            a["pattern"] = str(args.get("pattern") or "random")
            a["mode"] = "closed_loop" if link.routes else "open_loop"
            a.setdefault("seed", 1)
    if analysis in ("jitter_transfer", "jitter_tolerance") and args.get("f_hz") is not None:
        a["f_hz"] = [float(f) for f in args["f_hz"]]
    p["function"] = _function(analysis, kind, engine)
    return p


def _same_design(ws, job: dict, record: dict) -> bool:
    try:
        other = ws.get("links", job["link"])["record"]
    except Exception:                                                     # noqa: BLE001  any failure: not the same design
        return False
    return link_kind(other) == link_kind(record) and (other["profile"] or {}).get("name") == (record["profile"] or {}).get("name")


def _two_levels(link) -> bool:
    """Whether the link's transmitter sends two levels (NRZ), which :func:`~linkelf.system.link_analysis.walk_ber` reads."""
    tx = link.blocks.get(link.through[0]) if link.through else None
    return getattr(tx, "n_levels", None) == 2


def _function(analysis: str, kind: str, engine: str = "statistical") -> str:
    if kind in ("blocks", "reference"):
        return ("linkelf.engines.statistical.engine.StatisticalEngine.run" if engine == "statistical" else
                "linkelf.system.run_system")
    return {"tdecq": "linkelf.system.run_tdecq", "jitter_transfer": "linkelf.system.link_jitter_transfer",
            "jitter_tolerance": "linkelf.system.link_jitter_tolerance", "sensitivity": "linkelf.system.optical_sensitivity",
            "ber": "linkelf.system.run_system"}[analysis]


# ------------------------------------------------------------------ memory class

def memory_class(p: dict) -> tuple[str, str]:
    """``(class, why)`` of a planned job (module notes)."""
    kind, engine, model = p["kind"], p["engine"], p["model"]
    n = p["arguments"].get("n_symbols")
    if engine == "time_domain" and n is not None and n > TD_HEAVY_SYMBOLS:
        return "heavy", f"a time-domain count of {n:,} symbols, more than {TD_HEAVY_SYMBOLS:,}: what it keeps grows with its length"
    if engine == "statistical" and p["analysis"] in ("ber", "sensitivity") and kind == "pluggable" and model != "quiet":
        what = "the laser's noise" if model == "full" else "the transmitter's jitter"
        return "heavy", (f"the pluggable's pattern walk with {what} (its full model held 9.0 GB as a job, the transmitter's jitter alone "
                         "5.3 GB)")
    if engine == "statistical" and kind in ("blocks", "reference") and p.get("patterns") and model != "quiet":
        return "heavy", ("a pattern walk of a link that carries the transmitter's jitter or a laser's noise: taken as the pluggable's "
                         "(up to 9.0 GB), none measured")
    return "light", {"reference": "one walk of a sheet's link at its settings (the 802.3ck KR link of a recorded channel held 2.5 GB)",
                     "nrz": "the NRZ reference link's runs held under 0.4 GB",
                     "nrz_optical": "the optical NRZ reference link's runs held up to 2.1 GB",
                     "pluggable": "the pluggable's runs with the transmitter's jitter and the laser's noise off held 2.9 GB",
                     "pluggable_tx": "TDECQ of a transmitter", "blocks": "a walk through the pulse, or a short count"}[kind]


# ------------------------------------------------------------------ estimates

def _key(p: dict) -> str:
    a = p["arguments"]
    parts = [p["analysis"], p["engine"], p["kind"], p["model"], "settings" if p["settings_from"] else "search"]
    if "n_symbols" in a:
        parts.append(f"{a['n_symbols']}sym")
    if "f_hz" in a:
        parts.append(f"{len(a['f_hz'])}f")
    return "/".join(parts)


def _entry(kind: str, name: str, model: str):
    """``(value, note)`` of a table entry, by the link's model where the entry has one."""
    t = TIMINGS.get(kind, {}).get(name)
    if isinstance(t, dict):
        t = t.get(model if model in t else "model", t.get(model))
    return t, TIMING_NOTES.get(f"{kind}.{name}.{model}") or TIMING_NOTES.get(f"{kind}.{name}")


def _table(p: dict, record: dict) -> tuple[float | None, str]:
    """The package's table read for a planned job (module notes): ``(seconds or None, basis)``."""
    kind, model, a, analysis, engine = p["kind"], p["model"], p["arguments"], p["analysis"], p["engine"]
    none = (None, f"the package's table has no timing of {analysis} on {_KIND_WORDS[kind]} in the {engine.replace('_', '-')} engine")
    terms, notes = [], []

    def take(name, what, times=1.0, unit=""):
        value, note = _entry(kind, name, model)
        if value is None:
            raise LookupError
        terms.append((value * times, f"{what} {value:g} s{unit}" + (f" times {times:g}" if times != 1.0 else "")))
        if note:
            notes.append(note)

    try:
        if kind in ("nrz", "nrz_optical", "pluggable") and not p["settings_from"]:
            take("search_s", "its receiver's search")
        if analysis == "ber" and engine == "statistical":
            take("walk_s", "one walk")
        elif analysis == "ber":
            take("td_s_per_msym", "the count", a["n_symbols"] / 1e6, " per million symbols")
        elif analysis == "sensitivity":
            take("walk_s", "one walk")
            if kind == "nrz_optical":
                take("sensitivity_s", "its sensitivity search")
            else:
                trials, note = _entry(kind, "trials", model)
                if note:
                    notes.append(note)
                take("trial_s", f"{trials} trials,", trials, " each")
        elif analysis == "tdecq":
            take("tdecq_s", "TDECQ")
        elif analysis == "jitter_transfer" and engine == "statistical":
            take("jitter_transfer_s", "the loop's transfer")
        elif analysis == "jitter_tolerance" and engine == "statistical":
            n = len(a.get("f_hz") or ()) or _JTOL_DEFAULT_F
            take("jitter_tolerance_s_per_f", "the tolerance", n, " per frequency")
        else:
            return none
    except LookupError:
        return none
    terms.append((WORKER_S, f"the worker's own {WORKER_S:g} s"))
    basis = "the package's table of timings measured when this version was built: " + " + ".join(w for _, w in terms)
    return sum(s for s, _ in terms), basis + (f" ({'; '.join(dict.fromkeys(notes))})" if notes else "")


def estimate(queue, p: dict, record: dict):
    """The estimate of a planned job (module notes): measured on this machine first, then the package's table, else none.

    Returns
    -------
    Estimate
    """
    key = _key(p)
    rows = queue.measured(key)
    if rows:
        seconds = sorted(s for _, s in rows)[len(rows) // 2]
        return Estimate(seconds, f"measured on this machine: the median of the last {len(rows)} run(s) of this kind ({key}), kept in "
                                 "the workspace", key)
    seconds, basis = _table(p, record)
    if seconds is None:
        basis += "; none measured on this machine yet"
    return Estimate(seconds, basis, key)


# ------------------------------------------------------------------ the snippet, which the worker runs

def _tdecq_profile(ref) -> str:
    """The TDECQ profile a design's transmitter is judged against, as its builder names it."""
    from linkelf.system._designs import builder_of

    design = None if ref is None else builder_of(L.make_profile(None, ref)) if ref["family"] == "design" else None
    if design is None or not design.tdecq_profile:
        raise ToolError("tdecq runs on a design's transmitter whose profile names its TDECQ test")
    return design.tdecq_profile


def _engine_line(engine: str) -> tuple[str, str]:
    if engine == "statistical":
        return "from linkelf.engines.statistical.engine import StatisticalEngine", "StatisticalEngine()"
    return "from linkelf.engines.timedomain import TimeDomainEngine", "TimeDomainEngine()"


def snippet(ws, p: dict, record: dict, workers: int) -> str:
    """The Python that reruns the planned job without the server (module notes); it leaves its result in ``result``, and on a
    linear link of two levels run at its settings the walk's bit error ratio in ``ber``. ``workers`` is the queue's worker count, which
    no analysis's call takes today."""
    kind, analysis, engine, a = p["kind"], p["analysis"], p["engine"], p["arguments"]
    fn = p["function"].rpartition(".")[2]
    imports = ["import json", "from pathlib import Path", "", "from linkelf.blocks import Link", "from linkelf.blocks.spec import decode"]
    eng_import, eng = _engine_line(engine)
    imports.append(eng_import)
    body = [f"kept = json.loads(Path({str(ws.root / 'links' / (p['link'] + '.json'))!r}).read_text(encoding='ascii'))['record']",
            "link = Link.from_spec(kept['link'])"]
    ref = record["profile"]
    if ref is None:
        body.append("profile = None")
    elif ref["family"] == "sheet":
        imports.append("from linkelf.profiles import catalog_profile")
        body.append(f"profile = catalog_profile({ref['name']!r}, {ref['sheet']['path']!r}, values={ref['values']!r})")
    else:
        module, maker = _PROFILE[_DESIGN_KIND[ref["name"]]]
        imports.append(f"from {module} import {maker}")
        body.append(f"profile = {maker}(**{{k: decode(v) for k, v in kept['profile']['values'].items()}})")
    if p["settings_from"]:
        path = ws.root / "jobs" / p["settings_from"] / "settings.json"
        body.append(f"settings = decode(json.loads(Path({str(path)!r}).read_text(encoding='ascii')))")
    after = []
    if fn == "run":                                      # a link of blocks or a sheet's link, at its settings: the engine's own run
        imports.append("from linkelf.system import configure")
        body.append(f"conf = {'configure(link, profile)' if ref is not None else 'configure(link)'}")
        call = f"{eng}.run(conf)"
        if p.get("walk_ber"):
            imports += ["from linkelf.engines.statistical.walk import walk", "from linkelf.system.link_analysis import walk_ber"]
            after.append("ber = walk_ber(walk(conf))")
    elif fn == "run_system" and kind in ("blocks", "reference"):
        imports.append("from linkelf.system import configure, run_system")
        imports.append("from linkelf.core.types import Stimulus")
        conf = "configure(link, profile)" if ref is not None else "configure(link)"
        call = (f"run_system({conf}, {eng}, stimulus=Stimulus({a['pattern']!r}), n_symbols={a['n_symbols']!r}, "
                f"seed={a['seed']!r}, mode={a['mode']!r})")
    elif fn == "run_tdecq":
        imports.append("from linkelf.system import run_tdecq")
        call = f"run_tdecq(link, {_tdecq_profile(ref)!r})"
    else:                                                # a design profile's link: the generic call, configured with its profile
        imports.append(f"from linkelf.system import configure, {fn}")
        body.append("conf = configure(link, profile)")
        kw = []
        if fn == "run_system":
            if p["settings_from"]:
                imports.append("from linkelf.engines.base import NoSearch")
                kw.append("optimizer=NoSearch(settings)")
        elif p["settings_from"]:
            kw.append("settings=settings")
        for k in ("n_symbols", "seed"):
            if k in a:
                kw.append(f"{k}={a[k]!r}")
        if "f_hz" in a:
            kw.append(f"f_hz={a['f_hz']!r}")
        call = f"{fn}(conf, {eng}{''.join(', ' + k for k in kw)})"
    return "\n".join([*imports, "", *body, f"result = {call}", *after, ""])


# ------------------------------------------------------------------ the worker's side

def execute(ctx) -> None:
    """A package analysis in its worker (:class:`~linkelf.mcp_server.jobs.JobContext`): build the link again from the workspace
    (its files checked), run the job's snippet, then write the result (:mod:`~linkelf.mcp_server.results`) and draw its plots."""
    from linkelf.mcp_server import results

    rec = ctx.record
    p = rec["plan"]
    ws = ctx.workspace
    ctx.phase("building the link")
    entry = ws.get("links", p["link"])
    record = entry["record"]
    ws.checked_files(record["files"])
    code = rec["snippet"]
    ctx.phase(f"running {p['function']} in the {p['engine'].replace('_', '-')} engine")
    namespace: dict = {"__name__": "linkelf_mcp_job"}
    _, said = L.captured(exec, compile(code, f"<{rec['job']}>", "exec"), namespace)
    results.write(ctx, namespace["result"], said, record, namespace.get("link"), namespace.get("profile"), ber=namespace.get("ber"))


#: the analysis every ``run`` job is: the package's function its plan names, run by :func:`execute`
ANALYSIS = Analysis("package", "an analysis of the package on a kept link", execute)
