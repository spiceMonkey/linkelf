"""A search of a link's settings against the engine's own figure, as a job: what ``optimize`` runs.

The search is the package's: :func:`~linkelf.system.run.run_system` with :class:`~linkelf.engines.base.GridSearch`, every point listed, or
:class:`~linkelf.engines.base.BayesianSearch`, a few of them chosen as it goes, whose best is an estimate. What it seeks is the engine's
own objective: the slicer margin at the target error ratio in the statistical engine, the fewest errors counted in the time domain.

By the link:

- **a link of blocks**: the product of the ``knobs`` listed, ``{"<block>.<knob>": [values]}``, in either engine; the settings not
  listed stay as the link holds them;
- **a link a standard's config sheet configured**: in the statistical engine, every setting its sheet permits, or some values of some
  of the sheet's own axes (:func:`sheet_axes`); its equalizers' taps are solved at every candidate and the best is by the sheet's
  figure of merit, for each of its package cases, the worst case standing for the run;
- **a reference design's link** is refused: ``run`` searches its receiver by its profile's own search, and ``sweep`` varies one of its
  values.

The link at the settings found is kept as a link of its own (:func:`found_link`), so it can be run in either engine, checked and edited.
No result is a verdict against a clause: ``judge_pmd`` gives a clause's report.

**Memory and time.** A full search of an 802.3ck KR sheet with four crosstalk paths, 630,336 settings over its two package cases, held
:data:`SHEET_PEAK_GB` GB in one process: a light job of some seven minutes. A search of blocks runs one candidate at a time; in the time domain it is
heavy past :data:`~linkelf.mcp_server.analyses.TD_HEAVY_SYMBOLS` symbols over all its candidates, whose results it keeps to the end.
"""

from __future__ import annotations

import math

import numpy as np

from linkelf.blocks.spec import decode, encode
from linkelf.mcp_server import library as L
from linkelf.mcp_server.analyses import ENGINES, TD_HEAVY_SYMBOLS, WORKER_S, _engine_line, _walk_gives_ber, link_kind
from linkelf.mcp_server.analyses import estimate as run_estimate
from linkelf.mcp_server.analyses import memory_need as run_memory_need
from linkelf.mcp_server.analyses import plan as run_plan
from linkelf.mcp_server.jobs import Analysis, Estimate, MemoryNeed
from linkelf.mcp_server.library import ToolError
from linkelf.mcp_server.views import plain

__all__ = ["METHODS", "MAX_CANDIDATES", "SHEET_PEAK_GB", "sheet_axes", "plan", "memory", "need", "estimate", "snippet",
           "found_link", "execute", "OPTIMIZE"]

#: how the candidates are chosen: every one, or a few as it goes
METHODS = ("grid", "bayesian")
#: the most candidates of a search of a link of blocks
MAX_CANDIDATES = 4096
#: the most a sheet's full search held, GB (an 802.3ck KR sheet, four crosstalk paths)
SHEET_PEAK_GB = 1.15
#: a sheet's search, seconds: its start, and each point its sheet permits in each package case, on the same case
SHEET_START_S, SHEET_POINT_S = 6.0, 6.8e-4
_TD_SYMBOLS = 100_000
#: the Rx FFE's cursor gain, an axis of a sheet's search that no block holds
_GAIN = "rx_ffe.cursor_gain"


def sheet_axes(conf) -> dict:
    """``{axis: its values}``: what a sheet's search varies, in the sheet's own names."""
    return {a.knob: list(a.values) for a in conf.space.axes if a.swept}


def _block_knobs(link, knobs: dict) -> int:
    """The number of candidates, once every knob is one of the link's and every value one its block takes."""
    n = 1
    for key, values in knobs.items():
        block, _, knob = key.rpartition(".")
        if block not in link.blocks:
            raise ToolError(f"{key!r}: the link has no block {block!r}; it has {sorted(link.blocks)}")
        why = L.loop_sets(link, key)
        if why:
            raise ToolError(why)
        held = link.blocks[block].settings()
        if knob not in held or knob == "bypass":
            raise ToolError(f"{key!r}: {block} has no such knob to search; it has {sorted(set(held) - {'bypass'})}")
        for v in values:
            if isinstance(held[knob], (int, float)) and not isinstance(v, (int, float)):
                raise ToolError(f"{key} = {v!r}: a number is needed")
            try:
                L.captured(L.apply_op, link, {"op": "set", "settings": {key: v}})
            except ToolError as e:
                raise ToolError(f"{key} = {v!r}: {e}") from None
        n *= len(values)
    return n


def _sheet_knobs(conf, knobs: dict) -> int:
    axes = sheet_axes(conf)
    n = 1
    for key, values in knobs.items():
        if key not in axes:
            raise ToolError(f"{key!r}: the sheet's search has no such axis; it varies {sorted(axes)}")
        permitted = [np.asarray(v, dtype=float) for v in axes[key]]
        for v in values:
            try:
                at = np.asarray(v, dtype=float)
            except (TypeError, ValueError):
                raise ToolError(f"{key} = {v!r}: a number, or a row of taps") from None
            if not any(at.shape == x.shape and np.array_equal(at, x) for x in permitted):
                said = plain([x.tolist() for x in permitted]) if len(permitted) <= 32 else f"{len(permitted)} rows"
                raise ToolError(f"{key} = {v!r} is not one of the values the sheet permits: {said}")
        n *= len(values)
    return n


def plan(ws, entry: dict, link, args: dict) -> dict:
    """What an ``optimize`` job runs (plain JSON, kept in its record).

    Raises
    ------
    ToolError
        A design's link; a knob or value the link or the sheet does not take; an argument the engine does not take; too many
        candidates.
    """
    record = entry["record"]
    kind, engine = link_kind(record), args.get("engine", "statistical")
    if engine not in ENGINES:
        raise ToolError(f"no engine {engine!r}; the engines are {list(ENGINES)}")
    if kind not in ("blocks", "reference"):
        raise ToolError("a reference design's receiver is searched by its own run, as its profile says (run, analysis ber): optimize takes a "
                        "link of blocks or one a standard's config sheet configured; sweep varies one of a design's values")
    td = engine == "time_domain"
    knobs = {str(k): list(v) for k, v in (args.get("knobs") or {}).items()}
    method = args.get("method", "grid")
    if any(not v for v in knobs.values()):
        raise ToolError("each knob takes a list of at least one value")
    if not td and (args.get("n_symbols") is not None or args.get("pattern") is not None):
        raise ToolError("n_symbols and pattern are a time-domain count's: the statistical engine counts no symbols")
    if method == "grid" and (args.get("n_init") is not None or args.get("n_iter") is not None):
        raise ToolError("n_init and n_iter are the bayesian method's: a grid runs every candidate")
    if not td and method == "grid" and args.get("seed") is not None:
        raise ToolError("a grid in the statistical engine draws nothing: it takes no seed")
    base = run_plan(ws, entry, link, "ber", engine, {k: args.get(k) for k in ("n_symbols", "pattern")} if td else {})
    if kind == "reference":
        if td:
            raise ToolError("a sheet's link is searched in the statistical engine, as its standard says; run the link it finds in the time "
                            "domain")
        (conf, problems, _), _ = L.captured(L.configured, ws, record, link)
        if conf is None:
            raise ToolError(f"the link cannot be configured with its profile: {'; '.join(problems)}")
        n = _sheet_knobs(conf, knobs) * (len(conf.space.scenarios) or 1) if knobs else conf.space.count()        # count: every case's
    else:
        if not knobs:
            raise ToolError("optimize on a link of blocks needs knobs: {'<block>.<knob>': [values, ...]}, as describe_link lists them")
        n = _block_knobs(link, knobs)
        if n > MAX_CANDIDATES:
            raise ToolError(f"{n:,} candidates: a search of a link of blocks takes at most {MAX_CANDIDATES:,}")
    if method == "bayesian":
        search = {"n_init": int(args.get("n_init") or 8), "n_iter": int(args.get("n_iter") or 24), "seed": int(args.get("seed") or 0)}
        runs = min(n, search["n_init"] + search["n_iter"]) if kind == "blocks" else n
    else:
        search, runs = {}, n
    a = {**base["arguments"]}
    if td:
        a["n_symbols"] = int(args.get("n_symbols") or _TD_SYMBOLS)
        a["seed"] = int(args.get("seed") or 1)
    return {**base, "analysis": "optimize", "function": "linkelf.system.run_system", "arguments": {**a, "method": method, "knobs": knobs,
                                                                                                  **{f"search_{k}": v for k, v in search.items()}},
            "candidates": n, "runs": runs, "walk_ber": bool(engine == "statistical" and _walk_gives_ber(link, kind))}


def memory(p: dict) -> tuple[str, str]:
    """``(class, why)`` of a planned search (module notes)."""
    if p["kind"] == "reference":
        return "light", f"a search of a sheet's settings held {SHEET_PEAK_GB:g} GB (an 802.3ck KR sheet, four crosstalk paths)"
    total = p["arguments"].get("n_symbols", 0) * p["runs"]
    if total > TD_HEAVY_SYMBOLS:
        return "heavy", f"{p['runs']} counts, {total:,} symbols together, more than {TD_HEAVY_SYMBOLS:,}: the search keeps each run to its end"
    return "light", "a search of a link of blocks runs one candidate at a time"


def _key(p: dict) -> str:
    """What a search's timings and memory are kept under."""
    a = p["arguments"]
    size = f"{a['n_symbols']}sym" if "n_symbols" in a else ("all" if p["kind"] == "reference" and not a["knobs"] else "knobs")
    return "/".join(["optimize", p["engine"], p["kind"], p["model"], a["method"], size])


def need(queue, p: dict):
    """What the search is expected to hold (:class:`~linkelf.mcp_server.jobs.MemoryNeed`): a sheet's, the package's measure of one; a link
    of blocks', its counts together, since the search keeps each run to its end."""
    n = p["arguments"].get("n_symbols")
    advice = "search fewer candidates, or count fewer symbols for each" if n else "search fewer candidates"
    if p["kind"] == "reference":
        rows = queue.measured_memory(_key(p))
        gb, basis = (rows[0], f"measured on this machine: the most the last {rows[1]} search(es) of this kind held") if rows else (
            SHEET_PEAK_GB, "the package's measure of one sheet's search when this version was built (802.3ck KR, four crosstalk paths)")
        return MemoryNeed(gb, basis, advice)
    one = run_memory_need(queue, {**p, "analysis": "ber"}, key="", symbols=None if n is None else float(n) * p["runs"])
    return MemoryNeed(one.gb, one.basis + (f" ({p['runs']} counts of {n:,}, kept together)" if n and one.gb is not None else ""), advice)


def estimate(queue, p: dict, record: dict) -> Estimate:
    """The search's estimate: the rate of earlier searches of its kind on this machine; for a sheet's, the package's timing of one; for a
    link of blocks, one run's estimate times its candidates."""
    a, n = p["arguments"], float(p["runs"])
    key = _key(p)
    rate = queue.measured_rate(key)
    if rate is not None:
        return Estimate(rate[0] * n, f"measured on this machine: {rate[0]:.3g} s per candidate, the median of the last {rate[1]} search(es) of "
                                     f"this kind ({key}), times {int(n):,}", key, n, "candidate")
    if p["kind"] == "reference":
        seconds = SHEET_START_S + SHEET_POINT_S * n + WORKER_S
        return Estimate(seconds, f"the package's timing of one sheet's search when this version was built (802.3ck KR, four crosstalk paths): "
                                 f"{SHEET_POINT_S * 1e3:.3g} ms for each of the {int(n):,} settings its sheet permits over its package cases; "
                                 "another sheet's candidates may cost more or less", key, n, "candidate")
    one = run_estimate(queue, {**p, "analysis": "ber", "arguments": {k: v for k, v in a.items() if k in ("n_symbols", "seed", "pattern", "mode")}},
                       record)
    if one.seconds is None:
        return Estimate(None, one.basis, key, n, "candidate")
    return Estimate(max(one.seconds - WORKER_S, 0.0) * n + WORKER_S, f"{int(n):,} candidates, each a run: {one.basis}", key, n, "candidate")


def snippet(ws, p: dict, record: dict, workers: int) -> str:
    """The Python that reruns the search without the server; it leaves its result in ``result``, and on a linear link of blocks the bit
    error ratio at the settings found in ``ber``."""
    a, ref = p["arguments"], record["profile"]
    eng_import, eng = _engine_line(p["engine"])
    optimizer = "GridSearch" if a["method"] == "grid" else "BayesianSearch"
    imports = ["import json", "from pathlib import Path", "", "from linkelf.blocks import Link", "from linkelf.blocks.spec import decode",
               eng_import, f"from linkelf.engines.base import {optimizer}", "from linkelf.system import configure, run_system"]
    body = [f"kept = json.loads(Path({str(ws.root / 'links' / (p['link'] + '.json'))!r}).read_text(encoding='ascii'))['record']",
            "link = Link.from_spec(kept['link'])"]
    if ref is None:
        body.append("profile = None")
    elif ref["family"] == "sheet":
        imports.append("from linkelf.profiles import catalog_profile")
        body.append(f"profile = catalog_profile({ref['name']!r}, {ref['sheet']['path']!r}, values={ref['values']!r})")
    else:
        from linkelf.mcp_server.analyses import _PROFILE

        module, maker = _PROFILE[ref["name"]]
        imports.append(f"from {module} import {maker}")
        body.append(f"profile = {maker}(**{{k: decode(v) for k, v in kept['profile']['values'].items()}})")
    body.append(f"conf = {'configure(link, profile)' if ref is not None else 'configure(link)'}")
    chosen = ["None" if not a["knobs"] else f"{{k: [decode(v) for v in values] for k, values in {a['knobs']!r}.items()}}"]
    chosen += [f"{k[7:]}={v!r}" for k, v in a.items() if k.startswith("search_")]
    kw = [f"optimizer={optimizer}({', '.join(chosen)})"]
    if p["kind"] == "reference":
        kw.append("workers=1")
    if "n_symbols" in a:
        imports.append("from linkelf.core.types import Stimulus")
        kw += [f"stimulus=Stimulus({a['pattern']!r})", f"n_symbols={a['n_symbols']!r}", f"seed={a['seed']!r}", f"mode={a['mode']!r}"]
    body.append(f"result = run_system(conf, {eng}, {', '.join(kw)})")
    if p["walk_ber"] and p["kind"] == "blocks":
        imports += ["from linkelf.engines.statistical.walk import walk", "from linkelf.system.link_analysis import walk_ber"]
        body.append("ber = walk_ber(walk(result.link))")
    return "\n".join([*imports, "", *body, ""])


def found_link(ws, entry: dict, link, p: dict, result) -> tuple[str, dict]:
    """``(handle, settings)``: the link at the settings the search found, kept, and those settings. On a link of blocks they are the knobs
    searched; on a sheet's, what the search chose and solved (its package case, its taps, its sampling instant)."""
    knobs = p["arguments"]["knobs"]
    chosen = {k: v for k, v in result.settings.items() if (k in knobs if p["kind"] == "blocks" else k != _GAIN)}
    settings = {k: encode(v) for k, v in chosen.items()}
    record = entry["record"]
    made = link.with_settings({k: decode(v) for k, v in settings.items()})
    kept = L.make_record(ws, made, record["profile"], record["base"])
    return ws.put("links", kept, history=[*entry.get("history", []), {"op": "set", "settings": settings}]), chosen


def found_view(p: dict, result, handle: str, chosen: dict) -> dict:
    """What ``get_result`` says of a search beside its figures: the link kept, the settings, what was sought and how many candidates."""
    v, a = result.values, p["arguments"]
    search = result.provenance.search
    td = p["engine"] == "time_domain"
    shown = {k: x for k, x in chosen.items() if k in a["knobs"]} if p["kind"] == "blocks" else chosen
    figure = v.get("figure")
    if figure is None and v.get("margin_db") is not None:
        figure = min(float(m) for m in np.atleast_1d(np.asarray(v["margin_db"], dtype=float)))
    return {"link": handle, "settings": {k: plain(x) for k, x in shown.items()},
            "sought": "the lowest bit error ratio counted" if td else ("the sheet's figure of merit, highest" if p["kind"] == "reference" else
                                                                       "the slicer margin at the target error ratio, highest"),
            "figure": None if figure is None or not math.isfinite(float(figure)) else float(figure),
            "candidates": p["candidates"], "evaluated": int(search.evaluated), "method": a["method"], "estimate": bool(search.estimate)}


def execute(ctx) -> None:
    """A search in its worker: the job's snippet run, the link at the settings found kept, the result written."""
    from linkelf.mcp_server import results

    rec, ws = ctx.record, ctx.workspace
    p = rec["plan"]
    entry = ws.get("links", p["link"])
    record = entry["record"]
    ws.checked_files(record["files"])
    ctx.phase(f"searching {p['candidates']:,} candidates ({p['arguments']['method']})")
    namespace: dict = {"__name__": "linkelf_mcp_job"}
    _, said = L.captured(exec, compile(rec["snippet"], f"<{rec['job']}>", "exec"), namespace)
    result, link = namespace["result"], namespace["link"]
    ctx.phase("keeping the link found")
    handle, chosen = found_link(ws, entry, link, p, result)
    results.write(ctx, result, said, record, link, namespace.get("profile"), ber=namespace.get("ber"),
                  more={"found": found_view(p, result, handle, chosen)})


#: the analysis every ``optimize`` job is
OPTIMIZE = Analysis("optimize", "a search of a link's settings against the engine's own figure", execute)
