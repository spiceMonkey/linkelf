"""A job's result on disk: its summary in the field's terms, its provenance and the Python that reruns it, its arrays as result
resources, its settings and its digest.

The worker writes, in the job's folder (:mod:`~linkelf.mcp_server.jobs`):

- ``result.json``, the **summary** ``get_result`` gives: the figures read first and second (:func:`~linkelf.mcp_server.views.result_view`,
  each the package's value to the bit), the verdict and the target, the CTLE by its peaking, every warning of the run (:func:`warnings_of`),
  the noise budget, the settings the run took (small), the **provenance** (the package's version, the link's handle and the digest of
  its record, the profile, the function, the engine and its options, the arguments, the seeds, the worker count, the time it took) and
  the **snippet**, the Python that reruns it without the server, which is what the worker ran; the list of its data and plots; and
  the result's **digest** (:func:`result_digest`). It stays small: arrays are not in it;
- ``data/<name>.csv`` or ``.json``, the **result resources**: each numeric array of the run's values (one or two dimensions as CSV,
  every value by its shortest exact decimal; complex ones and the rest as JSON), the noise budget, ``linkelf://job/<job>/data/<name>``;
  an array longer than :data:`DATA_MAX_ENTRIES` is named in the summary and not kept (the snippet makes it again);
- ``settings.json``, the run's settings in the link spec's exact form (:func:`linkelf.blocks.spec.encode`), which another run takes
  with ``settings_from``;
- ``plots/<kind>.png``, the plots (:mod:`~linkelf.mcp_server.plots`).

A sweep's summary (:func:`write_sweep`) holds a row per value instead of one run's figures, each row with the digest of its own run,
and its table as ``data/table.csv``; a compliance report's (:func:`write_report`) its verdict and the rows its tests reached, the whole
report beside it as ``data/report.json`` and ``data/report.html``.

**The digest** is the SHA-256 of a canonical walk of the whole result, every array's bytes and every float's exact bits, its links
and the wall-clock time a run measures of itself (a field or key named ``seconds``) left out: two results with one digest are equal to
the bit, which the tests read against the package's own call.
"""

from __future__ import annotations

import csv
import dataclasses
import enum
import hashlib
import io
import json
import re
import time
from collections.abc import Mapping
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import numpy as np

from linkelf.mcp_server.views import plain, result_text, result_view

__all__ = ["SUMMARY_FORMAT", "DATA_MAX_ENTRIES", "value_digest", "result_digest", "warnings_of", "data_arrays", "write", "sweep_row",
           "write_sweep", "write_report", "read", "data_file", "package_version"]

#: the version of a summary's layout
SUMMARY_FORMAT = 1
#: the longest array kept as a result resource, entries
DATA_MAX_ENTRIES = 200_000
#: how deep the run's values are searched for arrays
_DEPTH = 4
#: a result's attributes that hold links, not results: left out of its digest
_LINKS = frozenset({"link", "links"})
#: what a run measures of itself, its wall-clock time (a sheet's run's ``values["seconds"]``, a search's ``seconds``): left out of the
#: digest, since no two runs take the same time
_TIMES = frozenset({"seconds"})
_NAME = re.compile(r"[^A-Za-z0-9_.-]+")


def package_version() -> str:
    """The installed package's version, or ``""`` in a source tree that is not installed."""
    try:
        return version("linkelf")
    except PackageNotFoundError:
        return ""


# ------------------------------------------------------------------ the digest

def _feed(h, x, seen: set) -> None:
    put = lambda s: h.update(s.encode("utf-8"))          # noqa: E731
    if x is None:
        put("N;")
    elif isinstance(x, (bool, np.bool_)):
        put("T;" if x else "F;")
    elif isinstance(x, (int, np.integer)):
        put(f"I{int(x)};")
    elif isinstance(x, (float, np.floating)):
        put(f"F{float(x).hex()};")
    elif isinstance(x, (complex, np.complexfloating)):
        put(f"C{complex(x).real.hex()},{complex(x).imag.hex()};")
    elif isinstance(x, str):
        put(f"S{len(x)}:{x};")
    elif isinstance(x, bytes):
        put(f"Y{len(x)}:")
        h.update(x)
    elif isinstance(x, np.ndarray):
        if x.dtype == object:
            put(f"O{x.shape};")
            for v in x.ravel():
                _feed(h, v, seen)
        else:
            put(f"A{x.dtype.str}{x.shape};")
            h.update(np.ascontiguousarray(x).tobytes())
    elif isinstance(x, enum.Enum):
        put(f"E{type(x).__qualname__}.{x.name};")
    elif isinstance(x, Path):
        put(f"P{x};")
    elif id(x) in seen:
        put("R;")                                       # a cycle
    elif dataclasses.is_dataclass(x) and not isinstance(x, type):
        seen = seen | {id(x)}
        put(f"D{type(x).__qualname__}{{")
        for f in dataclasses.fields(x):
            if f.name not in _LINKS and f.name not in _TIMES:
                put(f"{f.name}=")
                _feed(h, getattr(x, f.name), seen)
        put("}")
    elif isinstance(x, tuple) and hasattr(x, "_fields"):
        seen = seen | {id(x)}
        put(f"T{type(x).__qualname__}{{")
        for k in x._fields:
            put(f"{k}=")
            _feed(h, getattr(x, k), seen)
        put("}")
    elif isinstance(x, Mapping):
        seen = seen | {id(x)}
        keys = [k for k in x if k not in _TIMES]
        put(f"M{len(keys)}{{")
        for k in sorted(keys, key=lambda k: (type(k).__name__, str(k))):
            _feed(h, k, seen)
            _feed(h, x[k], seen)
        put("}")
    elif isinstance(x, (list, tuple)):
        seen = seen | {id(x)}
        put(f"L{len(x)}[")
        for v in x:
            _feed(h, v, seen)
        put("]")
    elif isinstance(x, (set, frozenset)):
        put(f"Z{len(x)}[")
        for v in sorted(x, key=repr):
            _feed(h, v, seen)
        put("]")
    elif callable(x) and hasattr(x, "__qualname__"):
        put(f"f{getattr(x, '__module__', '')}.{x.__qualname__};")
    elif hasattr(x, "__dict__"):
        seen = seen | {id(x)}
        put(f"O{type(x).__qualname__}{{")
        for k in sorted(vars(x)):
            if k not in _LINKS and k not in _TIMES:
                put(f"{k}=")
                _feed(h, vars(x)[k], seen)
        put("}")
    else:
        put(f"?{type(x).__qualname__};")


def value_digest(value) -> str:
    """The SHA-256 of a canonical walk of ``value`` (module notes): every float by its exact bits, every array by its dtype, shape and
    bytes, a mapping by its sorted keys, a data type by its fields; links (attributes ``link`` and ``links``) left out.

    Examples
    --------
    >>> value_digest({"a": np.array([0.1, 0.2]), "b": 1.0}) == value_digest({"b": 1.0, "a": np.array([0.1, 0.2])})
    True
    >>> value_digest(0.1 + 0.2) == value_digest(0.3)
    False
    """
    h = hashlib.sha256()
    _feed(h, value, set())
    return h.hexdigest()


def result_digest(result) -> str:
    """The digest of what a package function returned: :func:`value_digest` of the whole result, its links left out."""
    return value_digest(result)


# ------------------------------------------------------------------ warnings

def warnings_of(result, said=()) -> list[str]:
    """Every warning of a run, verbatim, each distinct text once in the order met: the provenance's, those raised as Python warnings
    while it ran (``said``, as ``Category: message``), and those a report of its values holds (a TDECQ measurement's, a walk's)."""
    out = list(getattr(getattr(result, "provenance", None), "warnings", ()) or ())
    out += list(said)
    values = getattr(result, "values", None)
    if isinstance(values, Mapping):
        for v in values.values():
            out += [str(w) for w in (getattr(v, "warnings", ()) or ())] if not isinstance(v, (str, bytes, Mapping)) else []
    return list(dict.fromkeys(str(w) for w in out))


# ------------------------------------------------------------------ data

def _arrays(x, path: str, depth: int, out: dict, seen: set) -> None:
    if depth > _DEPTH or id(x) in seen:
        return
    if isinstance(x, np.ndarray):
        if x.dtype.kind in "biufc" and x.size >= 2 and x.ndim <= 2:
            out[path] = x
        return
    seen = seen | {id(x)}
    if isinstance(x, Mapping):
        items = [(str(k), v) for k, v in x.items()]
    elif isinstance(x, tuple) and hasattr(x, "_fields"):
        items = [(k, getattr(x, k)) for k in x._fields]
    elif dataclasses.is_dataclass(x) and not isinstance(x, type):
        items = [(f.name, getattr(x, f.name)) for f in dataclasses.fields(x) if f.name not in _LINKS]
    else:
        return
    for k, v in items:
        _arrays(v, f"{path}.{k}" if path else k, depth + 1, out, seen)


def data_arrays(result) -> dict:
    """``{name: array}``: each numeric array of one or two dimensions in the run's values (or in the result, when it is no engine
    result), named by its path (``eye.bathtub_ber``), searched :data:`_DEPTH` deep."""
    out: dict = {}
    values = getattr(result, "values", None)
    _arrays(values if isinstance(values, Mapping) else result, "", 0, out, set())
    return out


def _safe(name: str) -> str:
    return _NAME.sub("_", name).strip("._") or "data"


def _write_data(folder: Path, name: str, a: np.ndarray) -> dict:
    """One array as a result resource: CSV for a real array of one or two dimensions, JSON otherwise."""
    entry = {"name": name, "shape": list(a.shape), "dtype": str(a.dtype)}
    if a.size > DATA_MAX_ENTRIES:
        return {**entry, "kept": False, "why": f"longer than {DATA_MAX_ENTRIES:,} entries: the snippet makes it again"}
    if np.iscomplexobj(a):
        path = folder / f"{name}.json"
        path.write_text(json.dumps({"re": [repr(float(v)) for v in a.real.ravel()], "im": [repr(float(v)) for v in a.imag.ravel()],
                                    "shape": list(a.shape)}), encoding="ascii", newline="\n")
        mime = "application/json"
    else:
        path = folder / f"{name}.csv"
        buf = io.StringIO()
        w = csv.writer(buf, lineterminator="\n")
        rows = a.reshape(-1, 1) if a.ndim == 1 else a
        w.writerow([name] if a.ndim == 1 else [f"{name}[{j}]" for j in range(a.shape[1])])
        kind = a.dtype.kind
        for r in rows:
            w.writerow([repr(float(v)) if kind == "f" else repr(int(v)) if kind in "iu" else repr(bool(v)) for v in r])
        path.write_text(buf.getvalue(), encoding="ascii", newline="\n")             # the same bytes on every platform
        mime = "text/csv"
    return {**entry, "kept": True, "file": f"data/{path.name}", "mimeType": mime}


def data_file(folder: Path, name: str) -> tuple[Path, str]:
    """``(path, mime type)`` of a kept result resource ``name`` of a job's folder.

    Raises
    ------
    FileNotFoundError
        No such resource.
    """
    for suffix, mime in ((".csv", "text/csv"), (".json", "application/json"), (".html", "text/html")):
        p = folder / "data" / f"{_safe(name)}{suffix}"
        if p.is_file():
            return p, mime
    raise FileNotFoundError(name)


# ------------------------------------------------------------------ the summary

def _provenance(ctx, result, record: dict) -> dict:
    from linkelf.mcp_server.store import digest

    rec, p = ctx.record, ctx.record["plan"]
    prov = getattr(result, "provenance", None)
    seeds = list(getattr(prov, "seeds", ()) or ())
    if not seeds and "seed" in p["arguments"]:
        seeds = [p["arguments"]["seed"]]
    engine = {"statistical": "StatisticalEngine()", "time_domain": "TimeDomainEngine()"}[p["engine"]]
    options = {"engine": engine, "options": "the engine's defaults"}
    if prov is not None and p["engine"] == "time_domain":
        options.update(mode=prov.mode, chunk_ui=prov.chunk_ui, chunk_choice=prov.chunk_choice)
    if prov is not None:
        options.update(_quirks=list(prov._quirks), annex=prov.annex, methods=[list(m) for m in prov.methods])
    return {"linkelf_version": (getattr(prov, "linkelf_version", "") or package_version()), "link": p["link"],
            "link_digest": digest(record), "profile": p.get("profile_id"), "function": p["function"], "analysis": p["analysis"],
            "engine": p["engine"], "engine_options": options, "arguments": p["arguments"], "settings_from": p.get("settings_from"),
            "seeds": seeds, "workers": ctx.workers, "job": rec["job"]}


def write(ctx, result, said, record: dict, link=None, profile=None, *, ber=None, standing=None, more: dict | None = None) -> dict:
    """Write a finished run's result in its job's folder (module notes) and give its summary; ``ber``, where the snippet gave one, the
    walk's bit error ratio of a linear link (:func:`~linkelf.system.link_analysis.walk_ber`), and ``standing`` its
    receiver sensitivity against a TDEC profile's limit (:func:`~linkelf.system.tdec.judge_sensitivity`), and ``more`` what the
    summary holds beside (a search's ``found``)."""
    from linkelf.blocks.spec import encode
    from linkelf.mcp_server import plots

    folder = ctx.folder
    p = ctx.record["plan"]
    ctx.phase("writing the result")
    digest = result_digest(result)
    settings = getattr(result, "settings", None)
    settings_note = None
    if settings:
        try:
            (folder / "settings.json").write_text(json.dumps(encode(dict(settings)), allow_nan=False), encoding="ascii", newline="\n")
        except (TypeError, ValueError) as e:
            settings_note = f"its settings have no exact form to keep ({e}): settings_from cannot take this job"
    (folder / "data").mkdir(exist_ok=True)
    data = [_write_data(folder / "data", _safe(name), a) for name, a in data_arrays(result).items()]
    budget = dict(getattr(result, "budget", None) or {})
    if budget:
        (folder / "data" / "budget.json").write_text(json.dumps({k: plain(v) for k, v in budget.items()}), encoding="ascii",
                                                     newline="\n")
        data.append({"name": "budget", "shape": [len(budget)], "dtype": "float64", "kept": True, "file": "data/budget.json",
                     "mimeType": "application/json"})
    for d in data:
        d["uri"] = f"linkelf://job/{ctx.record['job']}/data/{d['name']}" if d.get("kept") else None
    view = result_view(result, p, link=link, profile=profile, walk_ber=ber, standing=standing)
    ctx.phase("drawing the plots")
    drawn, plot_note = plots.draw(folder, result, p, link=link, profile=profile)
    summary = {"format": SUMMARY_FORMAT, "job": ctx.record["job"], "analysis": p["analysis"], "engine": p["engine"], "state": "finished",
               "simulated": True, **view, "warnings": warnings_of(result, said),
               "budget_v_rms": {k: plain(v) for k, v in budget.items()},
               "settings": {k: plain(v) for k, v in (settings or {}).items()},
               "settings_kept": (folder / "settings.json").exists(), "provenance": _provenance(ctx, result, record),
               "snippet": ctx.record["snippet"], "data": data, "plots": drawn,
               "notes_on_data": [n for n in (settings_note, plot_note) if n], "digest": digest, **(more or {})}
    return _keep(folder, summary)


def _keep(folder: Path, summary: dict) -> dict:
    """Write a summary with its text."""
    summary["written_at"] = time.time()
    summary["text"] = result_text(summary)
    (folder / "result.json").write_text(json.dumps(summary, ensure_ascii=True, allow_nan=False, indent=1), encoding="ascii",
                                        newline="\n")
    return summary


def _bare(ctx, provenance: dict, digest: str, warnings: list, data: list, plots_: list, **view) -> dict:
    """A summary of a job that holds no one run: the fields every summary has, empty where there is nothing of it."""
    p = ctx.record["plan"]
    return {"format": SUMMARY_FORMAT, "job": ctx.record["job"], "analysis": p["analysis"], "engine": p["engine"], "state": "finished",
            "simulated": True, "lead": [], "second": [], "verdict": None, "target": None, "ctle": None, "notes": [], "warnings": warnings,
            "budget_v_rms": {}, "settings": {}, "settings_kept": False, "provenance": provenance, "snippet": ctx.record["snippet"],
            "data": data, "plots": plots_, "notes_on_data": [], "digest": digest, **view}


# ------------------------------------------------------------------ a sweep

def _scalar(v) -> bool:
    return v is None or isinstance(v, (bool, int, float, str))


def sweep_row(p: dict, handle: str, value, got: dict, said) -> dict:
    """One point of a sweep, condensed from what its run gave (``got``: its result, link, profile, and what is read beside them): the
    figures ``run`` would lead with, the slicer margin, its verdict, its warnings and its result's digest, which is ``run``'s own."""
    result = got["result"]
    view = result_view(result, p, link=got["link"], profile=got["profile"], walk_ber=got["ber"], standing=got["standing"])
    figures = [f for f in [*view["lead"], *(f for f in view["second"] if f["name"] in ("margin_db", "A_s", "A_ni", "eye_height_v",
                                                                                         "eye_width_ui"))]]
    return {"value": value, "link": handle, "figures": figures, "verdict": view["verdict"] or None, "target": view["target"],
            "warnings": warnings_of(result, said), "digest": result_digest(result)}


def write_sweep(ctx, rows: list[dict]) -> dict:
    """Write a finished sweep from its rows (:func:`sweep_row`; one that failed holds ``error``) and give its summary."""
    from linkelf.mcp_server import plots

    p, folder = ctx.record["plan"], ctx.folder
    ctx.phase("writing the result")
    ran = [r for r in rows if "error" not in r]
    columns = list({f["name"]: {"name": f["name"], "unit": f["unit"], "what": f["what"]} for r in ran for f in r["figures"]}.values())
    said = list(dict.fromkeys(w for r in ran for w in r["warnings"]))
    points = []
    for r in rows:
        if "error" in r:
            points.append({"value": r["value"], "link": r["link"], "error": r["error"]})
            continue
        points.append({"value": r["value"], "link": r["link"], "figures": {f["name"]: f["value"] for f in r["figures"]},
                       "verdict": r["verdict"], "digest": r["digest"], **({"warnings": [said.index(w) for w in r["warnings"]]} if r["warnings"]
                                                                         else {})})
    (folder / "data").mkdir(exist_ok=True)
    flat = [c["name"] for c in columns if all(_scalar(pt["figures"].get(c["name"])) for pt in points if "figures" in pt)]
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow([p["swept"], "link", *flat, "error"])
    for pt in points:
        cells = [pt.get("figures", {}).get(n) for n in flat]
        w.writerow([pt["value"] if _scalar(pt["value"]) else json.dumps(pt["value"]), pt["link"],
                    *("" if c is None else repr(c) if isinstance(c, float) else c for c in cells), pt.get("error", "")])
    (folder / "data" / "table.csv").write_text(buf.getvalue(), encoding="utf-8", newline="\n")
    data = [{"name": "table", "shape": [len(points), len(flat) + 3], "dtype": "table", "kept": True, "file": "data/table.csv",
             "mimeType": "text/csv", "uri": f"linkelf://job/{ctx.record['job']}/data/table"}]
    ctx.phase("drawing the plot")
    targets = {json.dumps(r["target"]) for r in ran}
    target = ran[0]["target"] if len(targets) == 1 else None
    drawn, note = plots.draw_sweep(folder, p["swept"], points, columns, target)
    first = p["points"][0]
    prov = {"linkelf_version": package_version(), "link": p["link"], "profile": p.get("profile_id"), "function": first["function"],
            "analysis": first["analysis"], "engine": first["engine"], "arguments": first["arguments"],
            "settings_from": first.get("settings_from"), "swept": p["swept"], "vary": p["vary"], "workers": ctx.workers,
            "job": ctx.record["job"]}
    summary = _bare(ctx, prov, value_digest([r.get("digest", r.get("error")) for r in rows]), said, data, drawn, target=target,
                    swept={"vary": p["vary"], "name": p["swept"], "analysis": first["analysis"], "columns": columns}, points=points,
                    notes=(["no search of the link's receiver was made at any point: each ran at the settings its link holds"]
                           if first["kind"] in ("reference", "blocks") else
                           [f"every point ran at the settings of {first['settings_from']}: only {p['swept']} differs"]
                           if first.get("settings_from") else
                           ["each point's receiver was searched again by the design's own search"] if first["kind"] in _SEARCHES else []))
    summary["notes_on_data"] = [note] if note else []
    return _keep(folder, summary)


#: the kinds of link whose run searches its receiver (:mod:`~linkelf.mcp_server.analyses`)
_SEARCHES = ("nrz", "nrz_optical", "pluggable", "mrm")


# ------------------------------------------------------------------ a compliance report

def write_report(ctx, report, said, view: dict) -> dict:
    """Write a compliance report (:class:`~linkelf.system.compliance.ComplianceReport`) whole, as JSON and as a page, and give its
    summary, whose ``report`` is ``view``."""
    p, folder = ctx.record["plan"], ctx.folder
    ctx.phase("writing the result")
    (folder / "data").mkdir(exist_ok=True)
    (folder / "data" / "report.json").write_text(json.dumps(json.loads(report.to_json()), ensure_ascii=True, indent=1), encoding="ascii",
                                                 newline="\n")
    (folder / "data" / "report_page.html").write_text(report.to_html(), encoding="utf-8", newline="\n")
    uri = f"linkelf://job/{ctx.record['job']}/data/"
    size = [len(report.rows)]
    data = [{"name": "report", "shape": size, "dtype": "report", "kept": True, "file": "data/report.json", "mimeType": "application/json",
             "uri": uri + "report"},
            {"name": "report_page", "shape": size, "dtype": "report", "kept": True, "file": "data/report_page.html", "mimeType": "text/html",
             "uri": uri + "report_page"}]
    prov = {"linkelf_version": package_version(), "link": p["link"], "profile": p["profile_id"], "function": p["function"],
            "analysis": p["analysis"], "engine": p["engine"], "subject": p["subject"], "tests": [x["test"] for x in p["ready"]],
            "options": p["options"], "workers": ctx.workers, "job": ctx.record["job"]}
    warned = list(dict.fromkeys([*(w for e in report.evidence for w in e.warnings), *said]))
    summary = _bare(ctx, prov, value_digest(report.to_dict()), warned, data, [], verdict=view["text"], report=view,
                    notes=["the verdict counts the required rows LinkElf covers; a row not run has no evidence either way",
                           "receiver tests under a calibrated stress are not run by this server: the package's own functions run them"])
    return _keep(folder, summary)


def read(folder: Path) -> dict:
    """A job's summary, as :func:`write` kept it.

    Raises
    ------
    FileNotFoundError
        The job has no result.
    """
    return json.loads((folder / "result.json").read_text(encoding="ascii"))
