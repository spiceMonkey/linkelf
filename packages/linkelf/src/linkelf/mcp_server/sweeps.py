"""A sweep: one thing about a kept link varied over a list of values, the same analysis run at each, all in one job.

**What varies** (:data:`VARY`), each value making a kept link of its own, so any point can be described, edited or run alone:

- ``setting``: a block's knob, ``<block>.<knob>``. On a link whose run searches its receiver (the reference designs) the search would
  set the receiver again at every value, so a setting is swept there only with ``settings_from``, a finished job's settings, and the
  swept value is laid over them. The phase of a sampler that a clock recovery times is refused: a run samples at the loop's lock;
- ``design_value``: a value of the design's profile, by its name; the design is built again at each, and where its run searches its
  receiver the search is made again at each value unless ``settings_from`` holds it;
- ``option``: what the design's builder takes (its corner, a length of its synthetic channel, a variant);
- ``channel``: channel handles, on a standard's reference link or a design that takes one.

The link's earlier edits are applied again at every value (:func:`~linkelf.mcp_server.library.remade`). A value whose link would solve
a circuit at length while it is built is refused, with what to do: ``create_link`` makes that link as a job.

**The run.** Each point is planned as ``run`` plans it (:func:`~linkelf.mcp_server.analyses.plan`: the same function, arguments and
refusals), and every point's link is checked against the engine before the job is queued. The job's snippet is the points' own, once,
as a function of the link and the value; its worker calls it one point at a time (:func:`execute`), keeps what the table shows and lets
the result go before the next, so a sweep holds what one of its runs holds and is in that run's memory class. A point the package
refuses while it runs keeps its reason and the sweep goes on; a sweep with no point that ran fails.

**The estimate** is the points' own estimates summed, or the rate of earlier sweeps of the same kind on this machine.
"""

from __future__ import annotations

import dataclasses
import json

from linkelf.mcp_server import library as L
from linkelf.mcp_server.analyses import (_SEARCHED, WORKER_S, _builder, _key, _refuse_edits, engine_refusal, link_kind, memory_class, memory_need, plan,
                                         snippet_parts)
from linkelf.mcp_server.analyses import estimate as run_estimate
from linkelf.mcp_server.jobs import Analysis, Estimate
from linkelf.mcp_server.library import ToolError
from linkelf.mcp_server.store import StoreError

__all__ = ["VARY", "MAX_POINTS", "point_links", "plans", "estimate", "snippet", "execute", "SWEEP"]

#: what a sweep may vary
VARY = ("setting", "design_value", "option", "channel")
#: the most values of one sweep: a setting changes a built link; the others build one at each value, a few seconds each
MAX_POINTS = {"setting": 64, "design_value": 20, "option": 20, "channel": 20}


def _point(ws, entry: dict, link, vary: str, name: str, value):
    """``(link, profile, base, history, warnings)`` at one value."""
    record, history = entry["record"], list(entry.get("history", []))
    ref, base = record["profile"], record["base"]
    if vary == "setting":
        op = {"op": "set", "settings": {name: value}}
        made, said = L.captured(L.apply_op, link, op)
        return made, ref, base, [*history, op], said
    if vary == "channel":
        if base["kind"] == "blocks" or (base["kind"] == "profile" and not L.DESIGNS[ref["name"]].takes_channel):
            raise ToolError("this link takes no channel handle: sweep a setting of its channel block instead")
        try:
            ws.get("channels", str(value))
        except StoreError as e:
            raise ToolError(str(e)) from None
        base = {**base, "channel": value}
    else:
        if base["kind"] != "profile":
            raise ToolError(f"a {vary.replace('_', ' ')} is a reference design's, and this link was made from {base['kind']}: sweep a "
                            "setting of one of its blocks")
        if vary == "design_value":
            ref = L.profile_ref(ws, L.profile_id_of(ref), design_values={**ref["values"], name: value})
            options = base["options"]
            if name == "corner":
                options = {k: v for k, v in options.items() if k != "corner"}
            ref, base = L.design_base(ref, _taken(ref, options), base.get("channel"))
        else:
            if name == "part":
                raise ToolError("the part is what is judged, not a condition: make a link of each part")
            values = {k: v for k, v in ref["values"].items() if not (name == "corner" and k == "corner")}
            ref, base = L.design_base({**ref, "values": values}, {**_taken(ref, base["options"]), name: value}, base.get("channel"))
    why = L.build_solves(ws, base, ref)
    if why:
        raise ToolError(f"{why}, which takes minutes: make that link with create_link, which builds it as a job, and run it alone")
    made, said = L.remade(ws, base, ref, history)
    return made, ref, base, history, said


def _taken(ref: dict, options: dict) -> dict:
    """The options a design link was made with that its part takes (a record keeps the other parts' defaults too)."""
    parts = L.DESIGNS[ref["name"]].parts()
    part = options.get("part") or next(iter(parts))
    return {k: v for k, v in options.items() if k in ("part", "corner") or k in parts.get(part, ())}


def point_links(ws, entry: dict, vary: str, name: str, values: list) -> list[dict]:
    """The kept link of each value: ``{"value", "link" (its handle), "entry", "built", "warnings"}``.

    Raises
    ------
    ToolError
        A list too long or with a value twice, a name the link does not have, or a value the package refuses (it names the value).
    """
    if vary not in VARY:
        raise ToolError(f"a sweep varies one of {list(VARY)}, not {vary!r}")
    if vary == "channel" and name:
        raise ToolError("a channel has no name to give: values are the channel handles")
    if vary != "channel" and not name:
        raise ToolError(f"vary='{vary}' needs name: " + {"setting": "'<block>.<knob>', as describe_link lists them",
                                                          "design_value": "a value of the design's profile (describe_profile lists them)",
                                                          "option": "an option of the design (describe_profile lists them)"}[vary])
    if len(values) > MAX_POINTS[vary]:
        raise ToolError(f"{len(values)} values: a sweep of a {vary.replace('_', ' ')} takes at most {MAX_POINTS[vary]}")
    if len({json.dumps(v, sort_keys=True) for v in values}) != len(values):
        raise ToolError("a value is given twice: each point is one run")
    link = L.rebuild(ws, entry["record"])
    why = L.loop_sets(link, name) if vary == "setting" else ""
    if why:
        raise ToolError(why)
    out = []
    for value in values:
        try:
            made, ref, base, history, said = _point(ws, entry, link, vary, name, value)
            record = L.make_record(ws, made, ref, base)
        except ToolError as e:
            raise ToolError(f"at {name or 'channel'} = {value!r}: {e}") from None
        h = ws.put("links", record, history=history)
        out.append({"value": value, "link": h, "entry": {"handle": h, "record": record, "history": history}, "built": made,
                    "warnings": said})
    return out


def plans(ws, points: list[dict], vary: str, name: str, analysis: str, engine: str, given: dict, settings_job: dict | None) -> list[dict]:
    """Each point's plan, as ``run`` plans it, its link checked against the engine.

    Raises
    ------
    ToolError
        What ``run`` refuses of a point (it names the value); a setting swept where the run's own search would set it.
    """
    out = []
    for pt in points:
        record = pt["entry"]["record"]
        if vary == "setting" and settings_job is None and link_kind(record) in _SEARCHED:
            _refuse_edits(pt["entry"], link_kind(record), _builder(record))           # a setting its run would leave out, held or not
            raise ToolError("this design's run searches its receiver at every point and could set the swept setting again: run the design "
                            "once, then sweep with settings_from=<that job>, which holds every other setting where the search left it")
        try:
            p = plan(ws, pt["entry"], pt["built"], analysis, engine, given, settings_job)
            why = "" if analysis in ("tdecq", "tdec") else engine_refusal(ws, record, pt["built"], engine)
        except ToolError as e:
            raise ToolError(f"at {name or 'channel'} = {pt['value']!r}: {e}") from None
        if why:
            raise ToolError(f"at {name or 'channel'} = {pt['value']!r}: {why}")
        out.append(p)
    return out


def memory(ps: list[dict]) -> tuple[str, str]:
    """The sweep's memory class: the heaviest of its points', which run one at a time."""
    rows = [memory_class(p) for p in ps]
    cls, why = next((r for r in rows if r[0] == "heavy"), rows[0])
    return cls, f"its points run one at a time: {why}"


def need(queue, ps: list[dict]):
    """What the sweep is expected to hold (:class:`~linkelf.mcp_server.jobs.MemoryNeed`): its points run one at a time, so what the one that
    holds the most does; none where a point has no figure."""
    each = [memory_need(queue, p) for p in ps]
    most = next((m for m in each if m.gb is None), None) or max(each, key=lambda m: m.gb)
    return most if len(each) == 1 else dataclasses.replace(most, basis=f"the most of its {len(each)} points, which run one at a time: {most.basis}")


def estimate(queue, points: list[dict], ps: list[dict]) -> Estimate:
    """The sweep's estimate (module notes)."""
    n, key = len(ps), f"sweep/{_key(ps[0])}"
    rate = queue.measured_rate(key)
    if rate is not None:
        return Estimate(rate[0] * n, f"measured on this machine: {rate[0]:.3g} s per point, the median of the last {rate[1]} sweep(s) of "
                                     f"this kind ({key}), times {n} points", key, float(n), "point")
    each = [run_estimate(queue, p, pt["entry"]["record"]) for p, pt in zip(ps, points)]
    if any(e.seconds is None for e in each):
        return Estimate(None, next(e.basis for e in each if e.seconds is None), key, float(n), "point")
    total = sum(e.seconds for e in each) - (n - 1) * WORKER_S
    return Estimate(total, f"{n} points, each by its own estimate; the first: {each[0].basis}", key, float(n), "point")


def snippet(ws, points: list[dict], ps: list[dict], vary: str, name: str) -> str:
    """The Python that reruns the sweep without the server: ``point(handle, value)``, one run, and the points it is called at. It leaves
    each point's result, and what is read beside it, in ``points``."""
    over = f"{{{name!r}: decode(value)}}" if vary == "setting" else ""
    imports, body = snippet_parts(ws, ps[0], points[0]["entry"]["record"], kept="(LINKS / f'{handle}.json')", over=over)
    lines = [*imports, "", f"LINKS = Path({str(ws.root / 'links')!r})", f"POINTS = {[(pt['link'], pt['value']) for pt in points]!r}", "", "",
             "def point(handle, value):", f"    \"\"\"One run: the link kept for {name or 'the channel'} = value.\"\"\"",
             "    ber = standing = None", *(f"    {x}" for x in body),
             "    return {'result': result, 'link': link, 'profile': profile, 'ber': ber, 'standing': standing}", "", "",
             "if __name__ == '__main__':", "    points = [point(*p) for p in POINTS]", ""]
    return "\n".join(lines)


def execute(ctx) -> None:
    """A sweep in its worker: the snippet's ``point`` called at each value in turn, each result condensed into its row and let go
    (module notes)."""
    from linkelf.mcp_server import results

    rec, ws = ctx.record, ctx.workspace
    p = rec["plan"]
    namespace: dict = {"__name__": "linkelf_mcp_job"}
    exec(compile(rec["snippet"], f"<{rec['job']}>", "exec"), namespace)                    # defines point and POINTS, runs nothing
    rows, n = [], len(namespace["POINTS"])
    for i, (handle, value) in enumerate(namespace["POINTS"]):
        ctx.phase(f"point {i + 1} of {n} ({p['swept']} = {value!r})")
        ws.checked_files(ws.get("links", handle)["record"]["files"])
        try:
            got, said = L.captured(namespace["point"], handle, value)
        except (ValueError, ArithmeticError, IndexError, NotImplementedError) as e:           # what the package refuses of one point
            rows.append({"value": value, "link": handle, "error": f"{type(e).__name__}: {e}"})
            continue
        rows.append(results.sweep_row(p["points"][i], handle, value, got, [*p["built"][i], *said]))
        del got
    if all("error" in r for r in rows):
        raise RuntimeError("no point of the sweep ran: " + "; ".join(dict.fromkeys(r["error"] for r in rows)))
    results.write_sweep(ctx, rows)


#: the analysis every ``sweep`` job is
SWEEP = Analysis("sweep", "one thing varied over a list of values, an analysis at each", execute)
