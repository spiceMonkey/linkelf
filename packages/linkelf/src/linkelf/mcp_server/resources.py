"""What the server teaches an assistant besides its tools: its instructions and its resources.

**Resources.** One per profile, ``linkelf://profile/<family>/<name>``: its parameter table (name, value, unit, source) and limits, as
``describe_profile`` gives them, in Markdown; a sheet profile, whose values a config sheet gives, shows its catalog entry and the rows of
its clause's parameter table where the package holds it. One per block type, ``linkelf://block/<type>``: its knobs, views and
signals in Markdown, then its page of the manual as the manual has it (reStructuredText). A
type's page is the one whose knob table is marked for it (``.. block-knobs: <type>``).
One per page of the manual's user guide, ``linkelf://guide/<page>``: a workflow explained, its example's code written in where the
manual includes it (:data:`GUIDE_PAGES`, ``pages/guide/``, written and checked by the same tool).
A finished job's: its whole summary, ``linkelf://job/<job>/result`` (JSON), each of its arrays, ``.../data/<name>`` (CSV, or
JSON), and each of its plots, ``.../plot/<kind>`` (PNG); they are read through ``resources/read`` and not listed, since jobs come and
go (``get_result`` names them).

**Instructions** (:data:`INSTRUCTIONS`): what LinkElf is, the tools in the order of use, that every figure is simulated, how the
handles behave, what the server never does, and the IEEE disclaimer as the manual's introduction states it.

No resource holds a standard's text: a profile cites clauses and tables and gives values.
"""

from __future__ import annotations

import json
import re
from functools import lru_cache
from importlib import resources as _res

from linkelf.mcp_server.library import ToolError
from linkelf.mcp_server.views import first_line

__all__ = ["INSTRUCTIONS", "RESOURCE_TEMPLATES", "GUIDE_PAGES", "guide_page", "block_pages", "block_page", "knob_table", "list_resources", "read_resource"]

INSTRUCTIONS = """\
LinkElf simulates high-speed serial links of IEEE 802.3 (100 Gb/s and 200 Gb/s per lane, electrical and optical) from block models,
with two engines on one description of a link: a statistical engine (the noise and interference at the slicer, and from them the
error ratio at any target) and a time-domain engine (symbols run through the blocks, their
loops closed, errors counted). Every figure LinkElf gives is simulated from its models: say "simulated" when you report one, never
"predicted" or "measured".

The tools, in the order of use:
1. list_profiles, describe_profile: the standards it judges and its reference designs, with values, units, limits and the clause or
   source each comes from.
2. list_block_types, describe_block_type: the blocks a link is built from, and the circuit types a block can run as.
3. load_channel: a channel's Touchstone files, from a folder the user let the server read.
4. create_link: a standard's reference link on a channel (a config sheet and a channel), the link a design profile describes, or blocks.
5. describe_link, edit_link: a link's blocks and settings; typed edits, each giving a new link.
   compare_circuits: every circuit type of a block sized side by side.
6. check_link: whether each engine would run a link, and whether a run of it is a compliance claim.
7. run: one analysis in one engine on a link (ber, sensitivity, tdecq, tdec, jitter_transfer, jitter_tolerance). tdecq judges a
   PAM4 transmitter, tdec an NRZ one, each on a design's transmitter (options {"part": "transmitter"}). It returns a job at once,
   with its estimate, its memory class and the memory it is expected to hold; a run estimated above the server's threshold (ten
   minutes by default), or over the memory the machine has free, starts only when called again with accept_cost=true, so tell the
   user the estimate first. One too large for the server is refused with what to change (fewer symbols). Heavy runs go one at a time: a time-domain
   count of more than 8 million symbols, and on nrz-200g-mrm-cpo every ber, sensitivity and jitter_transfer, and tdec above 64 samples
   per UI. An optical design (a link with a curve) runs in the time domain only. Three designs are explorations, no standard's:
   pam4-400g-cpx-dr-tfln, nrz-32g-vcsel-npo-mmf and nrz-4g-micro-led-npo; their results say how far to trust them, so pass that on.
   The last two are judged by ber's own reading of the target, bit by bit, not by sensitivity. A link a standard's config sheet configured runs at
   the settings it holds, as any link does: the sheet is an input.
8. sweep: one analysis over a list of values of one thing (a setting, a design's value, its corner or length, the channel), as one job.
   optimize: a search of a link's settings, on a link of blocks or one a config sheet configured; it keeps the link it finds.
   judge_pmd: a PMD's compliance report on the transmitter, channel and declared values given, row by row; its rows whose input is
   missing are not run, and it names what each lacks.
9. job_status, cancel_job: where a job is, its time against its estimate; stop it. job_status with wait_s waits for the job to end: use
   it until the job has ended, since a job stops when this server does, at the end of the session.
10. get_result, compare_results, plot: a finished job's figures, warnings, provenance and the Python that reruns it; several jobs side
   by side with what differs in their links; its plots as images. Its arrays are resources (linkelf://job/<job>/data/<name>).

The user guide's pages are resources (linkelf://guide/<page>): read one for how a workflow goes, what its figures mean and what the
models leave out. The prompts are the same workflows as a user starts them.

A block runs at its system level (its response, its stated noise) until it is given a circuit: a type, sized from the block's response, its
loading and a device table, the same way for every block that takes one (Ctle, Tia, AnalogFfe, AnalogDfe, a PamTransmitter's DriverFfe, DigitalCdr's
phase interpolator, SwitchingDriver, EsdNetwork). The type is the user's choice:
- they did not ask for a circuit: stay at the system level and say so;
- they named a type: use it;
- they want a circuit and named no type: call compare_circuits, show every type's power, bandwidth, noise and refusals side by side, recommend
  one with the reason, and let them decide;
- they told you to decide: pick by the goal they stated, such as the lowest power, and report the type and the reason.
The server never picks a type: a request without one is refused with the types.

Handles (link-..., chan-..., job-...) are kept on the user's disk and survive a restart; pass them back as given. An edit never changes
a link: it makes a new one. A standard's reference link edited in its structure (a bypass, an insertion, a removal, a replacement) is
a design: a run of it makes no compliance claim. A job that was running when the server stopped is failed with the reason; run it
again.

Give a result's warnings to the user as they are: each says what the run left out or where a model does not hold.

Report results in the terms the field reads: the bit error ratio against the target; for an optical link, the receiver sensitivity
(OMA at the target), the power margin and TDECQ (TDEC for NRZ) beside it, and the slicer margin second. A result is never a COM figure: COM is
the benchmark LinkElf is checked against, and a sheet an input. The one exception is a row of judge_pmd's report whose clause requires
COM: give that row as the report does, for that clause only.

The server reads files only inside the folders it was started with (--allow), writes only in its workspace, reaches no network and
runs no code it is given. Profiles cite clauses and tables and give values; no tool or resource gives a standard's text.

LinkElf is an independent project, not affiliated with, sponsored or endorsed by the IEEE or its 802.3 working group; IEEE is a
registered trademark of The Institute of Electrical and Electronics Engineers, Incorporated. Values taken from IEEE P802.3dj, a draft,
are cited to the draft and may change before the standard is approved.
"""

#: the resource templates: a profile's table, a block type's page, and a finished job's summary, arrays and plots
RESOURCE_TEMPLATES = (
    {"name": "profile", "title": "A profile's parameters", "uriTemplate": "linkelf://profile/{family}/{name}",
     "description": "A profile's values, units, limits and sources (list_profiles gives every family and name), in Markdown.",
     "mimeType": "text/markdown"},
    {"name": "block", "title": "A block type's page", "uriTemplate": "linkelf://block/{type}",
     "description": "A block type's knobs, views and signals, then its page of the manual (reStructuredText).",
     "mimeType": "text/markdown"},
    {"name": "guide", "title": "A page of the user guide", "uriTemplate": "linkelf://guide/{page}",
     "description": "A workflow explained, with its example's code: the manual's own page (reStructuredText).", "mimeType": "text/x-rst"},
    {"name": "job_result", "title": "A job's result", "uriTemplate": "linkelf://job/{job}/result",
     "description": "A finished job's whole summary, as get_result gives it, in JSON.", "mimeType": "application/json"},
    {"name": "job_data", "title": "A job's array", "uriTemplate": "linkelf://job/{job}/data/{name}",
     "description": "One array of a finished job (get_result lists them): CSV, every value by its shortest exact decimal, or JSON; a "
                    "sweep's table; a compliance report whole, as JSON and as a page.",
     "mimeType": "text/csv"},
    {"name": "job_plot", "title": "A job's plot", "uriTemplate": "linkelf://job/{job}/plot/{kind}",
     "description": "One plot of a finished job (get_result lists them), as a PNG image.", "mimeType": "image/png"},
)

_MARK = re.compile(r"^\.\. block-knobs: (\w+)\s*$", re.M)
_HEADING = re.compile(r"^.+\n-{3,}\n", re.M)
_ROW = re.compile(r"^(\s*)\* - (.*)$")
_CELL = re.compile(r"^(\s*)- (.*)$")
_COLUMNS = ("field", "unit", "default", "range", "meaning")


@lru_cache(maxsize=1)
def block_pages() -> dict:
    """``{page: text}``: every block page the package ships, by its name (``ctle``)."""
    folder = _res.files("linkelf.mcp_server").joinpath("pages", "blocks")
    return {p.name[:-4]: p.read_text(encoding="utf-8") for p in sorted(folder.iterdir(), key=lambda p: p.name)
            if p.name.endswith(".rst")}


def _guide_titles() -> dict:
    out = {}
    for p in sorted(_res.files("linkelf.mcp_server").joinpath("pages", "guide").iterdir(), key=lambda p: p.name):
        if p.name.endswith(".rst"):
            lines = p.read_text(encoding="utf-8").splitlines()
            out[p.name[:-4]] = next((a for a, b in zip(lines, lines[1:]) if a.strip() and b.startswith("===")), p.name[:-4])
    return out


#: the pages of the user guide the package ships: ``{page: its title}``
GUIDE_PAGES = _guide_titles()


def guide_page(page: str) -> str:
    """The text of a page of the user guide.

    Raises
    ------
    ToolError
        No such page.
    """
    if page not in GUIDE_PAGES:
        raise ToolError(f"no guide page {page!r}; the pages are {sorted(GUIDE_PAGES)}")
    return _res.files("linkelf.mcp_server").joinpath("pages", "guide", f"{page}.rst").read_text(encoding="utf-8")


@lru_cache(maxsize=1)
def _page_of() -> dict:
    out = {}
    for page, text in block_pages().items():
        for name in _MARK.findall(text):
            out[name] = page
    return out


def block_page(block_type: str) -> tuple[str | None, str]:
    """``(page, text)``: the manual's page of a block type, by the knob table marked for it; ``(None, "")`` for a type with none."""
    page = _page_of().get(block_type)
    return (page, block_pages()[page]) if page else (None, "")


def _clean(cell: str) -> str:
    return re.sub(r"\s+", " ", cell).strip()


def knob_table(block_type: str) -> list[dict]:
    """The rows of a block type's knob table on its page: ``{"field", "unit", "default", "range", "meaning"}`` each, as written.

    Examples
    --------
    >>> [r["field"] for r in knob_table("Ctle")][:3]
    ['``name``', '``timebase``', '``main``']
    """
    page, text = block_page(block_type)
    if not page:
        return []
    marks = list(_MARK.finditer(text))
    i = next(k for k, m in enumerate(marks) if m.group(1) == block_type)
    body = text[marks[i].end():marks[i + 1].start() if i + 1 < len(marks) else len(text)]
    heading = _HEADING.search(body)
    body = body[:heading.start()] if heading else body
    rows: list[list[str]] = []
    indent = None
    for line in body.splitlines():
        m = _ROW.match(line)
        if m:
            rows.append([m.group(2)])
            indent = None
            continue
        if not rows:
            continue
        c = _CELL.match(line)
        if c and (indent is None or len(c.group(1)) == indent):
            indent = len(c.group(1))
            rows[-1].append(c.group(2))
        elif line.strip() and not line.lstrip().startswith(":"):
            rows[-1][-1] += " " + line.strip()
    out = [dict(zip(_COLUMNS, map(_clean, r))) for r in rows if len(r) == len(_COLUMNS)]
    return [r for r in out if r["field"] != "Field"]


def _profile_uri(family: str, name: str) -> str:
    return f"linkelf://profile/{family}/{name}"


def list_resources() -> list[dict]:
    """Every resource: each profile's, each block type's and each guide page's, with its URI, name, title and MIME type."""
    from linkelf.blocks import block_types
    from linkelf.mcp_server.library import family_entries

    out = [{"uri": _profile_uri(p["family"], p["name"]), "name": p["id"], "title": p["title"], "mimeType": "text/markdown"}
           for p in family_entries()]
    out += [{"uri": f"linkelf://block/{n}", "name": f"block/{n}", "title": first_line(c.__doc__), "mimeType": "text/markdown"}
            for n, c in sorted(block_types().items())]
    out += [{"uri": f"linkelf://guide/{n}", "name": f"guide/{n}", "title": title, "mimeType": "text/x-rst"} for n, title in GUIDE_PAGES.items()]
    return out


def _value(v) -> str:
    text = json.dumps(v, ensure_ascii=False) if not isinstance(v, str) else v
    return text.replace("|", "\\|").replace("\n", " ")


def _profile_text(ws, family: str, name: str) -> str:
    from linkelf.mcp_server.library import describe_profile

    d = describe_profile(ws, f"{family}/{name}", whole=True)
    lines = [f"# {d['id']}", "", f"{d['title']}", "", f"- status: {d['status']}", f"- document: {d['document'] or 'LinkElf'}"]
    lines += [f"- {n}" for n in d["notes"]]
    lines += [f"- judged by: {j}" for j in d["judged_by"]]
    if d["needs_sheet"]:
        lines += [f"- config sheets: {', '.join(d['config_templates'])}",
                  "- its values come from a config sheet: describe_profile with sheet= gives them"]
    if d["parameters"]:
        lines += ["", "## Parameters", "", "| name | value | unit | source |", "|---|---|---|---|"]
        lines += [f"| {p['name']} | {_value(p['value'])} | {p['unit']} | {_value(p['source'])} |" for p in d["parameters"]]
    if d["limits"]:
        lines += ["", "## Limits", "", "| name | low | high |", "|---|---|---|"]
        lines += [f"| {x['name']} | {_value(x['low'])} | {_value(x['high'])} |" for x in d["limits"]]
    t = d["table"]
    if t:
        th = t["threshold"]
        lines += ["", f"## The clause's COM parameter table: {t['title']}", "", f"{t['document']}, tables {', '.join(t['tables'])}; "
                  f"pass: COM {th['relation']} {th['value_db']} dB ({th['source']}).", "",
                  "| table | row | symbol | value | unit | class |", "|---|---|---|---|---|---|"]
        lines += [f"| {r['table']} | {_value(r['row'])} | {r['symbol']} | {_value(r['value'])} | {r['unit']} | {r.get('class', '')} |"
                  for r in t["rows"]]
    lines += ["", "Sources cite clauses and tables; no standard's text is given here."]
    return "\n".join(lines) + "\n"


def _block_text(block_type: str) -> tuple[str, str | None]:
    from linkelf.blocks import block_types

    cls = block_types().get(block_type)
    if cls is None:
        raise ToolError(f"no block type {block_type!r}; list_block_types gives them")
    page, text = block_page(block_type)
    from linkelf.mcp_server.tools import _attr

    knobs = [*((k.name, k.kind, k.unit) for k in cls.KNOBS), ("bypass", "flag", "")]
    lines = [f"# {block_type}", "", first_line(cls.__doc__), "", f"- module: {cls.__module__}",
             f"- views: {', '.join(_attr(cls, 'views', True))}",
             f"- takes: {_attr(cls, 'input_domain') or 'nothing (a source)'} ({', '.join(_attr(cls, 'input_kinds', True))}); gives: "
             f"{_attr(cls, 'output_domain')} ({_attr(cls, 'output_kind')})", "", "## Knobs", "", "| knob | kind | unit |", "|---|---|---|"]
    lines += [f"| {n} | {k} | {u} |" for n, k, u in knobs]
    lines += ["", f"Its page of the manual follows ({page}.rst)." if page else "It has no page of its own in the manual."]
    return "\n".join(lines) + "\n", text or None


def read_resource(ws, uri: str) -> list[dict]:
    """The contents of a resource: ``[{"uri", "mimeType", "text"}, ...]``.

    Raises
    ------
    ToolError
        A URI the server does not serve.
    """
    m = re.fullmatch(r"linkelf://profile/([\w]+)/(.+)", uri)
    if m:
        return [{"uri": uri, "mimeType": "text/markdown", "text": _profile_text(ws, m.group(1), m.group(2))}]
    m = re.fullmatch(r"linkelf://block/(\w+)", uri)
    if m:
        summary, page = _block_text(m.group(1))
        out = [{"uri": uri, "mimeType": "text/markdown", "text": summary}]
        if page:
            out.append({"uri": uri, "mimeType": "text/x-rst", "text": page})
        return out
    m = re.fullmatch(r"linkelf://guide/(\w+)", uri)
    if m:
        return [{"uri": uri, "mimeType": "text/x-rst", "text": guide_page(m.group(1))}]
    m = re.fullmatch(r"linkelf://job/(job-[0-9a-f]{16})/(result|data/[\w.-]+|plot/\w+)", uri)
    if m:
        return _job_resource(ws, uri, m.group(1), m.group(2))
    raise ToolError(f"no resource {uri!r}: the server serves linkelf://profile/<family>/<name>, linkelf://block/<type>, linkelf://guide/<page> and a job's "
                    "linkelf://job/<job>/result, .../data/<name> and .../plot/<kind>")


def _job_resource(ws, uri: str, job: str, part: str) -> list[dict]:
    """A finished job's summary (JSON), one of its arrays (CSV or JSON) or one of its plots (PNG, base64)."""
    import base64

    from linkelf.mcp_server import results
    from linkelf.mcp_server.jobs import JobError, queue_for

    q = queue_for(ws)
    try:
        rec = q.get(job)
    except JobError as e:
        raise ToolError(str(e)) from None
    folder = q.folder / job
    if rec["state"] != "finished" or not (folder / "result.json").exists():
        raise ToolError(f"{job} has no result: it is {rec['state']} (job_status says where it is)")
    if part == "result":
        return [{"uri": uri, "mimeType": "application/json", "text": (folder / "result.json").read_text(encoding="ascii")}]
    kind, _, name = part.partition("/")
    if kind == "data":
        try:
            path, mime = results.data_file(folder, name)
        except FileNotFoundError:
            kept = [d["name"] for d in results.read(folder)["data"] if d.get("kept")]
            raise ToolError(f"{job} keeps no data {name!r}; it keeps {kept}") from None
        return [{"uri": uri, "mimeType": mime, "text": path.read_text(encoding="utf-8")}]
    path = folder / "plots" / f"{name}.png"
    if not path.is_file():
        raise ToolError(f"{job} has no plot {name!r}; it has {results.read(folder)['plots']}")
    return [{"uri": uri, "mimeType": "image/png", "blob": base64.b64encode(path.read_bytes()).decode("ascii")}]
