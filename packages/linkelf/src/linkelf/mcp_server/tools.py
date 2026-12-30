"""The server's tools: their names, descriptions, JSON schemas and annotations, and what each does.

This module needs no MCP SDK: a tool is a :class:`ToolSpec` and :func:`call_tool` runs one on a :class:`~linkelf.mcp_server.store.Workspace`,
so the tools can be read, tested and called from Python as they are; :mod:`linkelf.mcp_server.server` puts them on the protocol. Each
tool takes and gives JSON that its schemas describe (JSON Schema 2020-12, the protocol's dialect), and gives a short text beside its
structured answer for clients that read only text. Units sit in the field names, as the package names them (``_db``, ``_ghz``,
``_ohm``). A refusal is a :class:`~linkelf.mcp_server.library.ToolError` whose message says how to put it right: the package's own
message for what the package refuses (a :class:`~linkelf.blocks.link.LinkError`, a
:class:`~linkelf.profiles.base.ProfileConflict`), and the folders, handles and values it expects for the rest.

The tools, in the order an assistant uses them:

- **discover**: ``list_profiles``, ``describe_profile``, ``list_block_types``, ``describe_block_type`` (read only);
- **build**: ``load_channel`` (Touchstone files from an allowed folder, kept as a channel handle), ``create_link`` (a
  standard's reference link on a channel, a reference design, or blocks), ``describe_link`` (read only), ``edit_link`` (typed
  edits, a new link each time) and ``check_link`` (read only: whether each engine would run it, and whether a run of it is a
  compliance claim);
- **run**: ``run`` (one analysis in one engine as a job, :mod:`~linkelf.mcp_server.analyses`: its estimate and memory class
  at once, the cost gate, :mod:`~linkelf.mcp_server.jobs`), ``sweep`` (one thing varied over a list of values,
  :mod:`~linkelf.mcp_server.sweeps`), ``optimize`` (a search of a link's settings, :mod:`~linkelf.mcp_server.searches`), ``judge_pmd`` (a
  PMD's compliance report, :mod:`~linkelf.mcp_server.judging`), ``job_status``, which waits for a job when asked to, and ``cancel_job``;
- **show**: ``get_result`` (a finished job's figures in its field's terms, its warnings, its provenance and the Python that
  reruns it, :mod:`~linkelf.mcp_server.results`), ``compare_results`` (several side by side, with what differs in their links) and
  ``plot`` (an image its worker drew, :mod:`~linkelf.mcp_server.plots`).

A link whose build solves a circuit at length (:func:`~linkelf.mcp_server.library.build_solves`) is built as a job too (:data:`BUILD`):
``create_link`` and ``edit_link`` then give a job in place of a link, and ``job_status`` gives the link when it is built.

``run``, ``sweep``, ``optimize`` and ``judge_pmd`` are not idempotent (each call queues a new job) and ``cancel_job`` neither, nor free of loss: it stops a job's work. No tool
runs code it is given, and no number in an answer comes from anywhere but the package.
"""

from __future__ import annotations

import inspect
from dataclasses import dataclass
from typing import Callable

from linkelf.mcp_server import library as L
from linkelf.mcp_server.checks import engine_checks
from linkelf.mcp_server.jobs import Analysis
from linkelf.mcp_server.library import ToolError
from linkelf.mcp_server.store import StoreError, Workspace, file_sha256
from linkelf.mcp_server.views import first_line, plain

__all__ = ["ToolSpec", "ToolResult", "TOOLS", "TOOL_NAMES", "WAIT_MAX_S", "BUILD", "tool", "call_tool"]

#: the longest ``job_status`` waits in one call, s: under the minute after which common MCP clients give a call up
WAIT_MAX_S = 50
#: what a build that solves a receive front end took on the machine this version was built on, s (the micro-ring design's 2.5D crossing)
BUILD_SOLVE_S = 231.0


@dataclass(frozen=True)
class ToolSpec:
    """One tool: what the protocol lists of it and the function that answers it.

    Attributes
    ----------
    name : str
    title : str
        A human-readable name.
    description : str
        What the tool does, when to use it, and what it refuses: the manual for the assistant.
    input_schema, output_schema : dict
        JSON Schema 2020-12 of its arguments and of its structured answer.
    read_only : bool
        Whether it changes nothing (``readOnlyHint``); the others only add records to the workspace, never change or delete one.
    handler : callable
        ``handler(workspace, arguments) -> (structured, text)``.
    """

    name: str
    title: str
    description: str
    input_schema: dict
    output_schema: dict
    read_only: bool
    handler: Callable
    idempotent: bool = True
    destructive: bool = False

    def annotations(self) -> dict:
        """The protocol's tool annotations: read only or additive, closed (no network); ``run`` not idempotent (each call a new job),
        ``cancel_job`` neither idempotent nor free of loss (it stops a job's work)."""
        return {"title": self.title, "readOnlyHint": self.read_only, "destructiveHint": self.destructive,
                "idempotentHint": self.idempotent, "openWorldHint": False}


@dataclass(frozen=True)
class ToolResult:
    """A tool's answer: ``structured`` (its output schema's object), ``text`` (a few lines for a client that reads only text) and
    ``images`` (``plot``'s: ``(PNG bytes, MIME type)`` each)."""

    structured: dict
    text: str
    images: tuple = ()


# ------------------------------------------------------------------ schema helpers

def _obj(properties: dict, required=(), description: str | None = None, additional=False) -> dict:
    out = {"type": "object", "properties": properties, "required": list(required), "additionalProperties": additional}
    if description:
        out["description"] = description
    return out


def _s(description: str, **more) -> dict:
    return {"type": "string", "description": description, **more}


def _arr(items: dict, description: str | None = None) -> dict:
    out = {"type": "array", "items": items}
    if description:
        out["description"] = description
    return out


_STRS = {"type": "array", "items": {"type": "string"}}
_ANY = {}
_NUM_OR_NULL = {"type": ["number", "null"]}
_LINK = _s("A link handle, link-<24 hex digits>, from create_link or edit_link.", pattern="^link-[0-9a-f]{24}$")
_CHANNEL = _s("A channel handle, chan-<24 hex digits>, from load_channel.", pattern="^chan-[0-9a-f]{24}$")
_PROFILE_ID = _s("A profile id, <family>/<name>, from list_profiles (sheet/802.3ck-KR, design/pam4-100g-pluggable).")
_CLAIM = {"type": "string", "enum": ["compliance", "design"]}
_PROFILE_LINE = _obj({"id": {"type": "string"}, "family": {"type": "string"}, "name": {"type": "string"}, "title": {"type": "string"},
                      "kind": {"type": "string", "enum": ["standard", "design"]}, "status": {"type": "string"},
                      "document": {"type": "string"}}, ["id", "family", "name", "title", "kind", "status", "document"])
_PARAMETER = _obj({"name": {"type": "string"}, "value": _ANY, "unit": {"type": "string"}, "source": {"type": "string"}},
                  ["name", "value", "unit", "source"])
_DEVICE_TABLE = _s("A device table the topology reads its devices' figures from: a shipped one by name (describe_block_type lists them), or a "
                   "table file's path in an allowed folder.")
_CIRCUIT_VALUES = {
    "loading": {"type": "object", "description": "What the circuit drives or is driven from, by name (describe_block_type's circuits.loading); left "
                "out where the block holds it."},
    "response": {"type": "object", "description": "What the circuit is sized to, by name, only for a block type whose circuits.response lists "
                 "values (DigitalCdr, SwitchingDriver)."},
    "device_table": _DEVICE_TABLE,
    "device_class": _s("The table's class; the topology's own when left out."),
    "device": {"type": "object", "description": "Device values and biases by name (each topology's own list in describe_block_type), over the "
               "table's."},
    "fields": {"type": "object", "description": "Fields of the block to change with the circuit, where a type takes its response in another form "
               "(an integrating summer: {'summer_tau_ui': 0, 'summer_window_ui': 0.5})."}}
_TOPOLOGY = _s("The circuit's type, a key describe_block_type lists (driver.shunt_branch). The server never picks one: compare_circuits sizes them "
               "side by side.")
_BLOCK_SPEC = _obj({"type": _s("A block type (list_block_types)."), "name": _s("The block's name, unique in the link."),
                    "fields": {"type": "object", "description": "The block's fields as describe_block_type lists them, in plain JSON "
                               "(a link spec's tagged forms where a value needs one); timebase is the link's when left out."},
                    "circuit": _obj({"topology": _TOPOLOGY, **_CIRCUIT_VALUES}, [], "Build the block with this circuit, sized from its "
                                    "response and loading (describe_block_type gives an example); left out: the block's system level.")},
                   ["type", "name"], "A block, named by its type: no code.")


def _text_lines(*lines) -> str:
    return "\n".join(x for x in lines if x)


# ------------------------------------------------------------------ discover

def _list_profiles(ws: Workspace, args: dict):
    fam = args.get("family")
    if fam is not None and fam not in L.FAMILIES:
        raise ToolError(f"no family {fam!r}; the families are {sorted(L.FAMILIES)}")
    rows = L.family_entries(fam)
    fams = [{"family": f.name, "title": f.title, "count": sum(r["family"] == f.name for r in rows)}
            for f in L.FAMILIES.values() if fam is None or f.name == fam]
    text = _text_lines(f"{len(rows)} profiles in {len(fams)} families:",
                       *(f"- {f['family']} ({f['count']}): {f['title']}" for f in fams),
                       "A link takes a sheet profile (with its config sheet) or a design; describe_profile gives one's values.")
    return {"profiles": rows, "families": fams}, text


def _describe_profile(ws: Workspace, args: dict):
    out = L.describe_profile(ws, args["profile"], sheet=args.get("sheet"), values=args.get("values_from", "sheet"),
                             names=args.get("parameters"))
    n_rows = 0 if out["table"] is None else len(out["table"]["rows"])
    text = _text_lines(f"{out['id']}: {out['title']} ({out['status']})",
                       (f"{len(out['procedures'])} requirements:\n" + "\n".join(f"- {r}" for r in out["procedures"]) if out["family"] == "pmd" else
                        f"{len(out['parameters'])} parameters, {len(out['limits'])} limits") + (f", {n_rows} rows of the clause's COM table"
                                                                                               if n_rows else ""),
                       *(f"judged by: {j}" for j in out["judged_by"]),
                       next((n for n in out["notes"] if n.startswith("a long profile")), ""),
                       "needs a config sheet for its values (sheet=)" if out["needs_sheet"] else "",
                       "Sources cite clauses and tables; no standard's text is given.")
    return out, text


_PER_BLOCK = "per block: it follows the block's fields"


def _attr(cls, name: str, many: bool = False):
    """A block type's declaration, or what says it is each block's own (a property of the block, not of its type)."""
    value = getattr(cls, name)
    if isinstance(value, property):
        return [_PER_BLOCK] if many else _PER_BLOCK
    return sorted(value) if many else value


def _block_line(name: str, cls) -> dict:
    return {"type": name, "summary": first_line(cls.__doc__), "module": cls.__module__, "views": _attr(cls, "views", True),
            "input_domain": _attr(cls, "input_domain"), "output_domain": _attr(cls, "output_domain"),
            "resource": f"linkelf://block/{name}"}


def _list_block_types(ws: Workspace, args: dict):
    from linkelf.blocks import block_types

    rows = [_block_line(n, c) for n, c in sorted(block_types().items())]
    return {"block_types": rows}, _text_lines(f"{len(rows)} block types:", *(f"- {r['type']}: {r['summary']}" for r in rows))


def _describe_block_type(ws: Workspace, args: dict):
    from linkelf.blocks import block_types
    from linkelf.mcp_server.circuits import options
    from linkelf.mcp_server.resources import block_page, knob_table

    types = block_types()
    name = args["type"]
    if name not in types:
        raise ToolError(f"no block type {name!r}; list_block_types gives them: {sorted(types)}")
    cls = types[name]
    page, _ = block_page(name)
    out = {**_block_line(name, cls), "doc": inspect.cleandoc(cls.__doc__ or "").split("\n\n")[0],
           "input_kinds": _attr(cls, "input_kinds", True), "output_kind": _attr(cls, "output_kind"),
           "side_inputs": dict(cls.side_inputs), "observables": sorted(cls.observables), "curve_slot": bool(cls.curve_slot),
           "noise_dependent": bool(cls.noise_dependent),
           "knobs": [{"name": k.name, "kind": k.kind, "unit": k.unit} for k in (*cls.KNOBS, *_bypass())],
           "fields": knob_table(name), "circuits": options(name), "page": page or "",
           "stages": "a block's stages follow its fields (a measured response, a curve, a source): describe_link lists the stages "
                     "of each block of a link"}
    text = _text_lines(f"{name}: {out['summary']}", f"knobs: {', '.join(k['name'] for k in out['knobs'])}",
                       f"{len(out['fields'])} fields; its page: {out['resource']}",
                       *([] if out["circuits"] is None else [
                           "circuits it can run as: " + "; ".join(f"{t['topology']}: {t['choose']}" for t in out["circuits"]["topologies"]),
                           out["circuits"]["rule"]]))
    return out, text


def _compare_circuits(ws: Workspace, args: dict):
    from linkelf.mcp_server import circuits as C

    if ("link" in args) == ("spec" in args):
        raise ToolError("compare_circuits takes a kept link and its block's name (link, block), or a block not in a link yet (spec, timebase)")
    request = {k: args[k] for k in ("loading", "response", "device_table", "device_class", "device", "fields") if args.get(k) is not None}
    if "link" in args:
        link = L.rebuild(ws, _entry(ws, args["link"])["record"])
        name = args.get("block")
        if "timebase" in args:
            raise ToolError("timebase goes with spec: a kept link has its own")
        if name not in link.blocks:
            raise ToolError(f"the link has no block {name!r}; it has {sorted(link.blocks)}")
        kind = type(link.blocks[name]).__name__
        if getattr(link.blocks[name], "bypass", False):
            raise ToolError(f"{name} is bypassed: restore it first (edit_link, bypass with on=false)")
        make = lambda part: L.apply_op(link, {"op": "circuit", "block": name, **part}).blocks[name]                      # noqa: E731
        how = f"edit_link on {args['link']} with {{'op': 'circuit', 'block': {name!r}, 'topology': <the type>, ...}} and the same values"
    else:
        if "timebase" not in args:
            raise ToolError("a block not in a link yet needs timebase ({'baud_gbd', 'samples_per_ui'})")
        spec = {k: v for k, v in args["spec"].items() if k != "circuit"}
        if args["spec"].get("circuit"):
            raise ToolError("give the circuit's values beside spec, not in it: compare_circuits sizes every type")
        kind, name, tb = spec.get("type"), spec.get("name"), L._timebase(args["timebase"])
        make = lambda part: L.make_block({**spec, "circuit": part}, tb)                                                  # noqa: E731
        if str(kind) in C.SLOTS and not C.needs_type(kind, spec.get("fields") or {}):
            L.make_block(spec, tb)                                         # what is wrong with the block itself, said once
        how = "the block's 'circuit': {'topology': <the type>, ...} with the same values, in create_link, insert or replace"
    rows = C.compare(ws, str(kind), make, request, args.get("topologies"), args.get("by_topology"))
    out = {"block": str(name), "type": str(kind), "candidates": rows, "rule": C.RULE, "next": how}
    text = [f"{name} ({kind}), {len(rows)} circuit type(s) sized:"]
    for r in rows:
        text.append(f"- {r['topology']}: {r['choose']}")
        text.append("  refused: " + r["refusal"] if not r["fits"] else "  " + ", ".join(
            f"{f['name']} {f['value']:.4g} {f['unit']}".rstrip() if isinstance(f["value"], (int, float)) and not isinstance(f["value"], bool) else
            f"{f['name']} {f['value']}" for f in r["figures"] if not isinstance(f["value"], (list, dict)))
            + (f". {r['note']}" if r["note"] else "") + (f". It does not take {r['not_taken']}" if r["not_taken"] else ""))
    if any(not r["fits"] for r in rows):
        text.append("What one type alone takes, or takes otherwise, goes under by_topology.")
    return out, _text_lines(*text, "To use one: " + how)


def _bypass():
    from linkelf.blocks import Knob

    return (Knob("bypass", "flag"),)                    # every block's, as Block.knobs() adds it


# ------------------------------------------------------------------ build

def _file_info(ws: Workspace, role: str, path: str, nyquist_ghz, band, order=None) -> tuple[dict, object]:
    """``(info, port order)``: one file's reading; the through file's port order is detected and a crosstalk file takes it."""
    from linkelf.io.touchstone import detect_port_order, read_touchstone

    try:
        real = ws.readable(path, f"{role} file")
    except StoreError as e:
        raise ToolError(str(e)) from None
    try:
        ts = read_touchstone(real)
    except (ValueError, OSError) as e:
        raise ToolError(f"{path} is not a Touchstone file the package reads: {e}") from None
    f = ts.f_hz
    info = {"role": role, "path": str(real), "sha256": file_sha256(real), "ports": int(ts.s.shape[1]), "points": int(f.size),
            "f_min_ghz": float(f[0]) / 1e9, "f_max_ghz": float(f[-1]) / 1e9, "z_ref_ohm": float(ts.z_ref_ohm),
            "loss_at_nyquist_db": None, "note": ""}
    if nyquist_ghz is None:
        info["note"] = "give nyquist_ghz for its loss there"
        return info, order
    if info["ports"] != 4:
        info["note"] = "the loss at Nyquist is read from a .s4p's differential transmission; this file has " \
                       f"{info['ports']} ports"
        return info, order
    from linkelf.core.analysis.interference_tolerance import insertion_loss_db
    from linkelf.system.electrical_checks import measured_ports

    try:
        if role == "thru":
            order = detect_port_order(ts.s, ts.f_hz)
        elif order is None:
            info["note"] = "the loss is not read: the through file's port order was not found, and a crosstalk file takes it"
            return info, order
        ports = measured_ports(real, float(ts.z_ref_ohm), port_order=[int(i) for i in order])
        s21 = ports.transmission()
        info["loss_at_nyquist_db"] = float(insertion_loss_db(ports.f_hz, s21, float(nyquist_ghz) * 1e9))
        info["note"] = "-20 log10 |S21| of the differential pair, " + ("its port order detected" if role == "thru" else
                                                                       "in the through file's port order")
    except ValueError as e:
        info["note"] = f"the loss is not read: {e}"
        return info, (None if role == "thru" else order)
    if band is not None and role == "thru":
        import numpy as np

        from linkelf.core.analysis.loss_fits import fitted_insertion_loss

        try:
            with np.errstate(divide="ignore"):
                il = -20.0 * np.log10(np.abs(s21))
            fit = fitted_insertion_loss(ports.f_hz, il, band[0] * 1e9, band[1] * 1e9, float(ports.f_hz[1] - ports.f_hz[0]))
            dev = fit.il_db - fit.fitted_db
            info["ild_at_nyquist_db"] = info["loss_at_nyquist_db"] - float(fit.at(float(nyquist_ghz) * 1e9))
            info["ild_max_abs_db"] = float(np.max(np.abs(dev)))
            info["note"] += "; ILD from the fitted insertion loss of IEEE 802.3 Annex 93A.3 over the band given"
        except ValueError as e:
            info["note"] += f"; the ILD is not read: {e}"
    return info, order


def _load_channel(ws: Workspace, args: dict):
    nyq = args.get("nyquist_ghz")
    band = args.get("ild_band_ghz")
    if band is not None and (nyq is None or len(band) != 2 or not 0 <= band[0] < band[1]):
        raise ToolError("ild_band_ghz is [low, high] with 0 <= low < high, and needs nyquist_ghz")
    thru, order = _file_info(ws, "thru", args["thru"], nyq, band)
    fext = [_file_info(ws, "fext", p, nyq, None, order)[0] for p in args.get("fext", [])]
    nxt = [_file_info(ws, "next", p, nyq, None, order)[0] for p in args.get("next", [])]
    keep = lambda i: {"path": i["path"], "sha256": i["sha256"]}            # noqa: E731
    record = {"format": 1, "thru": keep(thru), "fext": [keep(i) for i in fext], "next": [keep(i) for i in nxt]}
    files = [thru, *fext, *nxt]
    h = ws.put("channels", record, summary=files)
    out = {"channel": h, "files": files, "nyquist_ghz": nyq, "fext": len(fext), "next": len(nxt)}
    loss = thru["loss_at_nyquist_db"]
    text = _text_lines(f"channel {h}: a through file, {len(fext)} far-end and {len(nxt)} near-end crosstalk files",
                       f"through: {thru['ports']} ports, {thru['f_min_ghz']:.4g} to {thru['f_max_ghz']:.4g} GHz"
                       + ("" if loss is None else f", {loss:.2f} dB at {nyq:g} GHz"),
                       "Nothing is copied: a link made from it reads the files where they are.")
    return out, text


_DESIGN_OPTIONS = _obj({"part": {"type": "string", "enum": ["link", "transmitter"], "description": "the pluggables (pam4-100g-pluggable, "
                                 "pam4-200g-siph-pluggable), nrz-200g-mrm-cpo and pam4-400g-cpx-dr-tfln: the link end to end (default) "
                                 "or the transmitter alone, to the light at its test point (what tdecq, or nrz-200g-mrm-cpo's tdec, "
                                 "judges)."},
                        "corner": {"type": "string", "enum": ["nominal", "cold", "hot", "low_laser", "low_efficiency", "slow_junction",
                                                              "lock_red", "lock_blue", "hot_k", "mpi_worst_phase",
                                                              "wide_eo", "c2m_5db", "slow_driver",
                                                              "push_pull_wire", "least_energy", "least_energy_wire", "steering_same_drive",
                                                              "steering_bump", "steering_wire", "slow_drive", "electrical_reading",
                                                              "single_mode", "om4",
                                                              "light_fec", "corrected", "steering", "steering_light_fec",
                                                              "illumination_fiber", "illumination_fiber_light_fec"],
                                   "description": "pam4-100g-pluggable: the EML's temperature corner (nominal, cold, hot); "
                                                  "pam4-200g-siph-pluggable: nominal, the laser at 70 mW (low_laser), the "
                                                  "modulator at its least efficient (low_efficiency) or its junction slower, "
                                                  "47 GHz at 2.5 mm (slow_junction); nrz-200g-mrm-cpo: nominal, the rings' lock "
                                                  "10 pm off its set point to the red (lock_red) or the blue (lock_blue), the rings' "
                                                  "self-heating at 160 pm/mW (hot_k), or the modules' reflections at their worst "
                                                  "phase (mpi_worst_phase); pam4-400g-cpx-dr-tfln: nominal, 5 dB more between host and module "
                                                  "(c2m_5db), a wider modulator (wide_eo) or a slower driver (slow_driver); "
                                                  "nrz-32g-vcsel-npo-mmf: nominal, its driver and package (push_pull_wire, "
                                                  "steering_same_drive, steering_bump, steering_wire), its least-energy points "
                                                  "(least_energy, least_energy_wire), a slow drive (slow_drive), the laser's response "
                                                  "read the other way (electrical_reading), another fiber (single_mode, om4); "
                                                  "nrz-4g-micro-led-npo: nominal (1e-12, no code), under a light code (light_fec) or a "
                                                  "host's own (corrected), a steered driver (steering, steering_light_fec), an "
                                                  "illumination fiber (illumination_fiber, illumination_fiber_light_fec)."},
                        "tx_jitter": {"type": "boolean", "description": "the pluggables and nrz-200g-mrm-cpo: the transmitter's jitter "
                                      "(default on)."},
                        "laser_noise": {"type": "boolean", "description": "the pluggables and nrz-200g-mrm-cpo: the laser's RIN and phase noise "
                                        "(default on); pam4-400g-cpx-dr-tfln: the laser's RIN (default on)."},
                        "ctle_index": {"type": ["integer", "null"], "description": "the pluggables: the CTLE's DC gain, an index "
                                       "into the profile's g_DC; default the gain nearest -6 dB."},
                        "dispersion": {"type": ["string", "null"], "enum": ["min", "max", None], "description": "pam4-200g-siph-pluggable: "
                                       "the fiber's dispersion, the nominal fiber's (null, default) or the transmitter test's least or "
                                       "greatest at the lane's wavelength; nrz-200g-mrm-cpo: the fiber's own (null, default) or the "
                                       "interface's least or greatest over its length."},
                        "package_case": {"type": "integer", "minimum": 1, "description": "nrz-25g-reference: the package case, "
                                         "counted from 1 (default 2)."},
                        "length_mm": {"type": "number", "description": "nrz-25g-reference: its synthetic backplane's length, mm "
                                      "(default 830)."},
                        "crosstalk": {"type": "boolean", "description": "nrz-25g-reference: its synthetic crosstalk paths (default on)."},
                        "interpolator": {"type": ["string", "null"], "enum": ["illustrative", None], "description": "the NRZ reference "
                                         "links: the loop's phase interpolator, 'illustrative' (the profile's code-to-phase table) or "
                                         "null (an ideal one of the profile's step)."},
                        "samples_per_ui": {"type": ["integer", "null"], "description": "the pluggables' and nrz-200g-mrm-cpo's "
                                           "transmitter: the grid (default the profile's TDECQ, or TDEC, grid); pam4-400g-cpx-dr-tfln's too "
                                           "(default its profile's M, 32)."},
                        "detector": {"type": "string", "enum": ["dfe", "mlsd"], "description": "pam4-400g-cpx-dr-tfln's link: what follows its "
                                     "FFE, a 1-tap DFE (default) or an MLSD."},
                        "alpha": {"type": ["number", "null"], "description": "pam4-400g-cpx-dr-tfln's link: its receiver's target 1 + alpha D, "
                                  "the DFE's held tap or the MLSD's target (default the profile's dfe_alpha, 1.0)."},
                        "precoding": {"type": ["boolean", "null"], "description": "pam4-400g-cpx-dr-tfln's link: the precoding (default: on "
                                      "where alpha is the profile's precoding_alpha_min or more)."},
                        "jitter": {"type": "boolean", "description": "pam4-400g-cpx-dr-tfln: the transmitter's random jitter beyond its SNR "
                                   "and, on the link end to end, the sampler's clock's (default off)."},
                        "level_table": {"type": "boolean", "description": "the pluggables' transmitter: its level table "
                                        "(default on)."},
                        "neighbours": {"type": "boolean", "description": "nrz-200g-mrm-cpo's link: the group's other three lanes as "
                                       "crosstalk at the photodiode (default on)."},
                        "neighbour_shot_noise": {"type": "boolean", "description": "nrz-200g-mrm-cpo's link: the shot noise of the "
                                                 "neighbours' leaked light (default on)."},
                        "bus_rings": {"type": "boolean", "description": "nrz-200g-mrm-cpo's link: the neighbours' modulator rings on "
                                      "the lane's light, driven by their own data (default on)."},
                        "thermal": {"type": "boolean", "description": "nrz-200g-mrm-cpo: the ring's self-heating in time (default off: held at its heater's balance, its wander counted in the lock's error)."},
                        "reflections": {"type": "boolean", "description": "nrz-200g-mrm-cpo: the fiber plant's and the modules' "
                                        "reflections (default on)."},
                        "rin_test": {"type": "boolean", "description": "nrz-200g-mrm-cpo's transmitter: the RIN test's reflector past "
                                     "it (default off; analysis tdec adds it by itself, at its phases)."}},
                       description="What build_link takes for the profile: its corner, its part and its variants; each design takes "
                                   "its own (describe_profile lists them).")


def _create_link(ws: Workspace, args: dict, in_job: bool = False):
    kind = args["from"]
    given = set(args) - {"from", "accept_cost"}
    allowed = {"reference": {"profile", "sheet", "values_from", "channel", "package_case"},
               "profile": {"profile", "design_values", "options", "channel"},
               "blocks": {"timebase", "blocks", "profile", "design_values"}}[kind]
    if given - allowed:
        raise ToolError(f"from='{kind}' takes {sorted(allowed)}; not {sorted(given - allowed)}")
    if kind == "reference":
        for k in ("profile", "sheet", "channel"):
            if k not in args:
                raise ToolError(f"from='reference' needs {k}: a sheet profile id, its config sheet and a channel handle (load_channel)")
        ref = L.profile_ref(ws, args["profile"], sheet=args["sheet"], values=args.get("values_from", "sheet"))
        if ref["family"] != "sheet":
            raise ToolError("from='reference' builds a standard's reference link: give a sheet profile; a design is from='profile'")
        _channel_known(ws, args["channel"])
        base = {"kind": "reference", "channel": args["channel"], "package_case": int(args.get("package_case", 1))}
    elif kind == "profile":
        if "profile" not in args:
            raise ToolError(f"from='profile' needs profile: one of {['design/' + n for n in L.DESIGNS]}")
        ref = L.profile_ref(ws, args["profile"], design_values=args.get("design_values"))
        if ref["family"] != "design":
            raise ToolError("from='profile' builds the link a design profile describes: give a design/ profile; a standard's link is "
                            "from='reference'")
        if "channel" in args and L.DESIGNS[ref["name"]].takes_channel:
            _channel_known(ws, args["channel"])
        ref, base = L.design_base(ref, args.get("options") or {}, args.get("channel"))
        why = "" if in_job else L.build_solves(ws, base, ref)
        if why:
            return _build_job(ws, "create_link", args, why, made=kind, profile=L.profile_id_of(ref))
    else:
        if "timebase" not in args or not args.get("blocks"):
            raise ToolError("from='blocks' needs timebase ({'baud_gbd', 'samples_per_ui'}) and blocks, in signal order")
        if args.get("profile") is not None:
            ref = L.profile_ref(ws, args["profile"], design_values=args.get("design_values"))
            if ref["family"] != "design":
                raise ToolError("a link of blocks takes a design profile, or none")
        else:
            ref = L.profile_ref(ws, None, design_values=args.get("design_values"))
        base = {"kind": "blocks", "timebase": args["timebase"], "blocks": [L.block_whole(ws, b) for b in args["blocks"]]}
    link, said = L.captured(L.build_base, ws, base, ref)
    return _kept(ws, link, ref, base, [], said, made=kind)


def _build_job(ws: Workspace, name: str, args: dict, why: str, *, made: str, profile, came_from=None):
    """Queue the tool call that builds a link as a job (module notes): the answer names the job, and no link yet."""
    from linkelf.mcp_server.jobs import Estimate, JobError

    q = _queue(ws)
    key = "build/" + str(profile)
    rows = q.measured(key)
    est = (Estimate(sorted(s for _, s in rows)[len(rows) // 2], f"measured on this machine: the median of the last {len(rows)} build(s) of "
                                                                 "this design that solved its receive front end", key) if rows else
           Estimate(BUILD_SOLVE_S, "the package's timing of one receive front end's solve when this version was built", key))
    call = {k: v for k, v in args.items() if k != "accept_cost"}
    try:
        rec = q.submit(BUILD, arguments={"tool": name, "call": call}, memory_class="light", estimate=est,
                       accept_cost=bool(args.get("accept_cost")), plan={"analysis": "build_link", "profile_id": profile},
                       memory_why="a circuit's solve")
    except JobError as e:
        raise ToolError(str(e)) from None
    empty = {"from": made, "profile": profile, "through": [], "aggressors": [], "feeds": [], "blocks": 0, "edits": [], "claim": "design",
             "claim_reasons": [], "warnings": []}
    out = {"link": None, "job": rec["job"], **empty}
    if came_from is not None:
        out = {"link": None, "job": rec["job"], "from_link": came_from, "applied": [], **empty}
    return out, _text_lines(f"no link yet: {why}. {rec['job']} builds it.", _est_line(est),
                            "job_status (with wait_s) gives the link's handle when it has finished; it stays kept after that.")


def _execute_build(ctx) -> None:
    """A link built in a job's worker: the tool call the server left to it, its answer kept as ``built.json``."""
    import json

    a = ctx.arguments
    ctx.phase("building the link: solving its receive front end")
    out, text = {"create_link": _create_link, "edit_link": _edit_link}[a["tool"]](ctx.workspace, dict(a["call"]), in_job=True)
    (ctx.folder / "built.json").write_text(json.dumps({"answer": out, "text": text}, allow_nan=False), encoding="ascii", newline="\n")


def _built(q, job: str) -> dict | None:
    """The answer a finished build job kept, or None."""
    import json

    path = q.folder / job / "built.json"
    return json.loads(path.read_text(encoding="ascii"))["answer"] if path.is_file() else None


def _channel_known(ws: Workspace, handle: str) -> None:
    try:
        ws.get("channels", handle)
    except StoreError as e:
        raise ToolError(str(e)) from None


def _target(ws: Workspace, ref):
    if ref is None or ref["family"] != "design":
        return None
    try:
        p = L.make_profile(ws, ref)
        return plain(p.value("DER_0")) if "DER_0" in p.parameters else None
    except ToolError:
        return None


def _kept(ws: Workspace, link, ref, base, history, said, made, came_from=None, applied=()):
    record = L.make_record(ws, link, ref, base)
    h = ws.put("links", record, history=history)
    who, why = L.claim(record, link, _target(ws, ref))
    out = {"link": h, "job": None, "from": made, "profile": L.profile_id_of(ref), "through": list(link.through),
           "aggressors": [a.name for a in link.aggressors], "feeds": list(link.feeds), "blocks": len(link.blocks),
           "edits": list(link.edits), "claim": who, "claim_reasons": why, "warnings": said}
    if came_from is not None:
        out = {"link": h, "job": None, "from_link": came_from, "applied": list(applied),
               **{k: v for k, v in out.items() if k not in ("link", "job")}}
    text = _text_lines(f"link {h}" + (f" (from {came_from})" if came_from else "") + f": {len(link.blocks)} blocks, through "
                       + " -> ".join(link.through),
                       f"{who}: {'; '.join(why)}", *(f"warning: {w}" for w in said),
                       "check_link says whether each engine would run it.")
    return out, text


def _entry(ws: Workspace, handle: str) -> dict:
    try:
        return ws.get("links", handle)
    except StoreError as e:
        raise ToolError(str(e)) from None


def _describe_link(ws: Workspace, args: dict):
    entry = _entry(ws, args["link"])
    record = entry["record"]
    link = L.rebuild(ws, record)
    names = args.get("blocks")
    if names:
        missing = sorted(set(names) - set(link.blocks))
        if missing:
            raise ToolError(f"the link has no block {missing}; it has {sorted(link.blocks)}")
    shown = [n for n in link.blocks if not names or n in names]
    who, why = L.claim(record, link, _target(ws, record["profile"]))
    base = {k: v for k, v in record["base"].items() if k != "blocks"}
    out = {"link": args["link"], "from": record["base"]["kind"], "profile": L.profile_id_of(record["profile"]), "base": base,
           "through": list(link.through),
           "aggressors": [{"name": a.name, "kind": a.kind, "join_before": a.join_before, "blocks": list(a.blocks)} for a in link.aggressors],
           "feeds": [{"input": k, "blocks": list(v)} for k, v in link.feeds.items()],
           "routes": [{"source": r.source, "target": r.target, "setting": r.setting, "latency_ui": plain(r.latency_ui)} for r in link.routes],
           "adapters": [{"name": n, "type": type(a).__name__} for n, a in link.adapters.items()],
           "edits": list(link.edits), "history": entry.get("history", []), "blocks": [L.block_view(link, n) for n in shown],
           "claim": who, "claim_reasons": why, "files": [f["path"] for f in record["files"]]}
    text = _text_lines(f"link {args['link']}: {out['from']}" + (f", profile {out['profile']}" if out["profile"] else ""),
                       "through: " + " -> ".join(link.through),
                       *(f"aggressor {a['name']} ({a['kind']}): {' -> '.join(a['blocks'])}, joins before {a['join_before']}"
                         for a in out["aggressors"]),
                       f"edits: {'; '.join(link.edits) or 'none'}", f"{who}: {'; '.join(why)}")
    return out, text


def _edit_link(ws: Workspace, args: dict, in_job: bool = False):
    entry = _entry(ws, args["link"])
    record = entry["record"]
    history = list(entry.get("history", []))
    link = L.rebuild(ws, record)
    ref, base = record["profile"], record["base"]
    applied, said = [], []
    for i, op in enumerate(args["edits"]):
        kind = op.get("op")
        if kind in ("swap_channel", "swap_profile"):
            if kind == "swap_channel":
                if base["kind"] == "blocks" or (base["kind"] == "profile" and not L.DESIGNS[ref["name"]].takes_channel):
                    raise ToolError(f"edit {i}: this link's channel is not a channel handle's (it was made from {base['kind']}): "
                                    "replace its channel block instead")
                _channel_known(ws, op["channel"])
                base = {**base, "channel": op["channel"]}
            else:
                new = L.profile_ref(ws, op["profile"], sheet=op.get("sheet"), values=op.get("values_from", "sheet"),
                                    design_values=op.get("design_values"))
                if base["kind"] == "reference" and (new is None or new["family"] != "sheet"):
                    raise ToolError(f"edit {i}: a standard's reference link takes another sheet profile; a design is a new link "
                                    "(create_link from='profile')")
                if base["kind"] == "profile" and (new is None or new["family"] != "design" or new["name"] != ref["name"]):
                    raise ToolError(f"edit {i}: a design's link takes its own design's profile with other values "
                                    f"(design/{ref['name']} with design_values)")
                if base["kind"] == "blocks" and new is not None and new["family"] != "design":
                    raise ToolError(f"edit {i}: a link of blocks takes a design profile, or none")
                ref = new
                if base["kind"] == "profile":
                    ref, base = L.at_corner(ref, base)
            applied.append(f"{kind}: " + (op["channel"] if kind == "swap_channel" else str(op["profile"])))
            if base["kind"] == "blocks":                 # its blocks are its own: only the profile changes
                continue
            why = "" if in_job else L.build_solves(ws, base, ref)
            if why:
                return _build_job(ws, "edit_link", args, why, made=base["kind"], profile=L.profile_id_of(ref), came_from=args["link"])
            try:
                link, w = L.remade(ws, base, ref, history)
            except ToolError as e:
                raise ToolError(f"edit {i} ({kind}): {e}") from None
            said += w
            continue
        try:
            op = L.made_whole(ws, link, op)
            link, w = L.captured(L.apply_op, link, op)
        except ToolError as e:
            raise ToolError(f"edit {i}: {e}") from None
        said += w
        history.append(op)
        applied.append(_op_text(op))
    return _kept(ws, link, ref, base, history, list(dict.fromkeys(said)), made=base["kind"], came_from=args["link"], applied=applied)


def _op_text(op: dict) -> str:
    kind = op.get("op")
    if kind == "set":
        return "set " + ", ".join(f"{k} = {v!r}" for k, v in op["settings"].items())
    if kind == "bypass":
        return f"{'bypass' if op.get('on', True) else 'restore'} {op['block']}"
    if kind == "insert":
        return f"insert {op['block'].get('name')} ({op['block'].get('type')}) " + (f"after {op['after']}" if "after" in op else
                                                                                   f"before {op['before']}")
    if kind == "circuit":
        return f"{op['block']} as the circuit {op['topology']}"
    if kind == "remove":
        return f"remove {op['block']}"
    return f"replace {op['block']} with {op['with'].get('name')} ({op['with'].get('type')})"


def _check_link(ws: Workspace, args: dict):
    from linkelf.mcp_server.analyses import _builder, _refuse_edits, link_kind

    entry = _entry(ws, args["link"])
    record = entry["record"]
    link = L.rebuild(ws, record)
    which = args.get("engine", "both")
    engines = ("statistical", "time_domain") if which == "both" else (which,)
    (conf, problems, unused), said = L.captured(L.configured, ws, record, link)
    who, why = L.claim(record, link, _target(ws, record["profile"]))
    checks = {}
    if conf is not None:
        checks, w = L.captured(engine_checks, conf, engines)
        said += w
        try:                                              # a design whose run builds its link again would leave this one's edits out
            _refuse_edits(entry, link_kind(record), _builder(record))
        except ToolError as e:
            checks = {k: {**c, "runs": False, "problems": [*c["problems"], str(e)]} for k, c in checks.items()}
    else:
        checks = {e: {"runs": False, "problems": ["it cannot be configured: " + "; ".join(problems)]} for e in engines}
        if "statistical" in checks:
            checks["statistical"]["path"] = "unknown"
        if "time_domain" in checks:
            checks["time_domain"]["mode"] = "closed_loop" if link.routes else "open_loop"
    out = {"link": args["link"], "profile": L.profile_id_of(record["profile"]), "claim": who, "claim_reasons": why,
           "configure": {"ok": conf is not None, "problems": problems, "unused": unused}, "engines": checks,
           "edits": list(link.edits), "warnings": list(dict.fromkeys(said))}
    lines = [f"link {args['link']}: {who}: {'; '.join(why)}",
             "configure: " + ("ok" if conf is not None else "refused: " + "; ".join(problems))]
    for e, c in checks.items():
        lines.append(f"{e.replace('_', '-')}: " + ("runs" if c["runs"] else "refused: " + "; ".join(c["problems"]))
                     + (f" ({c.get('path') or c.get('mode')})" if c.get("path") or c.get("mode") else ""))
    return out, _text_lines(*lines)


# ------------------------------------------------------------------ run, jobs and results

def _queue(ws: Workspace):
    from linkelf.mcp_server.jobs import queue_for

    return queue_for(ws)


def _job(q, job: str) -> dict:
    from linkelf.mcp_server.jobs import JobError

    try:
        return q.get(job)
    except JobError as e:
        raise ToolError(str(e)) from None


def _run(ws: Workspace, args: dict):
    from linkelf.mcp_server import analyses as A
    from linkelf.mcp_server.store import digest

    q = _queue(ws)
    handle = args["link"]
    entry = _entry(ws, handle)
    record = entry["record"]
    link = L.rebuild(ws, record)
    analysis, engine = args["analysis"], args.get("engine", "statistical")
    settings_job = _settings_job(q, args)
    given = {k: args.get(k) for k in ("n_symbols", "seed", "pattern", "f_hz", "settings_from", "rin_test", "check")}
    p = A.plan(ws, entry, link, analysis, engine, given, settings_job)
    if analysis not in ("tdecq", "tdec"):                    # the engine's own refusals, before a job (check_link's reading)
        refusal = A.engine_refusal(ws, record, link, engine)
        if refusal:
            raise ToolError(refusal)
    (cls, why), need = A.memory_class(p), A.memory_need(q, p)
    est = A.estimate(q, p, record)
    what = f"{analysis} in the {engine.replace('_', '-')} engine on {handle} ({p['function']})"
    return _start(ws, args, A.ANALYSIS, p, cls, why, need, est, what, link=handle, link_digest=digest(record), arguments=given,
                  snippet=lambda: A.snippet(ws, p, record, q.settings.processes))


def _settings_job(q, args: dict) -> dict | None:
    """The record of the finished job ``settings_from`` names, once it kept its settings; None when none is named."""
    if not args.get("settings_from"):
        return None
    job = _job(q, args["settings_from"])
    if job["state"] != "finished" or not (q.folder / job["job"] / "settings.json").exists():
        raise ToolError(f"settings_from {job['job']}: a finished job whose result kept its settings is needed; it is "
                        f"{job['state']}" + ("" if job["state"] != "finished" else ", with no settings kept"))
    return job


def _start(ws: Workspace, args: dict, analysis, p: dict, cls: str, why: str, need, est, what: str, *, link, link_digest, arguments, snippet,
           more: dict | None = None, said=()):
    """Queue a planned job behind the cost gate, or say what it would cost (``estimate_only``): the answer of ``run``, ``sweep``,
    ``optimize`` and ``judge_pmd``, ``more`` what a tool adds to it and ``said`` its lines."""
    from linkelf.mcp_server.jobs import MEMORY_GB, JobError

    q = _queue(ws)
    gate = q.settings.cost_gate_minutes
    if cls == "light" and need.gb is not None and need.gb > MEMORY_GB["light"]:
        cls, why = "heavy", f"estimated to hold {need.gb:.3g} GB, more than a light job's {MEMORY_GB['light']:g} GB"
    memory = q.memory_report(cls, need)
    slow = est.seconds is None or est.seconds > gate * 60.0
    over = slow or memory["short"]
    held = _memory_line(cls, why, memory)
    base = {"analysis": p["analysis"], "engine": p["engine"], "function": p["function"], "link": link, "memory_class": cls, "memory_why": why,
            "memory_gb": MEMORY_GB[cls], "estimate": est.as_json(),
            "memory": memory,
            "cost_gate_minutes": gate, "needs_accept_cost": over, **(more or {})}
    if args.get("estimate_only"):
        out = {"job": None, "state": "not started", **base, "ahead": 0}
        return out, _text_lines(f"not started: {what}", *said, _est_line(est), held,
                                (f"it would {'be refused' if not memory['fits'] else 'ask for accept_cost=true'}: {memory['problem']}"
                                 if memory["problem"] else ""),
                                "above the server's cost gate: start it with accept_cost=true once the user agrees" if slow else "")
    try:
        rec = q.submit(analysis, arguments=arguments, memory_class=cls, estimate=est, accept_cost=bool(args.get("accept_cost")),
                       engine=p["engine"], link=link, link_digest=link_digest, plan=p, memory_why=why, need=need, extra={"snippet": snippet()})
    except JobError as e:
        raise ToolError(str(e)) from None
    ahead = q.status(rec["job"])["ahead"]
    out = {"job": rec["job"], "state": rec["state"], **base, "ahead": ahead}
    return out, _text_lines(f"{rec['job']}: {what}, queued" + (f" behind {ahead} job(s)" if ahead else ""), *said, _est_line(est), held,
                            f"warning: {memory['problem']}" if memory["problem"] else "",
                            "job_status with wait_s waits for it; get_result gives its figures when it has finished. It lives as long as this "
                            "server: ending the session stops it.")


def _sweep(ws: Workspace, args: dict):
    from linkelf.mcp_server import sweeps as S
    from linkelf.mcp_server.store import digest

    q = _queue(ws)
    entry = _entry(ws, args["link"])
    analysis, engine = args["analysis"], args.get("engine", "statistical")
    settings_job = _settings_job(q, args)
    given = {k: args.get(k) for k in ("n_symbols", "seed", "pattern", "f_hz", "settings_from", "rin_test", "check")}
    vary, name = args["vary"], args.get("name") or ""
    points = S.point_links(ws, entry, vary, name, list(args["values"]))
    ps = S.plans(ws, points, vary, name, analysis, engine, given, settings_job)
    (cls, why), need = S.memory(ps), S.need(q, ps)
    est = S.estimate(q, points, ps)
    swept = name or "channel"
    p = {"analysis": "sweep", "engine": engine, "kind": ps[0]["kind"], "function": ps[0]["function"], "link": args["link"], "arguments": {},
         "vary": vary, "swept": swept, "points": ps, "built": [pt["warnings"] for pt in points], "settings_from": ps[0]["settings_from"],
         "profile_id": L.profile_id_of(entry["record"]["profile"])}
    links = [{"value": pt["value"], "link": pt["link"], "warnings": pt["warnings"]} for pt in points]
    said = list(dict.fromkeys(f"warning: {w}" for pt in points for w in pt["warnings"]))
    return _start(ws, args, S.SWEEP, p, cls, why, need, est, f"{analysis} in the {engine.replace('_', '-')} engine at {len(points)} values of {swept}",
                  link=args["link"], link_digest=digest(entry["record"]), arguments={**given, "vary": vary, "name": name,
                                                                                     "values": list(args["values"])},
                  snippet=lambda: S.snippet(ws, points, ps, vary, name), more={"points": links}, said=said)


def _optimize(ws: Workspace, args: dict):
    from linkelf.mcp_server import analyses as A
    from linkelf.mcp_server import searches as O
    from linkelf.mcp_server.store import digest

    q = _queue(ws)
    entry = _entry(ws, args["link"])
    record = entry["record"]
    link = L.rebuild(ws, record)
    p = O.plan(ws, entry, link, args)
    if p["kind"] == "blocks":
        refusal = A.engine_refusal(ws, record, link, p["engine"])
        if refusal:
            raise ToolError(refusal)
    (cls, why), need = O.memory(p), O.need(q, p)
    est = O.estimate(q, p, record)
    arguments = {k: v for k, v in args.items() if k not in ("link", "accept_cost", "estimate_only")}
    return _start(ws, args, O.OPTIMIZE, p, cls, why, need, est, f"a {p['arguments']['method']} search of {p['candidates']:,} candidates in the "
                  f"{p['engine'].replace('_', '-')} engine on {args['link']}", link=args["link"], link_digest=digest(record), arguments=arguments,
                  snippet=lambda: O.snippet(ws, p, record, q.settings.processes), more={"candidates": p["candidates"]})


def _judge_pmd(ws: Workspace, args: dict):
    from linkelf.mcp_server import judging as J

    q = _queue(ws)
    p = J.plan(ws, args)
    (cls, why), need = J.memory(p), J.need(q, p)
    est = J.estimate(q, ws, p)
    lacking = [f"not run, for want of {', '.join(x['lacks'])}: {x['test']} ({len(x['rows'])} rows)" for x in p["lacking"]]
    arguments = {k: v for k, v in args.items() if k not in ("accept_cost", "estimate_only")}
    return _start(ws, args, J.JUDGE, p, cls, why, need, est, f"{p['pmd']}: {', '.join(dict.fromkeys(x['test'] for x in p['ready']))}", link=p["link"],
                  link_digest=None, arguments=arguments, snippet=lambda: J.snippet(ws, p, q.settings.processes),
                  more={"pmd": p["pmd"], "ready": p["ready"], "lacking": p["lacking"]}, said=lacking)


def _memory_line(cls: str, why: str, memory: dict) -> str:
    """The memory of a run asked for, in one line: its estimate and basis, its class's limit, and what the machine has free."""
    gb, free = memory["estimate_gb"], memory["free_gb"]
    return (f"memory: {'no estimate' if gb is None else f'some {gb:.2g} GB estimated'} ({memory['basis']}); a {cls} job, held to "
            f"{memory['limit_gb']:g} GB ({why})" + ("" if free is None else f"; {free:.3g} GB free on this machine"))


def _est_line(est) -> str:
    if est.seconds is None:
        return f"estimate: none ({est.basis})"
    return f"estimate: {est.seconds / 60.0:.1f} min ({est.basis})"


def _status_view(st: dict) -> dict:
    est = (st.get("estimate") or {}).get("seconds")
    return {"job": st["job"], "state": st["state"], "phase": st["phase"], "analysis": st.get("plan", {}).get("analysis", st["analysis"]),
            "engine": st.get("engine"), "link": st.get("link"), "memory_class": st["memory_class"], "estimate_s": est,
            "elapsed_s": st["elapsed_s"], "ahead": st["ahead"], "queued_at": st["queued_at"], "started_at": st["started_at"],
            "ended_at": st["ended_at"], "error": st.get("error") or "", "note": st.get("note", ""),
            "peak_memory_gb": st.get("peak_memory_gb"),
            "result": f"linkelf://job/{st['job']}/result" if st["state"] == "finished" and st.get("result") else None}


def _job_status(ws: Workspace, args: dict):
    import time

    q = _queue(ws)
    _job(q, args["job"])
    until = time.monotonic() + min(float(args.get("wait_s") or 0.0), WAIT_MAX_S)
    st = q.status(args["job"])
    while st["state"] in ("queued", "running") and time.monotonic() < until:
        time.sleep(min(0.25, max(until - time.monotonic(), 0.0)))
        st = q.status(args["job"])
    out = _status_view(st)
    built = _built(q, args["job"]) if out["state"] == "finished" else None
    if built is not None:
        out["link"] = built["link"]
    est, el = out["estimate_s"], out["elapsed_s"]
    when = "" if el is None else (f", {el / 60.0:.1f} of {est / 60.0:.1f} min estimated" if est else f", {el / 60.0:.1f} min")
    text = _text_lines(f"{out['job']}: {out['state']}" + (f" ({out['phase']})" if out["state"] == "running" else "") + when,
                       f"{out['ahead']} job(s) ahead of it" if out["state"] == "queued" else "",
                       f"memory: {out['peak_memory_gb']:.2g} GB at most so far, of a {out['memory_class']} job's {st['memory_gb']:g} GB"
                       if out["state"] == "running" and out["peak_memory_gb"] else "",
                       f"error: {out['error']}" if out["state"] in ("failed", "cancelled") else "",
                       (f"the link it built: {out['link']}" if built is not None else "get_result gives its figures")
                       if out["state"] == "finished" else "")
    return out, text


def _cancel_job(ws: Workspace, args: dict):
    from linkelf.mcp_server.jobs import JobError

    q = _queue(ws)
    try:
        out = q.cancel(args["job"])
    except JobError as e:
        raise ToolError(str(e)) from None
    return out, f"{out['job']}: cancelled (it was {out['was']}); stopped: {out['stopped']}"


def _finished(q, job: str) -> dict:
    from linkelf.mcp_server import results

    rec = _job(q, job)
    if rec["state"] != "finished":
        why = {"queued": "it is queued: job_status says how many jobs are ahead of it",
               "running": "it is still running: job_status gives its time against its estimate"}.get(
            rec["state"], f"it {rec['state']}: {rec.get('error') or 'no reason kept'}")
        raise ToolError(f"{job} has no result: {why}")
    built = _built(q, job)
    if built is not None:
        raise ToolError(f"{job} built a link and has no figures: the link is {built['link']}")
    try:
        return results.read(q.folder / job)
    except FileNotFoundError:
        raise ToolError(f"{job} finished and kept no result (its log is worker.log in its folder)") from None


def _get_result(ws: Workspace, args: dict):
    summary = _finished(_queue(ws), args["job"])
    out = {k: v for k, v in summary.items() if k not in ("text", "format", "written_at")}
    return out, summary["text"]


def _figures_of(summary: dict) -> dict:
    return {f["name"]: f for f in [*summary["lead"], *summary["second"]]}


def _link_changes(ws: Workspace, a: str, b: str) -> list[str]:
    """What differs between two kept links: their profile, how they were made, blocks added or removed, and each block's settings."""
    if a == b:
        return []
    from linkelf.blocks.spec import encode

    ra, rb = _entry(ws, a)["record"], _entry(ws, b)["record"]
    la, lb = L.rebuild(ws, ra), L.rebuild(ws, rb)
    out = []
    pa, pb = ra["profile"], rb["profile"]
    if L.profile_id_of(pa) != L.profile_id_of(pb):
        out.append(f"profile: {L.profile_id_of(pa)} -> {L.profile_id_of(pb)}")
    elif pa is not None and pa["family"] == "design":
        va, vb = pa.get("values") or {}, pb.get("values") or {}
        out += [f"design value {k}: {va.get(k)!r} -> {vb.get(k)!r}" for k in sorted(set(va) | set(vb)) if va.get(k) != vb.get(k)]
    elif pa != pb:
        out.append("profile: another config sheet, or its values from another source (values_from)")
    ba, bb = {k: v for k, v in ra["base"].items() if k != "blocks"}, {k: v for k, v in rb["base"].items() if k != "blocks"}
    out += [f"made with {k}: {ba.get(k)!r} -> {bb.get(k)!r}" for k in sorted(set(ba) | set(bb)) if ba.get(k) != bb.get(k)]
    out += [f"block {n} added ({type(lb.blocks[n]).__name__})" for n in lb.blocks if n not in la.blocks]
    out += [f"block {n} removed" for n in la.blocks if n not in lb.blocks]
    for n in la.blocks:
        if n not in lb.blocks:
            continue
        if type(la.blocks[n]) is not type(lb.blocks[n]):
            out.append(f"block {n}: {type(la.blocks[n]).__name__} -> {type(lb.blocks[n]).__name__}")
            continue
        sa, sb = la.blocks[n].settings(), lb.blocks[n].settings()
        moved = [f"{n}.{k}: {plain(sa.get(k))!r} -> {plain(sb.get(k))!r}" for k in sorted(set(sa) | set(sb))
                 if _json_key(plain(sa.get(k))) != _json_key(plain(sb.get(k)))]
        out += moved
        if not moved and _json_key(encode(la.blocks[n])) != _json_key(encode(lb.blocks[n])):
            out.append(f"block {n}: its fields differ beyond its knobs (describe_link shows each)")
    return out


def _compare_results(ws: Workspace, args: dict):
    q = _queue(ws)
    jobs = list(dict.fromkeys(args["jobs"]))
    if len(jobs) < 2:
        raise ToolError("compare_results takes two or more different jobs")
    sums = [_finished(q, j) for j in jobs]
    for s in sums:
        if s["analysis"] in ("sweep", "judge_pmd"):
            raise ToolError(f"{s['job']} is " + ("a sweep: its own result sets its points side by side" if s["analysis"] == "sweep" else
                                                 "a compliance report: its own result gives its rows")
                            + "; compare_results takes the jobs of run and optimize")
    figs = [_figures_of(s) for s in sums]
    names = list(dict.fromkeys(n for f in figs for n in f))
    rows = [{"name": n, "unit": next(f[n]["unit"] for f in figs if n in f), "what": next(f[n]["what"] for f in figs if n in f),
             "values": [f[n]["value"] if n in f else None for f in figs]} for n in names]
    terms = list(dict.fromkeys(t for s in sums for t in s["budget_v_rms"]))
    budget = [{"term": t, "values": [s["budget_v_rms"].get(t) for s in sums]} for t in terms]
    keys = list(dict.fromkeys(k for s in sums for k in s["settings"]))
    settings = [{"setting": k, "values": [s["settings"].get(k) for s in sums]} for k in keys
                if len({_json_key(s["settings"].get(k)) for s in sums}) > 1]
    at = [s["found"]["link"] if "found" in s else s["provenance"]["link"] for s in sums]         # a search's figures are its found link's
    links = [{"job": s["job"], "link": h, "against": jobs[0], "changes": _link_changes(ws, at[0], h)} for s, h in zip(sums[1:], at[1:])]
    out = {"jobs": jobs, "analyses": [f"{s['analysis']}/{s['engine']}" for s in sums], "figures": rows, "budget_v_rms": budget,
           "ctle": [s.get("ctle") for s in sums], "verdicts": [s.get("verdict") for s in sums], "run_settings": settings,
           "links": links, "warnings": {s["job"]: s["warnings"] for s in sums}}
    lines = [f"{len(jobs)} results side by side ({', '.join(out['analyses'])}), all simulated:"]
    for r in rows:
        if all(not isinstance(v, (list, dict)) for v in r["values"]):
            lines.append(f"- {r['name']}: " + " | ".join("-" if v is None else (f"{v:.4g}" if isinstance(v, float) else str(v))
                                                         for v in r["values"]))
    for ln in links:
        lines.append(f"{ln['job']} against {ln['against']}: " + ("the same link" if not ln["changes"] else "; ".join(ln["changes"][:12])))
    return out, _text_lines(*lines)


def _json_key(v) -> str:
    import json

    return json.dumps(v, sort_keys=True)


def _plot(ws: Workspace, args: dict):
    from linkelf.mcp_server.plots import VIZ_MISSING

    q = _queue(ws)
    job, kind = args["job"], args["kind"]
    summary = _finished(q, job)
    if kind not in summary["plots"]:
        if not summary["plots"] and any(VIZ_MISSING in n for n in summary.get("notes_on_data", [])):
            raise ToolError(f"{job} has no plots: {VIZ_MISSING}; then run it again")
        raise ToolError(f"{job} has no {kind} plot: it has {summary['plots'] or 'none'} (a plot is drawn where its run gives the data)")
    path = q.folder / job / "plots" / f"{kind}.png"
    data = path.read_bytes()
    out = {"job": job, "kind": kind, "uri": f"linkelf://job/{job}/plot/{kind}", "kinds": list(summary["plots"]), "bytes": len(data)}
    return out, f"{kind} of {job} ({summary['analysis']} in the {summary['engine'].replace('_', '-')} engine, simulated)", ((data, "image/png"),)


# ------------------------------------------------------------------ the table

_OP_SCHEMA = {"oneOf": [
    _obj({"op": {"const": "set"}, "settings": {"type": "object", "description": "{'<block>.<knob>': value}: knobs as describe_link "
                                               "lists them; values in plain JSON."}}, ["op", "settings"], "Change knobs."),
    _obj({"op": {"const": "bypass"}, "block": {"type": "string"}, "on": {"type": "boolean", "description": "True (default) bypasses "
                                                                       "the block, False restores it."}},
         ["op", "block"], "Make a block a through (recorded as an edit: no compliance claim after)."),
    _obj({"op": {"const": "insert"}, "block": _BLOCK_SPEC, "after": {"type": "string"}, "before": {"type": "string"},
          "path": {"type": "string", "description": "'through' (default), an aggressor's name or a fed input's."}},
         ["op", "block"], "Insert a block next to a named one (after or before)."),
    _obj({"op": {"const": "remove"}, "block": {"type": "string"}}, ["op", "block"], "Remove a block."),
    _obj({"op": {"const": "replace"}, "block": {"type": "string"}, "with": _BLOCK_SPEC}, ["op", "block", "with"],
         "Put another block in a block's place."),
    _obj({"op": {"const": "circuit"}, "block": {"type": "string"}, "topology": _TOPOLOGY, **_CIRCUIT_VALUES}, ["op", "block"],
         "Give a block at its system level a circuit of the type named, sized from its response and its loading."),
    _obj({"op": {"const": "swap_channel"}, "channel": _CHANNEL}, ["op", "channel"],
         "Make the link again on another channel (a standard's reference link, or a design that takes one), then its earlier edits."),
    _obj({"op": {"const": "swap_profile"}, "profile": _PROFILE_ID, "sheet": _s("A sheet profile's config sheet."),
          "values_from": {"type": "string", "enum": ["sheet", "table"]},
          "design_values": {"type": "object", "description": "A design's values to change, by name; a value ending _sparams, a "
                            "piece as Touchstone files (as create_link's)."}},
         ["op", "profile"], "Make the link again with another profile (or the design with other values), then its earlier edits."),
]}

_CHECK = _obj({"runs": {"type": "boolean"}, "path": {"type": "string"}, "mode": {"type": "string"}, "problems": _STRS}, ["runs", "problems"])
_LINK_OR_NONE = {"type": ["string", "null"], "pattern": "^link-[0-9a-f]{24}$", "description": "The link's handle; null while a job builds "
                 "it (job names it, and job_status then gives the handle)."}
_BUILD_JOB = {"type": ["string", "null"], "pattern": "^job-[0-9a-f]{16}$", "description": "The job that builds the link, where building it "
              "solves a circuit for minutes; null otherwise."}
_ACCEPT_BUILD = {"type": "boolean", "description": "Start a build that takes minutes even when its estimate is above the server's threshold; "
                 "only once the user has agreed."}
_KEPT = {"link": _LINK_OR_NONE, "job": _BUILD_JOB, "from": {"type": "string", "enum": ["reference", "profile", "blocks"]}, "profile": {"type": ["string", "null"]},
         "through": _STRS, "aggressors": _STRS, "feeds": _STRS, "blocks": {"type": "integer"}, "edits": _STRS, "claim": _CLAIM,
         "claim_reasons": _STRS, "warnings": _STRS}
_KEPT_REQUIRED = list(_KEPT)
_JOB_ID = _s("A job's id, job-<16 hex digits>, from run.", pattern="^job-[0-9a-f]{16}$")
_ESTIMATE = _obj({"seconds": _NUM_OR_NULL, "minutes": _NUM_OR_NULL, "basis": {"type": "string"}, "key": {"type": "string"},
                  "units": {"type": "number"}, "unit": {"type": "string"}}, ["seconds", "minutes", "basis", "key", "units", "unit"],
                 "How long the run is expected to take (null: no basis), and what that is based on.")
_MEMORY = _obj({"estimate_gb": _NUM_OR_NULL, "basis": {"type": "string"}, "limit_gb": {"type": "number"}, "budget_gb": {"type": "number"},
                "free_gb": _NUM_OR_NULL, "fits": {"type": "boolean"}, "short": {"type": "boolean"}, "problem": {"type": "string"},
                "advice": {"type": "string"}},
               ["estimate_gb", "basis", "limit_gb", "budget_gb", "free_gb", "fits", "short", "problem", "advice"],
               "What the run is expected to hold, GB (null: no basis), its class's limit, past which it is stopped, the server's budget and "
               "the machine's free memory; fits false: refused; short true: more than the machine has free, started only with accept_cost; "
               "problem says it in words and advice what to change.")
_FIGURE = _obj({"name": {"type": "string"}, "value": _ANY, "unit": {"type": "string"}, "what": {"type": "string"},
                "limits": _arr(_obj({"bound": {"type": "string", "enum": ["max", "min"]}, "limit": {"type": "number"},
                                     "met": {"type": ["boolean", "null"]}}, ["bound", "limit", "met"]),
                               "The rows of the interface's table that limit it, each with whether it is met (null: no verdict).")},
               ["name", "value", "unit", "what"])

#: what the four tools that start a job take beside their own arguments
_COST = {"accept_cost": {"type": "boolean", "description": "Start it even when its estimate is above the server's threshold or unknown, "
                         "or the machine is short of memory for it; only once the user has agreed."},
         "estimate_only": {"type": "boolean", "description": "Give the time, the memory and what would refuse it, start nothing."}}
#: what they answer
_STARTED = {"job": {"type": ["string", "null"]}, "state": {"type": "string"}, "analysis": {"type": "string"},
            "engine": {"type": "string"}, "function": {"type": "string"}, "link": _LINK,
            "memory_class": {"type": "string", "enum": ["light", "heavy"]}, "memory_why": {"type": "string"},
            "memory_gb": {"type": "number"}, "memory": _MEMORY, "estimate": _ESTIMATE, "cost_gate_minutes": {"type": "number"},
            "needs_accept_cost": {"type": "boolean"}, "ahead": {"type": "integer"}}
_ROWS = _obj({"test": {"type": "string"}, "rows": _STRS, "lacks": _STRS}, ["test", "rows"])
_N_SYMBOLS = {"type": "integer", "minimum": 1000}
_FIBER_NUMBER = {"type": ["number", "null"]}
_ELEMENT = _obj({"kind": {"type": "string", "enum": ["fiber", "connection", "splice", "reflectance"]}, "length_m": _FIBER_NUMBER,
                 "attenuation_db_per_km": _FIBER_NUMBER, "zero_dispersion_wavelength_nm": _FIBER_NUMBER,
                 "zero_dispersion_slope_ps_per_nm2_km": _FIBER_NUMBER, "loss_db": _FIBER_NUMBER, "reflectance_db": _FIBER_NUMBER,
                 "name": {"type": "string"}}, ["kind"], "A fiber (length_m, its attenuation and dispersion where known), a connection or splice "
                "(loss_db, reflectance_db) or a reflectance (reflectance_db).")
_RATE = _obj({"baud_hz": {"type": "number", "exclusiveMinimum": 0}, "offset_ppm": {"type": "number"}}, ["baud_hz"],
             "A signaling rate: the nominal rate in baud and its offset in ppm.")
_TERMINATION = _obj({k: {"type": "number"} for k in ("z_p_ohm", "z_n_ohm", "z_s_ohm", "measured_pct")}, [],
                    "A declared termination: each side's resistance, or the mismatch in percent.")
_SUBJECT = _obj({"transmitter": _s("The transmitter under test, a link handle: a design's transmitter (options {'part': 'transmitter'}) or a link of "
                                   "blocks that ends at its test point.", pattern="^link-[0-9a-f]{24}$"),
                 "channel": _s("The channel or cable assembly under test, a channel handle: its through file.", pattern="^chan-[0-9a-f]{24}$"),
                 "sheet": _s("The clause's reference link on its config sheet and the channel to judge (create_link from='reference'): the "
                             "clause's COM row, a search of every setting the sheet permits.", pattern="^link-[0-9a-f]{24}$"),
                 "transmitter_reflection": _s("A Touchstone file: the transmitter's reflection at its test point (its ERL)."),
                 "receiver_reflection": _s("A Touchstone file: the receiver's reflection at its test point."),
                 "fixture": _s("A Touchstone file: the test fixture's S-parameters."),
                 "transmitter_rate": _RATE, "receiver_rate": _RATE, "transmitter_termination": _TERMINATION, "receiver_termination": _TERMINATION,
                 "transmitter_reflectance_db": {"type": "number"}, "receiver_reflectance_db": {"type": "number"},
                 "transmitter_smsr_db": {"type": "number", "description": "The transmitter's declared side-mode suppression ratio."},
                 "common_mode": _obj({k: {"type": "number"} for k in ("dc_v", "vcm_lf_pp_v", "vcm_fb_pp_v", "rx_dc_v")}, [],
                                     "Declared common-mode voltages."),
                 "optical_channel": _obj({"elements": {"type": "array", "items": _ELEMENT, "minItems": 1},
                                          "wavelength_nm": {"type": "number"}, "dgd_max_ps": {"type": "number"}}, ["elements"],
                                         "The fiber optic cabling, its elements in order from the transmitter.")},
                [], "What is under test: give what you have. A test whose input is missing is not run, and is named with what it lacks.")

TOOLS = (
    ToolSpec("list_profiles", "List profiles",
             "List LinkElf's profiles, one line each: the standards it judges (sheet: a standard's channel and reference receiver, from a config "
             "sheet or the clause's table; pmd: a PMD's requirements, which judge_pmd reports; and the tests of the optical and electrical "
             "PMDs: tdecq, stressed_rx, ...) and its reference designs (design). A profile's id is <family>/<name>. Start here; describe_profile gives one's values.",
             _obj({"family": _s("Only this family.", enum=sorted(L.FAMILIES))}),
             _obj({"profiles": _arr(_PROFILE_LINE), "families": _arr(_obj({"family": {"type": "string"}, "title": {"type": "string"},
                                                                         "count": {"type": "integer"}}, ["family", "title", "count"]))},
                  ["profiles", "families"]),
             True, _list_profiles),
    ToolSpec("describe_profile", "Describe a profile",
             "A profile's values with their units, its limits, and where each comes from (a clause and table, a datasheet, the design's "
             "own choice), cited, never quoted. A sheet profile's values come from a config sheet: give sheet= (an .xlsx inside a "
             "folder the server may read) for them; without one, the clause's parameter table where the package holds it. A design "
             "lists the figures it is judged by; a pmd its requirements, each with the test that judges it and what the test reads. A long "
             "profile is given without its sources: parameters=[names] gives those named whole.",
             _obj({"profile": _PROFILE_ID, "sheet": _s("sheet profiles: the config sheet's path (absolute, inside an allowed folder)."),
                   "values_from": {"type": "string", "enum": ["sheet", "table"], "description": "sheet profiles with a sheet: the "
                                   "sheet's values (default) or the clause's table with the sheet supplying the rest."},
                   "parameters": {"type": "array", "items": {"type": "string"}, "description": "Only these parameters."}},
                  ["profile"]),
             _obj({**_PROFILE_LINE["properties"], "notes": _STRS, "parameters": _arr(_PARAMETER),
                   "limits": _arr(_obj({"name": {"type": "string"}, "low": _ANY, "high": _ANY}, ["name", "low", "high"])),
                   "procedures": _STRS, "table": {"type": ["object", "null"]}, "needs_sheet": {"type": "boolean"},
                   "config_templates": _STRS, "judged_by": _STRS, "resource": {"type": "string"}},
                  [*_PROFILE_LINE["required"], "notes", "parameters", "limits", "procedures", "table", "needs_sheet",
                   "config_templates", "judged_by", "resource"]),
             True, _describe_profile),
    ToolSpec("list_block_types", "List block types",
             "Every block type a link can hold, one line each, with its views and the signal it takes and gives (V, A or an optical "
             "field). describe_block_type gives one's knobs and fields; the resource linkelf://block/<type> its manual page.",
             _obj({}),
             _obj({"block_types": _arr(_obj({"type": {"type": "string"}, "summary": {"type": "string"}, "module": {"type": "string"},
                                             "views": _STRS, "input_domain": {"type": ["string", "null"]},
                                             "output_domain": {"type": "string"}, "resource": {"type": "string"}},
                                            ["type", "summary", "module", "views", "input_domain", "output_domain", "resource"]))},
                  ["block_types"]),
             True, _list_block_types),
    ToolSpec("describe_block_type", "Describe a block type",
             "A block type's knobs (what a setting may change), its fields with their units, defaults, ranges and meaning as its manual "
             "page gives them, its views, and the signals it takes and gives; and, for a block that can run as a circuit, the circuit types it "
             "takes, when to choose each and what each needs. A block in a link is described by describe_link.",
             _obj({"type": _s("A block type, from list_block_types.")}, ["type"]),
             _obj({"type": {"type": "string"}, "summary": {"type": "string"}, "module": {"type": "string"}, "views": _STRS,
                   "input_domain": {"type": ["string", "null"]}, "output_domain": {"type": "string"}, "resource": {"type": "string"},
                   "doc": {"type": "string"}, "input_kinds": _STRS, "output_kind": {"type": "string"},
                   "side_inputs": {"type": "object"}, "observables": _STRS, "curve_slot": {"type": "boolean"},
                   "noise_dependent": {"type": "boolean"},
                   "knobs": _arr(_obj({"name": {"type": "string"}, "kind": {"type": "string"}, "unit": {"type": "string"}},
                                      ["name", "kind", "unit"])),
                   "fields": _arr(_obj({"field": {"type": "string"}, "unit": {"type": "string"}, "default": {"type": "string"},
                                        "range": {"type": "string"}, "meaning": {"type": "string"}},
                                       ["field", "unit", "default", "range", "meaning"])),
                   "circuits": {"type": ["object", "null"], "description": "The circuits the block can run as, null where it takes none: the rule "
                                "for choosing one, what the block must hold, the loading and response values, the shipped device tables, each "
                                "topology with when to choose it and its device values, and an example block as create_link takes it."},
                   "page": {"type": "string"}, "stages": {"type": "string"}},
                  ["type", "summary", "module", "views", "input_domain", "output_domain", "resource", "doc", "input_kinds",
                   "output_kind", "side_inputs", "observables", "curve_slot", "noise_dependent", "knobs", "fields", "circuits", "page", "stages"]),
             True, _describe_block_type),
    ToolSpec("load_channel", "Load a channel",
             "Read a channel's Touchstone files from a folder the server may read (started with --allow) and keep them as a channel "
             "handle (chan-...): the through file, and the far-end (fext) and near-end (next) crosstalk files. Gives each file's ports, "
             "frequency range and, with nyquist_ghz, its loss there (a .s4p's differential transmission); with ild_band_ghz, the "
             "through's insertion loss deviation from the fitted loss of IEEE 802.3 Annex 93A.3 over that band. Nothing is copied. "
             "Paths are absolute; one outside the allowed folders, or a link out of them, is refused.",
             _obj({"thru": _s("The through channel's file (.s4p)."), "fext": _arr({"type": "string"}, "Far-end crosstalk files."),
                   "next": _arr({"type": "string"}, "Near-end crosstalk files."),
                   "nyquist_ghz": {"type": "number", "exclusiveMinimum": 0, "description": "Where to read each file's loss: half "
                                   "the signaling rate (26.5625 for 53.125 GBd)."},
                   "ild_band_ghz": {"type": "array", "items": {"type": "number"}, "minItems": 2, "maxItems": 2,
                                    "description": "[low, high]: the band of the fitted insertion loss (a clause names it)."}},
                  ["thru"]),
             _obj({"channel": _CHANNEL, "files": _arr(_obj({"role": {"type": "string", "enum": ["thru", "fext", "next"]},
                                                            "path": {"type": "string"}, "sha256": {"type": "string"},
                                                            "ports": {"type": "integer"}, "points": {"type": "integer"},
                                                            "f_min_ghz": {"type": "number"}, "f_max_ghz": {"type": "number"},
                                                            "z_ref_ohm": {"type": "number"}, "loss_at_nyquist_db": _NUM_OR_NULL,
                                                            "ild_at_nyquist_db": _NUM_OR_NULL, "ild_max_abs_db": _NUM_OR_NULL,
                                                            "note": {"type": "string"}},
                                                           ["role", "path", "sha256", "ports", "points", "f_min_ghz", "f_max_ghz",
                                                            "z_ref_ohm", "loss_at_nyquist_db", "note"])),
                   "nyquist_ghz": _NUM_OR_NULL, "fext": {"type": "integer"}, "next": {"type": "integer"}},
                  ["channel", "files", "nyquist_ghz", "fext", "next"]),
             False, _load_channel),
    ToolSpec("create_link", "Create a link",
             "Make a link and keep it as a handle (link-...), the same handle for the same link in any session. from='reference': a "
             "standard's reference receiver on a channel (profile sheet/..., its config sheet, a channel handle, package_case), the link "
             "a compliance claim is made on. from='profile': the link a design profile describes, built by build_link (profile design/..., design_values to "
             "change its values by name, options: its corner, part and variants). from='blocks': blocks in signal order on a timebase, each named by its type "
             "with its fields (no code), with a design profile or none. Says whether a run of it would be a compliance claim; "
             "check_link says whether each engine would run it. A design whose receive front end must be solved first (nrz-200g-mrm-cpo with "
             "rx_front_stale 'solve', say) is built as a job of several minutes: the answer then holds job and no link, and job_status "
             "gives the link's handle when it has finished.",
             _obj({"from": {"type": "string", "enum": ["reference", "profile", "blocks"]}, "profile": _PROFILE_ID,
                   "sheet": _s("from='reference': the sheet profile's config sheet (absolute path, inside an allowed folder)."),
                   "values_from": {"type": "string", "enum": ["sheet", "table"], "description": "from='reference': the sheet's values "
                                   "(default) or the clause's table, the sheet supplying the rest."},
                   "channel": _CHANNEL, "package_case": {"type": "integer", "minimum": 1, "description": "from='reference': the "
                                                          "sheet's package case, counted from 1 (default 1)."},
                   "design_values": {"type": "object", "description": "A design's values to change, by name (describe_profile lists "
                                     "them): {'fiber_length_m': 500}. A value ending _sparams gives a piece of the design's electrical "
                                     "chain its S-parameters from Touchstone files in place of its parametric model, cascaded in signal "
                                     "order inside the piece: a list of absolute paths inside an allowed folder, or of {path, port_order, "
                                     "s2p_as, f_max_hz, reverse}, each renormalized to the piece's reference; a file outside the "
                                     "allowed folders is refused: {'host_tx_board_sparams': ['/data/board.s4p']}."},
                   "options": _DESIGN_OPTIONS,
                   "timebase": _obj({"baud_gbd": {"type": "number", "exclusiveMinimum": 0}, "ui_s": {"type": "number",
                                                                                                    "exclusiveMinimum": 0},
                                     "samples_per_ui": {"type": "integer", "minimum": 1}}, ["samples_per_ui"],
                                    "from='blocks': the time grid, its rate or unit interval and its samples per UI."),
                   "blocks": _arr(_BLOCK_SPEC, "from='blocks': the through path's blocks in signal order."),
                   "accept_cost": _ACCEPT_BUILD},
                  ["from"]),
             _obj(_KEPT, _KEPT_REQUIRED),
             False, _create_link),
    ToolSpec("describe_link", "Describe a link",
             "A kept link: its blocks in order on each path (the through path, each crosstalk path, each side chain), their settings "
             "and stages, what is bypassed, its routes and adapters, its edits (what changed its structure) and the edits that made "
             "it, its profile, and whether a run of it is a compliance claim. blocks=[names] narrows it.",
             _obj({"link": _LINK, "blocks": _arr({"type": "string"}, "Only these blocks.")}, ["link"]),
             _obj({"link": _LINK, "from": {"type": "string"}, "profile": {"type": ["string", "null"]}, "base": {"type": "object"},
                   "through": _STRS, "aggressors": _arr(_obj({"name": {"type": "string"}, "kind": {"type": "string"},
                                                              "join_before": {"type": "string"}, "blocks": _STRS},
                                                             ["name", "kind", "join_before", "blocks"])),
                   "feeds": _arr(_obj({"input": {"type": "string"}, "blocks": _STRS}, ["input", "blocks"])),
                   "routes": _arr({"type": "object"}), "adapters": _arr({"type": "object"}), "edits": _STRS,
                   "history": _arr({"type": "object"}),
                   "blocks": _arr(_obj({"name": {"type": "string"}, "type": {"type": "string"}, "paths": _STRS,
                                        "bypass": {"type": "boolean"}, "settings": {"type": "object"},
                                        "stages": _arr(_obj({"kind": {"type": "string"}, "name": {"type": "string"}}, ["kind", "name"])),
                                        "input_domain": {"type": ["string", "null"]}, "output_domain": {"type": "string"},
                                        "circuit": {"type": ["object", "null"], "description": "The circuit it runs as, its topology and figures; null "
                                                    "at its system level."}},
                                       ["name", "type", "paths", "bypass", "settings", "stages", "input_domain", "output_domain", "circuit"])),
                   "claim": _CLAIM, "claim_reasons": _STRS, "files": _STRS},
                  ["link", "from", "profile", "base", "through", "aggressors", "feeds", "routes", "adapters", "edits", "history",
                   "blocks", "claim", "claim_reasons", "files"]),
             True, _describe_link),
    ToolSpec("edit_link", "Edit a link",
             "Apply typed edits to a kept link, in order, and keep the result as a new handle; the link given does not change. "
             "Edits: set (knobs, {'<block>.<knob>': value}), bypass (a block becomes a through, or is restored with on=false), insert "
             "(a block by its type and fields, after or before a named one), remove, replace, circuit (a block's circuit type, sized from its "
             "response and loading; compare_circuits first where the user named none), swap_channel (the link made again on "
             "another channel handle, then its earlier edits) and swap_profile (with another profile, or the design with other "
             "values). A bypass, insertion, removal or replacement is an edit of the link's structure: a standard's reference link "
             "edited so makes no compliance claim. A refusal names the edit and the package's reason.",
             _obj({"link": _LINK, "edits": {"type": "array", "minItems": 1, "items": _OP_SCHEMA},
                   "accept_cost": _ACCEPT_BUILD}, ["link", "edits"]),
             _obj({"link": _LINK_OR_NONE, "from_link": _LINK, "applied": _STRS, **{k: v for k, v in _KEPT.items() if k != "link"}},
                  ["link", "from_link", "applied", *[k for k in _KEPT_REQUIRED if k != "link"]]),
             False, _edit_link),
    ToolSpec("compare_circuits", "Compare a block's circuit types",
             "Size every circuit type a block can run as, on the same response, loading and device table, and give their figures (power, bandwidth, "
             "noise, circuit values) or the reason one is refused, side by side with when to choose each. It changes nothing and picks "
             "nothing. Use it when the user wants a circuit and has not named a type: show them the comparison, recommend one with the reason, "
             "and let them decide; where they told you to decide, pick by the goal they stated and report the type and the reason. Give a kept link "
             "and its block, or spec and timebase for a block not in a link yet.",
             _obj({"link": _LINK, "block": _s("The block's name in the link."), "spec": _BLOCK_SPEC,
                   "timebase": {"type": "object", "description": "With spec: {'baud_gbd': 53.125, 'samples_per_ui': 32}."},
                   "topologies": _arr({"type": "string"}, "Only these types; every one the block takes when left out."), **_CIRCUIT_VALUES,
                   "by_topology": {"type": "object", "description": "{type: values}: what one type takes otherwise, over the common values: "
                                   "{'summer.integrating': {'fields': {'summer_tau_ui': 0, 'summer_window_ui': 0.5}}}, "
                                   "{'interpolator.current_summing': {'response': {'swing_v': 0.15}}}."}}),
             _obj({"block": {"type": "string"}, "type": {"type": "string"}, "rule": {"type": "string"}, "next": {"type": "string"},
                   "candidates": _arr(_obj({"topology": {"type": "string"}, "name": {"type": "string"}, "choose": {"type": "string"},
                                            "fits": {"type": "boolean"}, "refusal": {"type": "string"}, "not_taken": _STRS,
                                            "figures": _arr(_obj({"name": {"type": "string"}, "value": _ANY, "unit": {"type": "string"}},
                                                                 ["name", "value", "unit"])),
                                            "note": {"type": "string", "description": "What its power is at, and what the package gives no figure of."}},
                                           ["topology", "name", "choose", "fits", "refusal", "not_taken", "figures", "note"]))},
                  ["block", "type", "candidates", "rule", "next"]),
             True, _compare_circuits),
    ToolSpec("check_link", "Check a link",
             "Whether a kept link can be configured with its profile and would run in each engine, read before any run: the "
             "statistical engine (on a standard's sheet, or by its walk through the pulse; it refuses a link with a curve that is not "
             "linear, which runs in the time domain) and the time-domain engine (in the mode its routes need), with every reason one "
             "would refuse. Says whether a run "
             "of it is a compliance claim (a standard's reference link, its structure as made) or a design. It runs nothing.",
             _obj({"link": _LINK, "engine": {"type": "string", "enum": ["statistical", "time_domain", "both"],
                                             "description": "Default both."}}, ["link"]),
             _obj({"link": _LINK, "profile": {"type": ["string", "null"]}, "claim": _CLAIM, "claim_reasons": _STRS,
                   "configure": _obj({"ok": {"type": "boolean"}, "problems": _STRS, "unused": _STRS}, ["ok", "problems", "unused"]),
                   "engines": _obj({"statistical": _CHECK, "time_domain": _CHECK}), "edits": _STRS, "warnings": _STRS},
                  ["link", "profile", "claim", "claim_reasons", "configure", "engines", "edits", "warnings"]),
             True, _check_link),
    ToolSpec("run", "Run an analysis",
             "Run one analysis of a kept link in one engine, as a job: it returns at once with the job's id, its estimate (with what "
             "the estimate is based on) and its memory class; job_status follows it and get_result gives its figures. COST: a run "
             "takes from seconds to tens of minutes; one estimated above the server's threshold (ten minutes by default), or with no "
             "estimate, is refused until called again with accept_cost=true, so give the user the estimate first (estimate_only=true "
             "gives it without starting anything). MEMORY: memory says what the run is expected to hold and from what, its class's limit and what "
             "the machine has free; a run estimated over the limit or the server's budget is refused with what to change, and one over the "
             "free memory asks for accept_cost=true. Heavy runs (a time-domain count of more than 8 million symbols, whose memory grows "
             "with its length; on nrz-200g-mrm-cpo every ber, sensitivity and jitter_transfer, and tdec above 64 samples per UI) run "
             "one at a time. Analyses: ber "
             "(statistical: the bit error ratio from the distribution at the slicer; time_domain: errors counted with their 99 % "
             "interval; n_symbols, seed, pattern; an optical design runs in time_domain only; nrz-32g-vcsel-npo-mmf and nrz-4g-micro-led-npo "
             "are judged by their run's own reading of the target, bit by bit, which gives their margin and sensitivity), sensitivity (the "
             "other optical designs, time_domain: receiver sensitivity in OMA and power margin, counted; on "
             "nrz-200g-mrm-cpo against its interface's limit), tdecq (a PAM4 pluggable's transmitter, time_domain; "
             "pam4-400g-cpx-dr-tfln's as an exploration figure), tdec (the NRZ micro-ring design's transmitter, "
             "time_domain: TDEC, OMA - TDEC, OMA, extinction ratio, transition time, overshoot and RIN_OMA, each against its "
             "interface's row; rin_test, seed), jitter_transfer and jitter_tolerance (the NRZ reference links; f_hz; jitter_transfer on "
             "nrz-200g-mrm-cpo too, f_hz needed). A reference "
             "design searches its receiver first unless settings_from names a finished job whose settings to take (run the other "
             "engine at the same settings that way); a link of blocks, or one a standard's config sheet configured, runs at the "
             "settings it holds (no search: optimize makes one). To run one thing at many values use sweep, not many runs. A link the engine "
             "refuses is refused before any job, with the engine's reasons. A job lives as long as this server: it stops when the session "
             "ends, so wait for it (job_status with wait_s) rather than leave it.",
             _obj({"link": _LINK, "analysis": {"type": "string", "enum": ["ber", "sensitivity", "tdecq", "tdec", "jitter_transfer",
                                                                          "jitter_tolerance"]},
                   "engine": {"type": "string", "enum": ["statistical", "time_domain"], "description": "Default statistical."},
                   "accept_cost": {"type": "boolean", "description": "Start it even when its estimate is above the server's threshold "
                                   "or unknown, or the machine is short of memory for it; only once the user has agreed."},
                   "estimate_only": {"type": "boolean", "description": "Give the time, the memory and what would refuse it, start nothing."},
                   "settings_from": _JOB_ID, "n_symbols": {"type": "integer", "minimum": 1000, "description": "time_domain ber: the "
                                                           "symbols counted (default 1,000,000; on the "
                                                           "exploration designs their own run's: 300,000 on pam4-400g-cpx-dr-tfln, 200,000 on "
                                                           "nrz-32g-vcsel-npo-mmf and nrz-4g-micro-led-npo)."},
                   "seed": {"type": "integer", "minimum": 0, "description": "time_domain ber, tdec: the seed (default the "
                            "function's)."},
                   "rin_test": {"type": "boolean", "description": "tdec: read RIN_OMA with the interface's test reflector at eight "
                                "phases, as its row is measured (default true, most of the run's time); false reads it with no "
                                "reflector, reported and not judged."},
                   "check": {"type": "boolean", "description": "ber on nrz-32g-vcsel-npo-mmf: count errors at the two powers that check its "
                             "reading (default true, most of the run's time); false leaves the reading unchecked and says so."},
                   "pattern": _s("time_domain ber on a link of blocks or a standard's link: the stimulus's pattern (default random; "
                                 "PRBS31, PRBS13Q, SSPRQ, ...)."),
                   "f_hz": {"type": "array", "items": {"type": "number", "exclusiveMinimum": 0}, "minItems": 1,
                            "description": "jitter_transfer, jitter_tolerance: the frequencies, Hz (default the function's)."}},
                  ["link", "analysis"]),
             _obj({"job": {"type": ["string", "null"]}, "state": {"type": "string"}, "analysis": {"type": "string"},
                   "engine": {"type": "string"}, "function": {"type": "string"}, "link": _LINK,
                   "memory_class": {"type": "string", "enum": ["light", "heavy"]}, "memory_why": {"type": "string"},
                   "memory_gb": {"type": "number"}, "memory": _MEMORY, "estimate": _ESTIMATE, "cost_gate_minutes": {"type": "number"},
                   "needs_accept_cost": {"type": "boolean"}, "ahead": {"type": "integer"}},
                  ["job", "state", "analysis", "engine", "function", "link", "memory_class", "memory_why", "memory_gb", "memory", "estimate",
                   "cost_gate_minutes", "needs_accept_cost", "ahead"]),
             False, _run, idempotent=False),
    ToolSpec("sweep", "Sweep one thing",
             "Run one analysis at each of several values of one thing, as one job: an equalizer's setting about its best, a loss sweep over "
             "channels, a sensitivity against fiber length, a bathtub over the sampling phase of a link with no clock recovery. vary='setting' takes a block's knob, name='<block>.<knob>' (on a reference design "
             "give settings_from too, a finished job of it: its own search would set the receiver again); 'design_value' a value of the "
             "design's profile by its name (its receiver is searched again at every value, unless settings_from holds it); 'option' an "
             "option of the design (corner, length_mm, ...); 'channel' channel handles. Each point's link is kept, with its earlier edits. "
             "(To run one point of a design's setting sweep again, sweep it: run with settings_from lays the job's settings over the link's.) get_result gives the table, a point's own warnings beside it, and plot kind='sweep' draws it. COST: "
             "the points run one at a time, so it costs their sum: give the user the estimate first (estimate_only=true); above the server's "
             "threshold it needs accept_cost=true. At most 64 settings, 20 of the others.",
             _obj({"link": _LINK, "vary": {"type": "string", "enum": ["setting", "design_value", "option", "channel"]},
                   "name": _s("What is varied: '<block>.<knob>', a design value's name or an option's; not for a channel."),
                   "values": {"type": "array", "minItems": 2, "description": "Its values, in the order to show them, in plain JSON."},
                   "analysis": {"type": "string", "enum": ["ber", "sensitivity", "tdecq", "tdec", "jitter_transfer", "jitter_tolerance"]},
                   "engine": {"type": "string", "enum": ["statistical", "time_domain"], "description": "Default statistical."},
                   "settings_from": _JOB_ID, "n_symbols": {**_N_SYMBOLS, "description": "As run's, for each point."},
                   "seed": {"type": "integer", "minimum": 0, "description": "As run's: one seed for every point."},
                   "rin_test": {"type": "boolean", "description": "As run's."}, "check": {"type": "boolean", "description": "As run's."},
                   "pattern": _s("As run's."),
                   "f_hz": {"type": "array", "items": {"type": "number", "exclusiveMinimum": 0}, "minItems": 1, "description": "As run's."},
                   **_COST}, ["link", "vary", "values", "analysis"]),
             _obj({**_STARTED, "points": _arr(_obj({"value": _ANY, "link": _LINK, "warnings": _STRS}, ["value", "link", "warnings"]), "Each value's kept link.")},
                  [*_STARTED, "points"]),
             False, _sweep, idempotent=False),
    ToolSpec("optimize", "Optimize a link's settings",
             "Search a link's settings for the engine's best figure, as a job, and keep the link at the settings found: the highest slicer "
             "margin at the target error ratio (statistical) or the fewest errors counted (time_domain). On a link of blocks give knobs, "
             "{'<block>.<knob>': [values, ...]}: their product is searched, the rest stays as the link holds it. On a link a standard's "
             "config sheet configured (statistical), leave knobs out to search every setting the sheet permits, or list some values of its "
             "axes; its equalizer taps are solved at every candidate. method='grid' runs every candidate, 'bayesian' a few (n_init, then "
             "n_iter), and its best is an estimate. Not for a reference design: run searches its receiver itself. The result's margin is no "
             "verdict against a clause (judge_pmd reports one). COST: a sheet's full search takes some minutes; give the user "
             "the estimate first (estimate_only=true).",
             _obj({"link": _LINK, "knobs": {"type": "object", "additionalProperties": {"type": "array", "minItems": 1},
                                            "description": "{'<block>.<knob>': [values, ...]}, in plain JSON; a sheet's axes by its own names (a "
                                            "refusal lists them)."},
                   "engine": {"type": "string", "enum": ["statistical", "time_domain"], "description": "Default statistical."},
                   "method": {"type": "string", "enum": ["grid", "bayesian"], "description": "Default grid."},
                   "n_init": {"type": "integer", "minimum": 1, "description": "bayesian: the candidates drawn first (default 8)."},
                   "n_iter": {"type": "integer", "minimum": 0, "description": "bayesian: those chosen after (default 24)."},
                   "seed": {"type": "integer", "minimum": 0, "description": "bayesian's draw, and a time-domain count's seed, the same for every "
                            "candidate."},
                   "n_symbols": {**_N_SYMBOLS, "description": "time_domain: the symbols counted at each candidate (default 100,000)."},
                   "pattern": _s("time_domain: the stimulus's pattern (default random)."), **_COST}, ["link"]),
             _obj({**_STARTED, "candidates": {"type": "integer"}}, [*_STARTED, "candidates"]),
             False, _optimize, idempotent=False),
    ToolSpec("judge_pmd", "Judge a PMD",
             "A PMD's compliance report on what is under test, as a job: each requirement of its clause that a test here judges, with its "
             "measured value, limit, margin and status, and the verdict by stated rules (pass only when every required row passes; "
             "incomplete while one is not run). Give what you have as subject: a transmitter (a link handle), a channel (a channel handle), "
             "the clause's reference link on its config sheet, Touchstone files of a reflection or fixture, declared values. The answer "
             "names the tests that will run (ready) and those that lack an input (lacking), before anything starts with "
             "estimate_only=true. describe_profile pmd/<name> gives the rows and what each test reads. Receiver tests under a calibrated "
             "stress are not run here, so a whole PMD stays incomplete: report the rows that were judged and those that were not. A clause "
             "whose requirement is COM keeps that row, from sheet, a long search.",
             _obj({"pmd": _s("The PMD, pmd/<name> from list_profiles family='pmd' (pmd/802.3ck-KR)."),
                   "pmd_class": _s("Its class, where it has classes (describe_profile gives them)."), "subject": _SUBJECT,
                   "tests": _arr({"type": "string"}, "Only these, by a test's name (run_tdecq) or a row's (tx.tdecq). Default every one with its "
                                 "input."),
                   "options": {"type": "object", "additionalProperties": {"type": "object"}, "description": "More keywords of a test, in plain "
                               "JSON: {'run_erl_check': {'renormalize': true}}; a refusal lists those it takes."}, **_COST},
                  ["pmd", "subject"]),
             _obj({**_STARTED, "link": {"type": ["string", "null"]}, "pmd": {"type": "string"}, "ready": _arr(_ROWS), "lacking": _arr(_ROWS)},
                  [*_STARTED, "pmd", "ready", "lacking"]),
             False, _judge_pmd, idempotent=False),
    ToolSpec("job_status", "A job's status",
             "Where a job is: queued (with the jobs ahead of it), running (its phase and its elapsed time against its estimate), "
             "finished (get_result gives its figures; a job that built a link gives its handle in link), failed (with the reason, as a server "
             "stopped while it ran) or cancelled. With wait_s it waits up to that long and answers as soon as the job ends: call it so, "
             "again and again until the job has ended, rather than poll or end your turn, since a job stops when the session ends. The "
             "engines report no progress inside a run: the phase, the time and the most memory held so far (peak_memory_gb) are what is known. A "
             "job that failed for its memory says in error what it held, its limit and what to change.",
             _obj({"job": _JOB_ID, "wait_s": {"type": "number", "minimum": 0, "maximum": WAIT_MAX_S, "description": "Wait up to this many seconds "
                                              "for the job to end (default 0: answer at once)."}}, ["job"]),
             _obj({"job": _JOB_ID, "state": {"type": "string", "enum": ["queued", "running", "finished", "failed", "cancelled"]},
                   "phase": {"type": "string"}, "analysis": {"type": "string"}, "engine": {"type": ["string", "null"]},
                   "link": {"type": ["string", "null"]}, "memory_class": {"type": "string"}, "estimate_s": _NUM_OR_NULL,
                   "elapsed_s": _NUM_OR_NULL, "ahead": {"type": "integer"}, "queued_at": {"type": ["string", "null"]},
                   "started_at": {"type": ["string", "null"]}, "ended_at": {"type": ["string", "null"]}, "error": {"type": "string"},
                   "note": {"type": "string"}, "peak_memory_gb": _NUM_OR_NULL, "result": {"type": ["string", "null"]}},
                  ["job", "state", "phase", "analysis", "engine", "link", "memory_class", "estimate_s", "elapsed_s", "ahead",
                   "queued_at", "started_at", "ended_at", "error", "note", "peak_memory_gb", "result"]),
             True, _job_status),
    ToolSpec("cancel_job", "Cancel a job",
             "Stop a job: a queued one never starts; a running one's worker process and every process it started are stopped, and "
             "the tool says so. Its work is lost; a job that has ended cannot be cancelled.",
             _obj({"job": _JOB_ID}, ["job"]),
             _obj({"job": _JOB_ID, "was": {"type": "string"}, "state": {"type": "string"}, "stopped": {"type": "string"}},
                  ["job", "was", "state", "stopped"]),
             False, _cancel_job, idempotent=False, destructive=True),
    ToolSpec("get_result", "Get a result",
             "A finished job's result in the terms its field reads, every figure simulated: a link's bit error ratio against its "
             "target; an optical link's received OMA, receiver sensitivity and power margin beside it (TDECQ is the transmitter's "
             "run), the slicer margin second; a lane judged by its own reading of the target, its margin, sensitivity and energy a bit, its "
             "counts second; a design for exploration, how far to trust it (notes: give them to the user); a time-domain count's errors, bits and 99 % interval; the CTLE by its "
             "peaking with its g_DC beside it. With them every warning of the run, verbatim (give them to the user), the noise budget, "
             "the settings the run took, the provenance (the package's version, the link's handle and digest, the seeds, the engine's "
             "options) and a short Python snippet that reruns it without the server. A sweep gives a row per value (points); optimize the "
             "settings and the link it found (found); judge_pmd the clause's rows (report), the whole report as resources. Arrays are resources "
             "(linkelf://job/<job>/data/<name>), plots come from plot.",
             _obj({"job": _JOB_ID}, ["job"]),
             _obj({"job": _JOB_ID, "analysis": {"type": "string"}, "engine": {"type": "string"}, "state": {"const": "finished"},
                   "simulated": {"const": True}, "lead": _arr(_FIGURE), "second": _arr(_FIGURE), "verdict": {"type": ["string", "null"]},
                   "target": _ANY, "ctle": {"type": ["object", "null"]}, "notes": _STRS, "warnings": _STRS,
                   "budget_v_rms": {"type": "object"}, "settings": {"type": "object"}, "settings_kept": {"type": "boolean"},
                   "provenance": {"type": "object"}, "snippet": {"type": "string"}, "data": _arr({"type": "object"}), "plots": _STRS,
                   "notes_on_data": _STRS, "digest": {"type": "string"},
                   "swept": {"type": "object", "description": "A sweep's: what was varied, the analysis, and each figure's unit and meaning."},
                   "points": _arr({"type": "object"}, "A sweep's: per value its link, figures, verdict and warnings (by their place in warnings), "
                                  "or why it did not run."),
                   "found": {"type": "object", "description": "optimize's: the link kept at the settings found, the settings, and how many "
                             "candidates were evaluated."},
                   "report": {"type": "object", "description": "judge_pmd's: the verdict, the rows judged, the tests not run and what each "
                              "lacked."}},
                  ["job", "analysis", "engine", "state", "simulated", "lead", "second", "verdict", "target", "ctle", "notes", "warnings",
                   "budget_v_rms", "settings", "settings_kept", "provenance", "snippet", "data", "plots", "notes_on_data", "digest"]),
             True, _get_result),
    ToolSpec("compare_results", "Compare results",
             "Two or more finished jobs side by side: each figure, the noise budget's terms, the CTLE, the verdicts, the run settings "
             "that differ, every warning of each, and what differs in their links against the first (profile and design values, how "
             "each was made, blocks added or removed, each knob changed). Every figure simulated.",
             _obj({"jobs": {"type": "array", "items": _JOB_ID, "minItems": 2}}, ["jobs"]),
             _obj({"jobs": _STRS, "analyses": _STRS,
                   "figures": _arr(_obj({"name": {"type": "string"}, "unit": {"type": "string"}, "what": {"type": "string"},
                                         "values": {"type": "array"}}, ["name", "unit", "what", "values"])),
                   "budget_v_rms": _arr(_obj({"term": {"type": "string"}, "values": {"type": "array"}}, ["term", "values"])),
                   "ctle": {"type": "array"}, "verdicts": {"type": "array"},
                   "run_settings": _arr(_obj({"setting": {"type": "string"}, "values": {"type": "array"}}, ["setting", "values"])),
                   "links": _arr(_obj({"job": {"type": "string"}, "link": {"type": "string"}, "against": {"type": "string"},
                                       "changes": _STRS}, ["job", "link", "against", "changes"])),
                   "warnings": {"type": "object"}},
                  ["jobs", "analyses", "figures", "budget_v_rms", "ctle", "verdicts", "run_settings", "links", "warnings"]),
             True, _compare_results),
    ToolSpec("plot", "Plot a result",
             "One plot of a finished job, as an image, drawn from the run's own data with LinkElf's plots: eye (the statistical eye's "
             "contour), bathtub (the distribution at the slicer against the target), pulse (each path's equalized pulse), budget (the "
             "noise terms at the slicer), taps (each equalizer's taps), frequency_response (the CTLE's at the run's setting, or the "
             "clock recovery's jitter transfer), sweep (a sweep's leading figure against its values). get_result lists the plots a job has.",
             _obj({"job": _JOB_ID, "kind": {"type": "string", "enum": ["eye", "bathtub", "pulse", "budget", "taps",
                                                                       "frequency_response", "sweep"]}}, ["job", "kind"]),
             _obj({"job": _JOB_ID, "kind": {"type": "string"}, "uri": {"type": "string"}, "kinds": _STRS, "bytes": {"type": "integer"}},
                  ["job", "kind", "uri", "kinds", "bytes"]),
             True, _plot),
)

#: the analysis of a job that builds a link: ``create_link`` or ``edit_link`` where the build solves a circuit at length
BUILD = Analysis("build_link", "a link whose build solves a circuit", _execute_build)

#: the tools' names, in the order of :data:`TOOLS`
TOOL_NAMES = tuple(t.name for t in TOOLS)


def tool(name: str) -> ToolSpec:
    """The tool ``name``.

    Raises
    ------
    ToolError
        No such tool.
    """
    for t in TOOLS:
        if t.name == name:
            return t
    raise ToolError(f"no tool {name!r}; the tools are {list(TOOL_NAMES)}")


def call_tool(workspace: Workspace, name: str, arguments: dict | None = None) -> ToolResult:
    """Run the tool ``name`` on ``arguments`` in ``workspace``, as the server does, without the protocol.

    The server checks the arguments against the tool's input schema first; called here, a tool checks only what it reads, so give it
    what its schema describes.

    Parameters
    ----------
    workspace : Workspace
    name : str
    arguments : dict, optional

    Returns
    -------
    ToolResult

    Raises
    ------
    ToolError
        The tool's refusal, its message saying how to put it right.

    Examples
    --------
    >>> import tempfile
    >>> with tempfile.TemporaryDirectory() as d:
    ...     r = call_tool(Workspace(d), "list_profiles", {"family": "design"})
    >>> [p["id"] for p in r.structured["profiles"]]
    ['design/nrz-25g-reference', 'design/nrz-optical-reference', 'design/pam4-100g-pluggable', 'design/pam4-200g-siph-pluggable', 'design/nrz-200g-mrm-cpo', 'design/pam4-400g-cpx-dr-tfln', 'design/nrz-32g-vcsel-npo-mmf', 'design/nrz-4g-micro-led-npo']
    """
    spec = tool(name)
    try:
        with workspace.guard():
            out = spec.handler(workspace, dict(arguments or {}))
    except StoreError as e:
        raise ToolError(str(e)) from None
    return ToolResult(*out)
