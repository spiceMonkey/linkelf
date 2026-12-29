"""The circuit model library's registry and catalog: every family's entries, gathered, checked for completeness and given as
plain data.

A family's entries live in their own module of this package, as a tuple ``ENTRIES`` of
:class:`~linkelf.core.signal.analog.circuit_model_library.entry.CircuitEntry`. :func:`entries` imports every module of the package but the
format's own (``entry``, ``vocabulary``, ``registry``) and gathers their ``ENTRIES``, so a new family, or a step that adds topologies
to one, adds a module or an entry and touches neither this registry nor the manual's generator.

:func:`catalog` gives every entry as JSON-serializable data (each equation's expression and its LaTeX, the device figures with their
conditions, the test ids), for the manual's pages, an MCP server and a technology tool; :func:`entry_from_dict` reads one back.
:func:`problems` says what a complete entry of its status lacks.
"""

from __future__ import annotations

import importlib
import pkgutil

from linkelf.core.signal.analog.circuit_model_library.entry import (FAMILIES, RELATION_KINDS, STATUSES, CircuitEntry, DeviceUse, FreeChoice, Limit,
                                                              Reference, Relation, dotted_name)
from linkelf.core.signal.analog.circuit_model_library.vocabulary import DEVICE_FIGURES, SHARED_SYMBOLS, Quantity

__all__ = ["CATALOG_FORMAT", "entries", "entry", "family_modules", "catalog", "entry_dict", "entry_from_dict", "problems"]

#: the catalog's format version: a change to what :func:`catalog` gives moves it
CATALOG_FORMAT = 1

#: the package's own modules, which hold no entries
_FORMAT_MODULES = frozenset({"entry", "vocabulary", "registry"})


def family_modules() -> tuple:
    """The modules of the package that hold entries, by name, sorted."""
    pkg = importlib.import_module("linkelf.core.signal.analog.circuit_model_library")
    return tuple(sorted(f"{pkg.__name__}.{m.name}" for m in pkgutil.iter_modules(pkg.__path__)
                        if not m.ispkg and not m.name.startswith("_") and m.name not in _FORMAT_MODULES))


def entries() -> tuple:
    """Every entry of every family module, in the order of :data:`FAMILIES`, then each module's own order.

    Raises
    ------
    ValueError
        A key held twice, or a module's ``ENTRIES`` that are not entries.
    """
    found = []
    for name in family_modules():
        mod = importlib.import_module(name)
        held = tuple(getattr(mod, "ENTRIES", ()))
        bad = [e for e in held if not isinstance(e, CircuitEntry)]
        if bad:
            raise ValueError(f"{name}.ENTRIES holds {bad[0]!r}, not a CircuitEntry")
        found.extend(held)
    keys = [e.key for e in found]
    twice = sorted({k for k in keys if keys.count(k) > 1})
    if twice:
        raise ValueError(f"the keys {twice} are held twice")
    order = list(FAMILIES)
    return tuple(sorted(found, key=lambda e: order.index(e.family)))


def entry(key: str) -> CircuitEntry:
    """The entry of that key.

    Raises
    ------
    KeyError
    """
    for e in entries():
        if e.key == key:
            return e
    raise KeyError(f"the library has no entry {key!r}")


# ------------------------------------------------------------------ completeness

def problems(e: CircuitEntry) -> list:
    """What ``e`` lacks to be complete for its status, one line each; an empty list for a complete entry.

    Every entry: a summary, a schematic, a small-signal model, system and circuit parameters, each quantity with a symbol and a meaning,
    no name declared twice, each device figure in the vocabulary with its conditions, every name its expressions use declared, every
    relation's left side declared, its response (circuit to system), its loading, its noise and, unless it is a composition, its
    from-response design and at least one refusal; a power relation where it runs from a supply (``v_dd`` among its figures); every
    relation and limit verified by a test; a source. A built entry names what implements it; a reference entry names nothing.
    """
    out = []
    say = out.append
    if not e.summary.strip():
        say("no summary")
    if not callable(e.schematic):
        say("no schematic function")
    if not e.small_signal.strip():
        say("no small-signal model")
    if not e.system_parameters:
        say("no system parameters")
    if not e.circuit_parameters:
        say("no circuit parameters")
    names = [q.name for q in e.quantities()]
    twice = sorted({n for n in names if names.count(n) > 1})
    if twice:
        say(f"quantities declared twice: {twice}")
    shared = {q.name for q in SHARED_SYMBOLS}
    clash = sorted((set(names) & shared) | (set(names) & {d.name for d in e.device_figures}))
    if clash:
        say(f"quantities that shadow a shared symbol or a device figure: {clash}")
    for q in e.quantities():
        if not q.symbol.strip() or not q.meaning.strip() or not isinstance(q.unit, str):
            say(f"quantity {q.name} lacks a symbol, a unit string or a meaning")
    for d in e.device_figures:
        if d.name not in DEVICE_FIGURES:
            say(f"device figure {d.name!r} is not in the vocabulary")
        if not d.conditions.strip():
            say(f"device figure {d.name} has no extraction conditions")
    symbols = e.symbols()
    declared = set(names) | {d.name for d in e.device_figures}
    for r in e.relations:
        missing = sorted(r.expr.names - set(symbols))
        if missing:
            say(f"relation {r.key} uses undeclared names {missing}")
        if r.lhs not in declared:
            say(f"relation {r.key} defines {r.lhs}, which the entry does not declare")
        if not r.meaning.strip():
            say(f"relation {r.key} has no meaning")
        try:
            r.expr.latex(symbols)
        except KeyError as err:
            say(f"relation {r.key} has no LaTeX: {err}")
    for lim in e.limits:
        missing = sorted(lim.expr.names - set(symbols))
        if missing:
            say(f"limit {lim.key} uses undeclared names {missing}")
        if not lim.reason.strip():
            say(f"limit {lim.key} has no reason")
    kinds = {r.kind for r in e.relations}
    needed = ["circuit_to_system", "loading", "noise"] + ([] if e.composite else ["system_to_circuit"])
    if "v_dd" in {d.name for d in e.device_figures}:
        needed.append("power")
    for k in needed:
        if k not in kinds:
            say(f"no {k} relation")
    if not e.composite and not e.limits:
        say("no limit (a refusal where no circuit exists)")
    for v in e.free_variables:
        if v.name not in declared:
            say(f"free variable {v.name} is neither a quantity nor a device figure of the entry")
        if not v.trade.strip():
            say(f"free variable {v.name} says nothing of what it trades")
    if not e.references:
        say("no reference")
    if e.status == "built" and e.implementation is None:
        say("a built entry names no implementation")
    if e.status == "reference" and e.implementation is not None:
        say("a reference entry names an implementation")
    return out


# ------------------------------------------------------------------ the catalog

def _quantity(q: Quantity) -> dict:
    return {"name": q.name, "symbol": q.symbol, "unit": q.unit, "meaning": q.meaning}


def entry_dict(e: CircuitEntry) -> dict:
    """One entry as plain data (:func:`catalog`)."""
    sym = e.symbols()
    return {
        "key": e.key, "name": e.name, "family": e.family, "status": e.status, "implementation": dotted_name(e.implementation),
        "summary": e.summary, "schematic": dotted_name(e.schematic), "small_signal": e.small_signal,
        "system_parameters": [_quantity(q) for q in e.system_parameters],
        "circuit_parameters": [_quantity(q) for q in e.circuit_parameters],
        "derived": [_quantity(q) for q in e.derived],
        "device_figures": [{"name": d.name, "symbol": DEVICE_FIGURES[d.name].symbol if d.name in DEVICE_FIGURES else "",
                            "unit": DEVICE_FIGURES[d.name].unit if d.name in DEVICE_FIGURES else "",
                            "meaning": DEVICE_FIGURES[d.name].meaning if d.name in DEVICE_FIGURES else "",
                            "conditions": d.conditions, "role": d.role} for d in e.device_figures],
        "free_variables": [{"name": v.name, "trade": v.trade} for v in e.free_variables],
        "relations": [{"key": r.key, "kind": r.kind, "lhs": r.lhs, "rhs": r.rhs, "latex": f"{sym[r.lhs]} = {r.expr.latex(sym)}",
                       "meaning": r.meaning, "implemented_by": r.implemented_by, "note": r.note}
                      for r in e.relations],
        "limits": [{"key": lim.key, "condition": lim.condition, "latex": lim.expr.latex(sym), "reason": lim.reason,
                    "implemented_by": lim.implemented_by} for lim in e.limits],
        "approximations": list(e.approximations), "findings": list(e.findings),
        "references": [{"citation": r.citation, "locator": r.locator, "library_id": r.library_id} for r in e.references],
        "composite": e.composite, "choose": e.choose,
    }


def catalog() -> dict:
    """The whole library as plain data, JSON-serializable: the format version, the families, the relation kinds, the vocabulary of
    device figures, the shared symbols and every entry (:func:`entry_dict`).

    Examples
    --------
    >>> import json
    >>> c = catalog()
    >>> c["format"], json.loads(json.dumps(c)) == c
    (1, True)
    """
    return {
        "format": CATALOG_FORMAT,
        "statuses": list(STATUSES),
        "families": dict(FAMILIES),
        "relation_kinds": dict(RELATION_KINDS),
        "vocabulary": [{"name": d.name, "symbol": d.symbol, "unit": d.unit, "meaning": d.meaning, "conditions": d.conditions,
                        "other_names": d.other_names} for d in DEVICE_FIGURES.values()],
        "shared_symbols": [_quantity(q) for q in SHARED_SYMBOLS],
        "entries": [entry_dict(e) for e in entries()],
    }


def _resolve(dotted: str):
    if not dotted:
        return None
    module, _, name = dotted.rpartition(".")
    obj = None
    while module:
        try:
            obj = importlib.import_module(module)
            break
        except ImportError:
            module, _, outer = module.rpartition(".")
            name = f"{outer}.{name}"
    for part in name.split("."):
        obj = getattr(obj, part)
    return obj


def entry_from_dict(d: dict) -> CircuitEntry:
    """An entry read back from :func:`entry_dict`'s data, its implementation and schematic imported by name; the LaTeX and the
    vocabulary's columns, which the data repeats for its readers, are not read.

    Examples
    --------
    >>> all(entry_from_dict(entry_dict(e)) == e for e in entries())
    True
    """
    q = lambda items: tuple(Quantity(i["name"], i["symbol"], i["unit"], i["meaning"]) for i in items)   # noqa: E731
    return CircuitEntry(
        key=d["key"], name=d["name"], family=d["family"], status=d["status"], implementation=_resolve(d["implementation"]),
        summary=d["summary"], schematic=_resolve(d["schematic"]), small_signal=d["small_signal"],
        system_parameters=q(d["system_parameters"]), circuit_parameters=q(d["circuit_parameters"]),
        derived=q(d["derived"]),
        device_figures=tuple(DeviceUse(f["name"], f["conditions"], f["role"]) for f in d["device_figures"]),
        free_variables=tuple(FreeChoice(v["name"], v["trade"]) for v in d["free_variables"]),
        relations=tuple(Relation(r["key"], r["kind"], r["lhs"], r["rhs"], r["meaning"], r["implemented_by"],
                                 r["note"]) for r in d["relations"]),
        limits=tuple(Limit(lim["key"], lim["condition"], lim["reason"], lim["implemented_by"])
                     for lim in d["limits"]),
        approximations=tuple(d["approximations"]), findings=tuple(d["findings"]),
        references=tuple(Reference(r["citation"], r["locator"], r["library_id"]) for r in d["references"]),
        composite=d["composite"], choose=d["choose"])

