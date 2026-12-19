"""A device table's published format and its checks.

**The format** is a JSON file, described by a JSON Schema (draft 2020-12) the package ships,
``linkelf/devices/schema/device_table.schema.json`` (:func:`table_schema`), so a tool can write a valid table without importing
LinkElf: a test bench in a process's own kit, a spreadsheet's export, a script. The schema holds the vocabulary too: each figure's
name, its SI unit, its broad physical range, and whether it may carry a p-channel value. It is written from the vocabulary
(:func:`schema_from_vocabulary`), and the file shipped is that, to the byte.

**The checks** (:func:`table_problems`, :func:`validate`), each problem named by where it is:

- the schema, read by the package's own reader of the subset of JSON Schema it uses;
- every figure's name is in the vocabulary (:data:`~linkelf.devices.vocabulary.DEVICE_FIGURES`), a near miss named;
- every unit is the vocabulary's, SI;
- every value, and every p-channel value, is inside its broad physical range (:data:`~linkelf.devices.vocabulary.FIGURE_RANGES`,
  the one place those are stated);
- a p-channel value only on a figure that may have one (:data:`~linkelf.devices.vocabulary.P_CHANNEL_FIGURES`);
- the optional provenance block holds only :data:`~linkelf.devices.vocabulary.PROVENANCE_FIELDS`, its temperature
  and supply inside :data:`~linkelf.devices.vocabulary.PROVENANCE_RANGES` and its date a day, YYYY-MM-DD;
- every source starts with one of :data:`~linkelf.devices.table.SOURCE_KINDS` and a colon; and where the table gives references,
  every ``[key]`` its sources cite is among them.

The checks say nothing about whether the figures agree with each other (f_T against g_m/W over C_gg, say): that is a table's own
consistency, which its maker checks, and the shipped examples' is checked in the package's tests.
"""

from __future__ import annotations

import difflib
import json
import math
import re
from collections.abc import Mapping
from functools import lru_cache
from importlib import resources
from pathlib import Path

from linkelf.devices import _jsonschema
from linkelf.devices.table import SOURCE_KINDS, TABLE_FORMAT, DeviceTable, DeviceTableError, _read_json
from linkelf.devices.vocabulary import DEVICE_FIGURES, FIGURE_RANGES, P_CHANNEL_FIGURES, PROVENANCE_FIELDS, PROVENANCE_RANGES

__all__ = ["SCHEMA_FILE", "NAME_PATTERN", "DATE_PATTERN", "table_schema", "schema_from_vocabulary", "table_problems", "validate"]

#: the schema's file in the package, under ``linkelf/devices``
SCHEMA_FILE = "schema/device_table.schema.json"
#: a table's and a device class's name: lower case, digits and underscores, starting with a letter
NAME_PATTERN = r"^[a-z][a-z0-9_]*$"
#: a provenance block's date: a day
DATE_PATTERN = r"^[0-9]{4}-(0[1-9]|1[0-2])-(0[1-9]|[12][0-9]|3[01])$"
#: a citation key a source names, as ``[Loke 2012]``
_CITATION = re.compile(r"\[([A-Z][^\[\]]*)\]")


def _figure_schema(name: str) -> dict:
    d = DEVICE_FIGURES[name]
    lo, hi = FIGURE_RANGES[name]
    number = {"type": "number", "minimum": lo, "maximum": hi}
    unit = d.unit or "1 (a ratio)"
    out = {"description": f"{d.meaning}; usually read {d.conditions}. In {unit}, {lo:g} to {hi:g}.",
           "allOf": [{"$ref": "#/$defs/figure"}],
           "properties": {"unit": {"const": d.unit}, "value": number}}
    if name in P_CHANNEL_FIGURES:
        out["properties"]["value_p"] = dict(number)
    else:
        out["properties"]["value_p"] = {"description": f"{name} is one figure for the n and p devices: no p-channel value",
                                        "not": {}}
    return out


def _provenance_schema() -> dict:
    props = {}
    for name, (kind, meaning) in PROVENANCE_FIELDS.items():
        one = {"description": meaning, "type": kind}
        if name in PROVENANCE_RANGES:
            lo, hi = PROVENANCE_RANGES[name]
            one |= {"minimum": lo, "maximum": hi}
        if name == "date":
            one["pattern"] = DATE_PATTERN
        props[name] = one
    return {"description": "where the figures were read, every field optional: a run's record names it beside the "
                           "table's digest; one table per corner, each saying its own", "type": "object",
            "additionalProperties": False, "properties": props}


def schema_from_vocabulary() -> dict:
    """The device table's JSON Schema as the vocabulary gives it: the file the package ships is this (:func:`table_schema`).

    Examples
    --------
    >>> s = schema_from_vocabulary()
    >>> s["$defs"]["omega_T"]["properties"]["unit"]
    {'const': 'rad/s'}
    """
    figures = {n: {"$ref": f"#/$defs/{n}"} for n in DEVICE_FIGURES}
    return {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "$id": f"urn:linkelf:device-table:{TABLE_FORMAT}",
        "title": f"LinkElf device table, format {TABLE_FORMAT}",
        "description": ("The figures one technology gives its circuits, by device class (core, thick, as many as it has), each figure "
                        "by the vocabulary's name, in its SI unit, with the condition it was read at and its source. A figure's "
                        "value is the n-channel device's, or the n and p devices' average where its condition says so; value_p, "
                        "where allowed, the p-channel device's where it differs. A source starts with public:, guess:, project: or "
                        "extracted: (read from a process's own models in a test bench). Format 1 holds one value per figure; the key "
                        "grid is reserved for a later format's look-up over bias and channel length."),
        "type": "object",
        "required": ["format", "name", "description", "classes"],
        "additionalProperties": False,
        "properties": {
            "$schema": {"type": "string"},
            "format": {"description": "the format of this file", "const": TABLE_FORMAT},
            "name": {"description": "the table's name (a shipped table's file name)", "type": "string", "pattern": NAME_PATTERN},
            "description": {"description": "what the table is: the technology's class, its device classes, its conventions, and "
                                           "whether its figures are a process's or an example's", "type": "string", "minLength": 1},
            "classes": {"description": "the device classes by name, each its figures by the vocabulary's name", "type": "object",
                        "minProperties": 1, "propertyNames": {"pattern": NAME_PATTERN},
                        "additionalProperties": {"$ref": "#/$defs/device_class"}},
            "references": {"description": "each citation key a source names in brackets, with its full form: author, venue, year",
                           "type": "object", "additionalProperties": {"type": "string", "minLength": 1}},
            "provenance": {"$ref": "#/$defs/provenance"},
        },
        "$defs": {
            "provenance": _provenance_schema(),
            "device_class": {"description": "a device class's figures by the vocabulary's names", "type": "object",
                             "minProperties": 1, "additionalProperties": False, "properties": figures},
            "figure": {"description": "one figure: its value in SI, its unit, the condition it was read at and its source",
                       "type": "object", "required": ["value", "unit", "condition", "source"], "additionalProperties": False,
                       "properties": {"value": {"type": "number"}, "value_p": {"type": "number"},
                                      "unit": {"type": "string"},
                                      "condition": {"type": "string", "minLength": 1},
                                      "source": {"type": "string", "pattern": "^(" + "|".join(SOURCE_KINDS) + "): \\S"},
                                      "grid": {"description": "reserved for a later format: a figure over bias and channel "
                                                              "length in place of its one value", "not": {}}}},
            **{n: _figure_schema(n) for n in DEVICE_FIGURES},
        },
    }


@lru_cache(maxsize=1)
def _shipped_schema_text() -> str:
    return resources.files("linkelf.devices").joinpath(SCHEMA_FILE).read_text(encoding="utf-8")


def table_schema() -> dict:
    """The device table's JSON Schema, as the package ships it (``linkelf/devices/schema/device_table.schema.json``): a tool that
    writes tables reads this file, or validates against it, without LinkElf.

    Examples
    --------
    >>> table_schema()["title"]
    'LinkElf device table, format 1'
    """
    return json.loads(_shipped_schema_text())


def _form(table_or_path) -> tuple[object, str]:
    """A table's JSON form and what to call it in a message."""
    if isinstance(table_or_path, DeviceTable):
        return table_or_path.to_dict(), repr(table_or_path.name)
    if isinstance(table_or_path, Mapping):
        return dict(table_or_path), repr(table_or_path.get("name", "?"))
    path = Path(table_or_path)
    try:
        text = path.read_text(encoding="utf-8")
    except OSError as exc:
        raise DeviceTableError(f"cannot read a device table at {path}: {exc.strerror or exc}") from None
    return _read_json(text), str(path)


def _content(data: dict) -> tuple[list[str], set[str]]:
    """The checks past the schema's structure, each problem named by where it is; and the places they speak of (a figure's path, or
    its unit's, value's or p-channel value's), where the schema's own message on the same place says less."""
    out, said = [], set()
    classes = data.get("classes")
    if not isinstance(classes, Mapping):
        return out, said
    cited = set()
    for cname, figs in classes.items():
        if not isinstance(figs, Mapping):
            continue
        for name, fig in figs.items():
            where = f"classes/{cname}/{name}"
            if name not in DEVICE_FIGURES:
                near = difflib.get_close_matches(name, list(DEVICE_FIGURES), n=1)
                out.append(f"{where}: {name!r} is not a figure of the vocabulary" + (f" (is it {near[0]!r}?)" if near else ""))
                said.add(where)
                continue
            if not isinstance(fig, Mapping):
                continue
            unit = DEVICE_FIGURES[name].unit
            if fig.get("unit") != unit:
                out.append(f"{where}: unit {fig.get('unit')!r}, the vocabulary's is {unit!r} (SI)")
                said.add(f"{where}/unit")
            lo, hi = FIGURE_RANGES[name]
            for key in ("value", "value_p"):
                v = fig.get(key)
                if not isinstance(v, (int, float)) or isinstance(v, bool):
                    continue                                    # not a number, or none: the schema says so
                if not lo <= v <= hi:
                    out.append(f"{where}: {key} {v!r} is outside {name}'s broad physical range, {lo:g} to {hi:g} {unit or '(a ratio)'}"
                               " (a slip of a unit or a digit?)")
                    said.add(f"{where}/{key}")
            if "value_p" in fig and name not in P_CHANNEL_FIGURES:
                out.append(f"{where}: a p-channel value, but {name} is one figure for the n and p devices")
                said.add(f"{where}/value_p")
            source = fig.get("source")
            if isinstance(source, str):
                if source.partition(":")[0] not in SOURCE_KINDS or not source.partition(":")[2].strip():
                    out.append(f"{where}: its source starts with one of {', '.join(k + ':' for k in SOURCE_KINDS)} and says more")
                cited |= {(where, key) for key in _CITATION.findall(source)}
    prov = data.get("provenance")
    if isinstance(prov, Mapping):
        for name, (lo, hi) in PROVENANCE_RANGES.items():
            v = prov.get(name)
            if isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v) and not lo <= v <= hi:
                out.append(f"provenance/{name}: {v!r} is outside its broad range, {lo:g} to {hi:g} "
                           f"{'K' if name == 'temperature_k' else 'V'} (a slip of a unit or a digit?)")
                said.add(f"provenance/{name}")
    refs = data.get("references")
    if isinstance(refs, Mapping) and refs:
        out += [f"{where}: cites [{key}], which the table's references do not give" for where, key in sorted(cited) if key not in refs]
    return out, said


def table_problems(table_or_path) -> list[str]:
    """Every problem of a device table, each ``"<where>: <what>"``; empty when it is valid.

    Parameters
    ----------
    table_or_path : DeviceTable, mapping, str or Path
        A table, its JSON form, or the path of its JSON file.

    Raises
    ------
    DeviceTableError
        A path that cannot be read, or whose text is not JSON.

    Examples
    --------
    >>> table_problems({"format": 1, "name": "t", "description": "a table", "classes": {"core": {"v_dd": {
    ...     "value": 0.8, "unit": "mV", "condition": "the supply", "source": "guess: usual"}}}})
    ["classes/core/v_dd: unit 'mV', the vocabulary's is 'V' (SI)"]
    """
    data, _ = _form(table_or_path)
    if not isinstance(data, dict):
        return ["the table: not a JSON object"]
    content, said = _content(data)
    schema = [p for p in _jsonschema.problems(data, json.loads(_shipped_schema_text())) if p.partition(": ")[0] not in said]
    return list(dict.fromkeys(schema)) + content                         # a message once, where two of the schema's parts say it


def validate(table_or_path) -> DeviceTable:
    """Check a device table against the schema and the vocabulary, and give it back as a :class:`DeviceTable`.

    Parameters
    ----------
    table_or_path : DeviceTable, mapping, str or Path
        A table, its JSON form, or the path of its JSON file.

    Returns
    -------
    DeviceTable

    Raises
    ------
    DeviceTableError
        A table that is not valid, every problem listed; or a path that cannot be read or is not JSON.

    Examples
    --------
    >>> from linkelf.devices import load_device_table
    >>> validate(load_device_table("example_planar")).name
    'example_planar'
    """
    data, what = _form(table_or_path)
    found = table_problems(data)
    if found:
        raise DeviceTableError(f"device table {what} is not valid", found)
    return table_or_path if isinstance(table_or_path, DeviceTable) else DeviceTable.from_dict(data)
