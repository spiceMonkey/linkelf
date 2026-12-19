"""A reader of the JSON Schema subset the device table's schema uses (draft 2020-12), with the standard library only.

The package stands alone and carries no dependency for one schema, so it reads the keywords its own schema needs and refuses a
schema that uses any other, rather than pass over it: ``type``, ``required``, ``properties``, ``additionalProperties``,
``propertyNames``, ``minProperties``, ``const``, ``enum``, ``pattern``, ``minLength``, ``minimum``, ``maximum``, ``$ref`` (to
``#/$defs/...``), ``allOf`` and ``not``, with the annotations ``$schema``, ``$id``, ``$comment``, ``$defs``, ``title`` and
``description``. A ``not`` that fails says its schema's ``description``, so a reserved key explains itself. A full validator (the
``jsonschema`` package) reads the same file the same way; the tests check that.
"""

from __future__ import annotations

import math
import re

_ANNOTATIONS = frozenset({"$schema", "$id", "$comment", "$defs", "title", "description"})
_KEYWORDS = frozenset({"type", "required", "properties", "additionalProperties", "propertyNames", "minProperties", "const", "enum",
                       "pattern", "minLength", "minimum", "maximum", "$ref", "allOf", "not"})


def _is_type(x, name: str) -> bool:
    if name == "object":
        return isinstance(x, dict)
    if name == "array":
        return isinstance(x, list)
    if name == "string":
        return isinstance(x, str)
    if name == "boolean":
        return isinstance(x, bool)
    if name == "integer":
        return isinstance(x, int) and not isinstance(x, bool)
    if name == "number":
        return isinstance(x, (int, float)) and not isinstance(x, bool)
    if name == "null":
        return x is None
    raise ValueError(f"the schema names a type this reader does not know: {name!r}")


def _same(a, b) -> bool:
    """JSON's equality: numbers by value (1 and 1.0 alike), a boolean never a number, anything else by type and value."""
    if _is_type(a, "number") and _is_type(b, "number"):
        return a == b
    return type(a) is type(b) and a == b


def _resolve(ref: str, root: dict) -> dict:
    if not ref.startswith("#/"):
        raise ValueError(f"the schema refers outside itself: {ref!r}")
    node = root
    for part in ref[2:].split("/"):
        node = node[part]
    return node


def _where(path: str) -> str:
    return path or "the table"


def problems(instance, schema, root: dict | None = None, path: str = "") -> list[str]:
    """What in ``instance`` the schema does not allow, each as ``"<path>: <what>"`` (empty when it is valid); ``root`` holds the
    ``$defs`` a ``$ref`` reads (default: ``schema``). A schema that uses a keyword outside the subset is refused (ValueError)."""
    root = schema if root is None else root
    out: list[str] = []
    if schema is True:
        return out
    if schema is False:
        return [f"{_where(path)}: not allowed"]
    unknown = set(schema) - _KEYWORDS - _ANNOTATIONS
    if unknown:
        raise ValueError(f"the schema uses keywords this reader does not know: {sorted(unknown)}")
    if "$ref" in schema:
        out += problems(instance, _resolve(schema["$ref"], root), root, path)
    for sub in schema.get("allOf", ()):
        out += problems(instance, sub, root, path)
    if "not" in schema and not problems(instance, schema["not"], root, path):
        out.append(f"{_where(path)}: {schema.get('description', 'not allowed')}")
    if "type" in schema:
        types = schema["type"] if isinstance(schema["type"], list) else [schema["type"]]
        if not any(_is_type(instance, t) for t in types):
            return out + [f"{_where(path)}: {instance!r} is not of type {' or '.join(types)}"]
    if "const" in schema and not _same(instance, schema["const"]):
        out.append(f"{_where(path)}: {instance!r} is not {schema['const']!r}")
    if "enum" in schema and not any(_same(instance, e) for e in schema["enum"]):
        out.append(f"{_where(path)}: {instance!r} is not one of {schema['enum']!r}")
    if isinstance(instance, str):
        if "minLength" in schema and len(instance) < schema["minLength"]:
            out.append(f"{_where(path)}: shorter than {schema['minLength']} characters")
        if "pattern" in schema and not re.search(schema["pattern"], instance):
            out.append(f"{_where(path)}: {instance[:60]!r} does not match {schema['pattern']!r}")
    if _is_type(instance, "number"):
        if not math.isfinite(instance):
            out.append(f"{_where(path)}: {instance!r} is not a finite number")
        else:
            if "minimum" in schema and not instance >= schema["minimum"]:
                out.append(f"{_where(path)}: {instance!r} is below the minimum {schema['minimum']!r}")
            if "maximum" in schema and not instance <= schema["maximum"]:
                out.append(f"{_where(path)}: {instance!r} is above the maximum {schema['maximum']!r}")
    if isinstance(instance, dict):
        props = schema.get("properties", {})
        for key in schema.get("required", ()):
            if key not in instance:
                out.append(f"{_where(path)}: {key!r} is required")
        if "minProperties" in schema and len(instance) < schema["minProperties"]:
            out.append(f"{_where(path)}: fewer than {schema['minProperties']} entries")
        for key, value in instance.items():
            sub = f"{path}/{key}" if path else str(key)
            if "propertyNames" in schema:
                out += [f"{sub}: the name {key!r} is not allowed ({p.partition(': ')[2]})"
                        for p in problems(key, schema["propertyNames"], root, sub)]
            if key in props:
                out += problems(value, props[key], root, sub)
            elif "additionalProperties" in schema:
                extra = schema["additionalProperties"]
                out += ([f"{sub}: {key!r} is not allowed here"] if extra is False else problems(value, extra, root, sub))
    return out
