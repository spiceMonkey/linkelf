"""Plain JSON for a link: what :meth:`Link.to_spec <linkelf.blocks.link.Link.to_spec>` writes.

A block is written as its type and the fields it was built from, so reading it builds it again: what a block derives in
``__post_init__`` is not written, and a block that reads a file reads it again. Everything else takes a tagged form, so
that a spec is JSON with no extension: numbers that JSON lacks, tuples, arrays and the data types of ``linkelf``.
Only types from ``linkelf`` are built when reading.
"""

from __future__ import annotations

import dataclasses
import importlib
import math
from pathlib import Path, PurePath

import numpy as np

from linkelf.blocks.base import Block, block_types

__all__ = ["encode", "decode"]


def _number(x):
    return x if math.isfinite(x) else repr(float(x))


def _array(x: np.ndarray) -> dict:
    flat = x.ravel()
    if np.iscomplexobj(x):
        data = {"re": [_number(float(v)) for v in flat.real], "im": [_number(float(v)) for v in flat.imag]}
    elif x.dtype.kind == "f":
        data = {"values": [_number(float(v)) for v in flat]}
    else:
        data = {"values": flat.tolist()}
    return {"__array__": {"dtype": str(x.dtype), "shape": list(x.shape), **data}}


def _marks(x) -> dict:
    """What a type keeps beside its fields and a spec keeps with them (a field declared ``metadata={"spec": True}`` and not taken by its
    constructor): a circuit's names of the values it derived. Nothing where there is none, so a spec without is as it was."""
    got = {f.name: encode(getattr(x, f.name)) for f in dataclasses.fields(x) if not f.init and f.metadata.get("spec") and getattr(x, f.name)}
    return {"marks": got} if got else {}


def _marked(x, marks: dict):
    kept = {f.name for f in dataclasses.fields(x) if not f.init and f.metadata.get("spec")} if marks else set()
    for k, v in marks.items():
        if k not in kept:
            raise ValueError(f"a link spec marks {type(x).__name__} with {k!r}, which it does not keep")
        object.__setattr__(x, k, decode(v))
    return x


def _fields(x) -> dict:
    left_out = getattr(x, "_spec_leaves_out", lambda: ())()            # a field another gives, which the type takes once
    return {f.name: encode(getattr(x, f.name)) for f in dataclasses.fields(x) if f.init and f.name not in left_out}


def encode(x):
    """``x`` as plain JSON.

    Raises
    ------
    TypeError
        ``x`` holds something with no plain form, such as a function.
    """
    if x is None or isinstance(x, (bool, int, str)) and not isinstance(x, np.generic):
        return x
    if isinstance(x, np.generic):
        return encode(x.item())
    if isinstance(x, float):
        return x if math.isfinite(x) else {"__float__": repr(x)}
    if isinstance(x, complex):
        return {"__complex__": [encode(x.real), encode(x.imag)]}
    if isinstance(x, np.ndarray):
        return _array(x)
    if isinstance(x, PurePath):
        return {"__path__": str(x)}
    if isinstance(x, Block):
        return {"__block__": type(x).__name__, "fields": _fields(x)}
    if dataclasses.is_dataclass(x) and not isinstance(x, type):
        return {"__type__": f"{type(x).__module__}:{type(x).__qualname__}", "fields": _fields(x), **_marks(x)}
    if isinstance(x, tuple) and hasattr(x, "_fields"):
        return {"__type__": f"{type(x).__module__}:{type(x).__qualname__}",
                "fields": {k: encode(v) for k, v in x._asdict().items()}}
    if isinstance(x, tuple):
        return {"__tuple__": [encode(v) for v in x]}
    if isinstance(x, list):
        return [encode(v) for v in x]
    if isinstance(x, frozenset):
        return {"__set__": sorted(encode(v) for v in x)}
    if isinstance(x, dict):
        return {"__dict__": [[encode(k), encode(v)] for k, v in x.items()]}
    raise TypeError(f"a {type(x).__name__} has no plain form in a link spec: {x!r}")


def _floats(values) -> list:
    return [float(v) for v in values]


def _decode_array(a: dict) -> np.ndarray:
    if "re" in a:
        values = np.asarray(_floats(a["re"])) + 1j * np.asarray(_floats(a["im"]))
    else:
        values = np.asarray(a["values"], dtype=a["dtype"])
    return values.astype(a["dtype"]).reshape(a["shape"])


def _type(name: str):
    module, _, qualname = name.partition(":")
    if module != "linkelf" and not module.startswith("linkelf."):
        raise ValueError(f"a link spec names {name!r}: only types from linkelf are built")
    return getattr(importlib.import_module(module), qualname)


def decode(x):
    """What :func:`encode` wrote."""
    if isinstance(x, list):
        return [decode(v) for v in x]
    if not isinstance(x, dict):
        return x
    if "__float__" in x:
        return float(x["__float__"])
    if "__complex__" in x:
        return complex(*(decode(v) for v in x["__complex__"]))
    if "__array__" in x:
        return _decode_array(x["__array__"])
    if "__path__" in x:
        return Path(x["__path__"])
    if "__tuple__" in x:
        return tuple(decode(v) for v in x["__tuple__"])
    if "__set__" in x:
        return frozenset(decode(v) for v in x["__set__"])
    if "__dict__" in x:
        return {decode(k): decode(v) for k, v in x["__dict__"]}
    if "__block__" in x:
        types = block_types()
        if x["__block__"] not in types:
            raise ValueError(f"a link spec names the block type {x['__block__']!r}; there are {sorted(types)}")
        return types[x["__block__"]](**{k: decode(v) for k, v in x["fields"].items()})
    if "__type__" in x:
        return _marked(_type(x["__type__"])(**{k: decode(v) for k, v in x["fields"].items()}), x.get("marks") or {})
    raise ValueError(f"a link spec holds an entry with no tag: {sorted(x)}")
