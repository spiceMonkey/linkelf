"""A device table: the figures one technology gives its circuits, by device class.

A table has a name, a description and its device classes (``core``, ``thick``, as many as a technology has); each class holds its
figures by the vocabulary's names (:data:`~linkelf.devices.vocabulary.DEVICE_FIGURES`). A figure is a :class:`TableFigure`: its
value in the vocabulary's SI unit, the p-channel device's value where the two differ, its unit, the condition it was read at and its
source. A circuit asks the table for a figure of a class (:meth:`DeviceTable.value`); a figure the table lacks is a
:class:`MissingFigureError` that names the table, the class and the figure.

Every :class:`DeviceTable` is valid: it is checked when made (:func:`linkelf.devices.checks.table_problems`), so one that exists
holds only the vocabulary's figures, in its units, inside their broad ranges, with p-channel values only where a figure has them. A
table is frozen and plain: it pickles, compares and hashes, and :meth:`DeviceTable.to_dict` and :meth:`DeviceTable.from_dict` give
its JSON form, the published format (:func:`linkelf.devices.checks.table_schema`), back and forth.

**A source** says where a figure comes from, by its first word: ``public:`` (quoted from, or derived in closed form from, published
numbers), ``guess:`` (a stated guess, with its reason), ``project:`` (a design's own row, kept) or ``extracted:`` (read from a
process's own models in a test bench, which real use does, one table per process).

**Where the figures were read**: an optional ``provenance`` block, every field optional
(:data:`~linkelf.devices.vocabulary.PROVENANCE_FIELDS`): the process and its kit's version, the corner, the temperature and supply
the benches ran at, the tool that read them and the day. A run's record names each table a link used with its digest
(:meth:`DeviceTable.digest`) and this block. **One table per corner** is the place left for corners: a design names the table of its
corner (``example_finfet`` today; a kit's ``<process>_ss_125c``, say), and a corner's own table says so in its block; nothing chooses
among them yet.

**Later, a look-up over bias and length.** Format 1 holds one value per figure, read at the class's own bias (``v_star``) and
length (``l_ch``). A later format may give a figure a ``grid`` in place of its ``value``: the figure over V* and channel length,
which :meth:`DeviceTable.value` would then read at the point a circuit asks for, by keyword arguments of its own. The key ``grid``
is reserved now: the schema refuses it and says why.
"""

from __future__ import annotations

import hashlib
import json
from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path

__all__ = ["TABLE_FORMAT", "SOURCE_KINDS", "POLARITIES", "TableFigure", "DeviceTable", "DeviceTableError", "MissingFigureError"]

#: the format of a table this package writes and reads (the schema's ``format``)
TABLE_FORMAT = 1
#: the first word of a figure's source, before its colon
SOURCE_KINDS = ("public", "guess", "project", "extracted")
#: the device a figure is read for: the n-channel device's ``value`` or the p-channel device's ``value_p``
POLARITIES = ("n", "p")


class DeviceTableError(ValueError):
    """A device table that is not valid, or that cannot be read: its message lists every problem, one to a line.

    Attributes
    ----------
    problems : tuple of str
        Each problem, ``"<where>: <what>"``.
    """

    def __init__(self, what: str, problems=()):
        self.problems = tuple(problems)
        super().__init__(what + "".join(f"\n  - {p}" for p in self.problems))


class MissingFigureError(LookupError):
    """A figure, or a device class, the table does not hold: the message names the table, the class and the figure."""


class _Frozen(Mapping):
    """A read-only mapping that pickles, compares as a mapping and hashes by its items."""

    __slots__ = ("_items",)

    def __init__(self, items=()):
        self._items = dict(items)

    def __getitem__(self, key):
        return self._items[key]

    def __iter__(self):
        return iter(self._items)

    def __len__(self):
        return len(self._items)

    def __hash__(self):
        return hash(tuple(self._items.items()))

    def __repr__(self):
        return f"{type(self).__name__}({self._items!r})"

    def __getstate__(self):
        return self._items

    def __setstate__(self, state):
        self._items = dict(state)


@dataclass(frozen=True)
class TableFigure:
    """One figure of a device class.

    Attributes
    ----------
    value : float
        The figure in the vocabulary's SI unit: the n-channel device's, or the n and p devices' average where ``condition`` says so.
    unit : str
        The vocabulary's unit for the figure (``""`` for a ratio).
    condition : str
        What it was read at: bias, length, terminal voltages, and n and p apart or averaged.
    source : str
        Where it comes from, starting with one of :data:`SOURCE_KINDS` and a colon, then the citation or the reason (papers by
        author and year, as ``[Loke 2012]``).
    value_p : float or None, default None
        The p-channel device's value where it differs from ``value``; only on the figures of
        :data:`~linkelf.devices.vocabulary.P_CHANNEL_FIGURES`.

    Examples
    --------
    >>> f = TableFigure(0.2, "V", "2 I_D / g_m at 10 S/A", "guess: a usual bias")
    >>> f.at("p"), f.source_kind
    (0.2, 'guess')
    """

    value: float
    unit: str
    condition: str
    source: str
    value_p: float | None = None

    @property
    def source_kind(self) -> str:
        """The source's first word: one of :data:`SOURCE_KINDS` in a valid table."""
        return self.source.partition(":")[0].strip()

    def at(self, polarity: str = "n") -> float:
        """The value for the n-channel device (``"n"``) or the p-channel device (``"p"``: ``value_p``, else ``value``)."""
        if polarity not in POLARITIES:
            raise ValueError(f"a polarity is 'n' or 'p', not {polarity!r}")
        return float(self.value_p) if polarity == "p" and self.value_p is not None else float(self.value)

    def to_dict(self) -> dict:
        """The figure's JSON form: ``value``, ``value_p`` where it has one, ``unit``, ``condition``, ``source``."""
        out = {"value": self.value}
        if self.value_p is not None:
            out["value_p"] = self.value_p
        return out | {"unit": self.unit, "condition": self.condition, "source": self.source}


@dataclass(frozen=True)
class DeviceTable:
    """The figures one technology gives its circuits, by device class.

    Made from its parts, from its JSON form (:meth:`from_dict`, :meth:`from_json`) or by the loader
    (:func:`linkelf.devices.loader.load_device_table`); every table is checked when made, and one that is not valid is refused
    with every problem listed.

    Attributes
    ----------
    name : str
        The table's name, lower case with underscores (a shipped table's file name).
    description : str
        What the table is: the technology's class, its device classes, its conventions, and whether its figures are a process's or
        an example's.
    classes : mapping
        ``{class name: {figure name: TableFigure}}``; a figure name is the vocabulary's.
    references : mapping, default empty
        ``{citation key: citation}``: the full form of each ``[key]`` the sources cite (author, venue and year). Where a table
        gives references, every key its sources cite is among them.
    format : int, default :data:`TABLE_FORMAT`
    provenance : mapping, default empty
        Where the figures were read (module notes): any of
        :data:`~linkelf.devices.vocabulary.PROVENANCE_FIELDS`, each optional.

    Raises
    ------
    DeviceTableError
        A table that is not valid: every problem listed.

    Examples
    --------
    >>> t = DeviceTable("mine", "a table of one figure", {"core": {"v_dd": TableFigure(0.8, "V", "the core supply", "guess: a usual one")}})
    >>> t.value("core", "v_dd"), t.class_names()
    (0.8, ('core',))
    """

    name: str
    description: str
    classes: Mapping
    references: Mapping = field(default_factory=dict)
    format: int = TABLE_FORMAT
    provenance: Mapping = field(default_factory=dict)

    def __post_init__(self):
        if not isinstance(self.classes, Mapping) or not all(isinstance(c, Mapping) for c in self.classes.values()):
            raise DeviceTableError(f"device table {self.name!r}: classes is a mapping of class names to mappings of figures")
        bad = [f"classes/{c}/{n}" for c, figs in self.classes.items() for n, f in figs.items() if not isinstance(f, TableFigure)]
        if bad:
            raise DeviceTableError(f"device table {self.name!r}: a figure is a TableFigure", bad)
        object.__setattr__(self, "classes", _Frozen((c, _Frozen(figs)) for c, figs in self.classes.items()))
        object.__setattr__(self, "references", _Frozen(self.references))
        if not isinstance(self.provenance, Mapping):
            raise DeviceTableError(f"device table {self.name!r}: provenance is a mapping of its fields")
        object.__setattr__(self, "provenance", _Frozen(self.provenance))
        from linkelf.devices.checks import table_problems             # checks reads this module: imported here, when one is made

        found = table_problems(self.to_dict())
        if found:
            raise DeviceTableError(f"device table {self.name!r} is not valid", found)

    # ------------------------------------------------------------------------------------------------------------- accessors

    def class_names(self) -> tuple[str, ...]:
        """The device classes, in the table's order."""
        return tuple(self.classes)

    def figures(self, device_class: str) -> Mapping:
        """A class's figures by name.

        Raises
        ------
        MissingFigureError
            A class the table does not hold.
        """
        if device_class not in self.classes:
            raise MissingFigureError(f"device table {self.name!r} has no device class {device_class!r}; its classes: "
                                     f"{', '.join(self.classes)}")
        return self.classes[device_class]

    def figure(self, device_class: str, name: str) -> TableFigure:
        """A class's figure, with its unit, condition and source.

        Raises
        ------
        MissingFigureError
            A class or a figure the table does not hold, named with the table.
        """
        figs = self.figures(device_class)
        if name not in figs:
            raise MissingFigureError(f"device table {self.name!r}, device class {device_class!r}: no figure {name!r}; it holds "
                                     f"{', '.join(figs)}")
        return figs[name]

    def value(self, device_class: str, name: str, polarity: str = "n") -> float:
        """A class's figure in its SI unit, for the n-channel device or (``polarity="p"``) the p-channel device.

        Raises
        ------
        MissingFigureError
            A class or a figure the table does not hold, named with the table.
        """
        return self.figure(device_class, name).at(polarity)

    # ------------------------------------------------------------------------------------------------------------- JSON form

    def to_dict(self) -> dict:
        """The table's JSON form, the published format: ``format``, ``name``, ``description``, ``classes`` and, where it has
        them, ``references`` and ``provenance``."""
        out = {"format": self.format, "name": self.name, "description": self.description,
               "classes": {c: {n: f.to_dict() for n, f in figs.items()} for c, figs in self.classes.items()}}
        if self.references:
            out["references"] = dict(self.references)
        if self.provenance:
            out["provenance"] = dict(self.provenance)
        return out

    def digest(self) -> str:
        """The first 16 hex digits of the SHA-256 of the table's JSON form, its keys sorted and no spaces: two tables that hold the
        same figures, words and provenance have one digest, whatever file they came from or the order its keys were written in.

        Examples
        --------
        >>> t = DeviceTable("mine", "one figure", {"core": {"v_dd": TableFigure(0.8, "V", "the supply", "guess: usual")}})
        >>> len(t.digest()), t.digest() == DeviceTable.from_dict(t.to_dict()).digest()
        (16, True)
        """
        text = json.dumps(self.to_dict(), sort_keys=True, separators=(",", ":"), ensure_ascii=True)
        return hashlib.sha256(text.encode("ascii")).hexdigest()[:16]

    @classmethod
    def from_dict(cls, data: Mapping) -> DeviceTable:
        """A table from its JSON form (as :meth:`to_dict` gives it, or as read from a file).

        Raises
        ------
        DeviceTableError
            A form that is not a valid table: every problem listed.
        """
        from linkelf.devices.checks import table_problems

        found = table_problems(data)
        if found:
            name = data.get("name", "?") if isinstance(data, Mapping) else "?"
            raise DeviceTableError(f"device table {name!r} is not valid", found)
        classes = {c: {n: TableFigure(float(f["value"]), f["unit"], f["condition"], f["source"],
                                      None if f.get("value_p") is None else float(f["value_p"])) for n, f in figs.items()}
                   for c, figs in data["classes"].items()}
        return cls(data["name"], data["description"], classes, dict(data.get("references", {})), int(data["format"]),
                   provenance=dict(data.get("provenance", {})))

    def to_json(self, path: str | Path | None = None) -> str:
        """The table's JSON text (ASCII, one space of indent, ending with a newline); written to ``path`` too when one is given."""
        text = json.dumps(self.to_dict(), indent=1, ensure_ascii=True) + "\n"
        if path is not None:
            Path(path).write_text(text, encoding="utf-8")
        return text

    @classmethod
    def from_json(cls, text: str) -> DeviceTable:
        """A table from its JSON text (``NaN`` and ``Infinity`` refused).

        Raises
        ------
        DeviceTableError
            Text that is not JSON, or not a valid table.
        """
        return cls.from_dict(_read_json(text))


def _refuse_constant(name: str):
    raise ValueError(f"{name} is not a number a device table holds")


def _read_json(text: str) -> dict:
    """JSON text read as a table's form: ``NaN``, ``Infinity`` and ``-Infinity`` refused (JSON has none; Python's reader would
    take them).

    Raises
    ------
    DeviceTableError
        Text that is not JSON, or one of those constants.
    """
    try:
        data = json.loads(text, parse_constant=_refuse_constant)
    except ValueError as exc:                                        # json.JSONDecodeError is one
        raise DeviceTableError(f"not a device table's JSON: {exc}") from None
    if not isinstance(data, dict):
        raise DeviceTableError("not a device table's JSON: the top level is not an object")
    return data
