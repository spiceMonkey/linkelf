"""The settings a search may try, as data any engine or optimizer can read.

An :class:`Axis` is one knob with what it may take. A knob is *swept* when its values are listed, *solved* when a named
solver computes it for each candidate (``solved_by``), and *given* when one value is listed for a knob that is otherwise
solved (:meth:`SettingSpace.given`). A swept axis can be *relative* to a solved knob, as a sampling offset is to its
anchor, and a transmitter that moves with another is *tied* to it. A :class:`Constraint` is a joint rule on some axes.

:class:`SettingSpace` is the set of permitted settings, which a search must stay within: the Cartesian product of
the swept axes, less what the constraints refuse. It holds no order of search: the order of its points is the order of
its axes, and which of them to try, and when to stop, is an optimizer's.

A :class:`Scenario` is one of the cases a result has to hold over, such as a package case: values of knobs that no search varies. A
space lists them, and a run evaluates each.
"""

from __future__ import annotations

import hashlib
import itertools
import math
from dataclasses import dataclass, field, replace
from typing import Callable, Iterator, Mapping

import numpy as np

__all__ = ["Axis", "Constraint", "ColumnAtLeast", "PairAllowed", "SumAtMost", "Scenario", "SettingSpace", "SpaceConflict"]


class SpaceConflict(ValueError):
    """Limits that leave a setting no value."""


def _inside(values, lo, hi):
    tol = 1e-12 * max(1.0, abs(lo), abs(hi))
    return (values >= lo - tol) & (values <= hi + tol)


@dataclass(frozen=True)
class ColumnAtLeast:
    """A rule for :class:`Constraint`: a column of an axis of rows is not below a limit. A class, so a space can go to a worker process.

    Examples
    --------
    >>> ColumnAtLeast("tx.ffe_taps", 1, 0.6)({"tx.ffe_taps": [0.1, 0.7]})
    True
    """

    knob: str
    column: int
    limit: float

    def __call__(self, point) -> bool:
        return not point[self.knob][self.column] < self.limit


@dataclass(frozen=True)
class PairAllowed:
    """A rule for :class:`Constraint`: a table of allowed pairs, ``{(first, second): bool}``, read at two axes' values.

    Examples
    --------
    >>> PairAllowed("a", "b", {(1.0, 2.0): True})({"a": 1, "b": 2})
    True
    """

    first: str
    second: str
    pairs: Mapping[tuple[float, float], bool]

    def __call__(self, point) -> bool:
        return self.pairs[float(point[self.first]), float(point[self.second])]


@dataclass(frozen=True)
class SumAtMost:
    """A rule for :class:`Constraint`: the sum of some axes' values is not above a limit.

    Examples
    --------
    >>> SumAtMost(("a", "b"), 1.0)({"a": 0.25, "b": 1.0})
    False
    """

    knobs: tuple[str, ...]
    limit: float

    def __call__(self, point) -> bool:
        return not sum(point[k] for k in self.knobs) > self.limit


@dataclass(frozen=True, eq=False)
class Axis:
    """One knob and what it may take.

    Attributes
    ----------
    knob : str
        Its name, ``block.setting``.
    values : array_like, optional
        The listed values, or rows when one knob is many numbers. None: a range, or a solved knob.
    range : tuple of float, optional
        ``(lo, hi)``, for a knob with no list of values.
    tied : tuple of str
        Knobs that take the same value with it.
    solved_by : str, optional
        The name of the solver that computes it per candidate. Such a knob is not listed.
    relative_to : str, optional
        The solved knob its values are offsets from, so a value is not a setting until that knob is solved.
    source : str
        The parameter or limit it came from; a limit of this name applies to it.
    columns : tuple of str
        For an axis of rows: the name of each column, ``""`` for one no limit applies to. A limit of that name applies
        to the column.
    fixed : bool
        A limit cannot cut its values: one that excludes any of them is a conflict.
    """

    knob: str
    values: object = None
    range: tuple[float, float] | None = None
    tied: tuple[str, ...] = ()
    solved_by: str | None = None
    relative_to: str | None = None
    source: str = ""
    columns: tuple[str, ...] = ()
    fixed: bool = False

    def __post_init__(self):
        if self.values is not None and self.solved_by is not None:
            raise ValueError(f"{self.knob}: a knob is listed or solved, not both")

    @property
    def swept(self) -> bool:
        """Whether its values are listed."""
        return self.values is not None

    def __len__(self):
        return 0 if self.values is None else len(self.values)

    def _keep(self, limits):
        """Which values ``limits`` keep, or None when none applies."""
        values = self.values if isinstance(self.values, np.ndarray) else None
        if values is None or values.dtype == object:
            return None
        keep = None
        for name, column in ((self.source, values), (self.knob, values)) if not self.columns else \
                ((name, values[:, k]) for k, name in enumerate(self.columns)):
            if name.lower() in limits:
                inside = _inside(column, *limits[name.lower()])
                keep = inside if keep is None else keep & inside
        return keep

    def _within(self, limits, name):
        """This axis with ``limits`` applied; ``name`` is the limit's, for the conflict."""
        if self.values is None:
            limit = limits.get(self.source.lower(), limits.get(self.knob.lower()))
            if limit is None or self.range is None:
                return self
            lo, hi = max(self.range[0], limit[0]), min(self.range[1], limit[1])
            if lo > hi:
                raise SpaceConflict(f"{name}: limit {limit[0]:g}..{limit[1]:g} leaves {self.knob} empty")
            return replace(self, range=(lo, hi))
        keep = self._keep(limits)
        if keep is None or bool(np.all(keep)):
            return self
        if self.fixed:
            raise SpaceConflict(f"{name}: a limit excludes a value of {self.knob}, which limits cannot cut")
        if not bool(np.any(keep)):
            raise SpaceConflict(f"{name}: limits exclude every value of {self.knob}")
        return replace(self, values=self.values[keep])


@dataclass(frozen=True, eq=False)
class Constraint:
    """A joint rule on some axes: G_Qual bands, c(0), a limit on a sum of gains.

    Attributes
    ----------
    name : str
    knobs : tuple of str
        The axes it reads.
    rule : callable
        ``rule(point)``, on a mapping of ``knobs`` to values: whether the point is allowed.
    source : str
        The parameters it came from.
    after_apply : bool
        A walk applies a setting this rule refuses before it refuses it, so what applying does is done and stays. The
        setting is not a point of the space either way; :meth:`SettingSpace.allowed` can tell the two kinds apart.
    values : mapping
        The numbers behind the rule, by the name of the parameter each came from. A rule is a function of a point, so this is how
        the numbers stay readable.
    """

    name: str
    knobs: tuple[str, ...]
    rule: Callable[[Mapping[str, object]], bool]
    source: str = ""
    after_apply: bool = False
    values: Mapping[str, object] = field(default_factory=dict)

    def allows(self, point) -> bool:
        return bool(self.rule(point))


@dataclass(frozen=True)
class Scenario:
    """One case a result has to hold over.

    Attributes
    ----------
    name : str
    settings : mapping
        Keys ``"block.knob"``, for :meth:`Link.with_settings <linkelf.blocks.link.Link.with_settings>`.

    Examples
    --------
    >>> Scenario("package case 2", {"channel.package_case": 1}).name
    'package case 2'
    """

    name: str
    settings: Mapping[str, object]


@dataclass(frozen=True, eq=False)
class SettingSpace:
    """The permitted settings: the product of the swept axes, less what the constraints refuse.

    A point with a relative axis is not a setting until its anchor is solved, so :meth:`points`, :meth:`indices` and
    :meth:`count` leave relative axes out unless ``relative=True``.

    Examples
    --------
    >>> space = SettingSpace((Axis("ctle.gain", values=np.array([0.0, 1.0, 2.0])), Axis("tx.c1", values=np.array([0.0, 0.1])),
    ...                       Axis("ctle.taps", solved_by="mmse")),
    ...                      (Constraint("sum", ("ctle.gain", "tx.c1"), lambda p: p["ctle.gain"] + p["tx.c1"] < 2.0),))
    >>> space.count(), list(space.indices())
    (4, [(0, 0), (0, 1), (1, 0), (1, 1)])
    >>> space.narrow({"ctle.gain": (0.5, 2.0)}).count()
    2
    """

    axes: tuple[Axis, ...]
    constraints: tuple[Constraint, ...] = ()
    scenarios: tuple[Scenario, ...] = ()

    def __post_init__(self):
        knobs = [a.knob for a in self.axes]
        if len(set(knobs)) != len(knobs):
            raise ValueError(f"an axis is listed twice: {knobs}")
        for a in self.axes:
            if a.relative_to is not None and a.relative_to not in knobs:
                raise ValueError(f"{a.knob} is relative to {a.relative_to}, which is no axis")
        swept = {a.knob for a in self.axes if a.swept}
        for c in self.constraints:
            if not set(c.knobs) <= swept:
                raise ValueError(f"{c.name} reads {c.knobs}, which are not all swept axes")

    def axis(self, knob) -> Axis:
        """The axis of ``knob``."""
        for a in self.axes:
            if a.knob == knob:
                return a
        raise KeyError(knob)

    def _swept(self, relative):
        return tuple(a for a in self.axes if a.swept and (relative or a.relative_to is None))

    @staticmethod
    def _positions(axes, constraints):
        """Positions on ``axes`` that ``constraints`` allow, in product order."""
        combos = itertools.product(*(range(len(a)) for a in axes))
        if not constraints:
            return list(combos)
        out = []
        for at in combos:
            point = {a.knob: a.values[i] for a, i in zip(axes, at)}
            if all(c.allows(point) for c in constraints):
                out.append(at)
        return out

    def allowed(self, *knobs, after_apply=True) -> list[tuple[int, ...]]:
        """Positions on ``knobs``, in product order, that the constraints on those knobs alone allow.

        ``after_apply=False`` leaves out the constraints that act after a setting is applied, which gives the settings a
        walk applies; with them, the settings it evaluates.
        """
        axes = tuple(self.axis(k) for k in knobs)
        rules = tuple(c for c in self.constraints if set(c.knobs) <= set(knobs) and (after_apply or not c.after_apply))
        return self._positions(axes, rules)

    def _lists(self, relative):
        """The swept axes cut into runs that the constraints join, and each run's allowed positions. The product of
        the lists, in order, is the space: nothing is enumerated beyond one run."""
        axes = self._swept(relative)
        where = {a.knob: i for i, a in enumerate(axes)}
        rules = [c for c in self.constraints if set(c.knobs) <= set(where)]
        ends = list(range(len(axes)))                                     # ends[i]: the last axis i's run reaches
        for c in rules:
            at = [where[k] for k in c.knobs]
            for i in range(min(at), max(at)):
                ends[i] = max(ends[i], max(at))
        lists, i = [], 0
        while i < len(axes):
            stop = i
            while stop < ends[stop]:
                stop = ends[stop]
            run = axes[i: stop + 1]
            knobs = {a.knob for a in run}
            lists.append(self._positions(run, tuple(c for c in rules if set(c.knobs) <= knobs)))
            i = stop + 1
        return lists

    def indices(self, *, relative=False) -> Iterator[tuple[int, ...]]:
        """The position on each swept axis of every point, in axis order."""
        for combo in itertools.product(*self._lists(relative)):
            yield tuple(itertools.chain.from_iterable(combo))

    def points(self, *, relative=False) -> Iterator[Mapping[str, object]]:
        """Every point: swept knobs to values, in axis order, with the knobs tied to them."""
        axes = self._swept(relative)
        for at in self.indices(relative=relative):
            point = {}
            for a, i in zip(axes, at):
                point[a.knob] = a.values[i]
                for t in a.tied:
                    point[t] = a.values[i]
            yield point

    def count(self, *, relative=False) -> int:
        """How many points there are, without enumerating them."""
        return math.prod(len(p) for p in self._lists(relative))

    def narrow(self, limits) -> "SettingSpace":
        """This space within ``limits``, ``{name: (lo, hi)}``: each axis keeps its listed values inside them.

        A name is an axis's ``source``, its knob or one of its ``columns``, in any case; a name no axis has does
        not apply here.

        Raises
        ------
        SpaceConflict
            A limit leaves an axis no value, or excludes a value of an axis that limits cannot cut, or the
            constraints leave nothing of what the limits kept.
        """
        lookup = {k.lower(): tuple(v) for k, v in limits.items()}
        out = replace(self, axes=tuple(a._within(lookup, ", ".join(limits)) for a in self.axes))
        if self.count() and not out.count():
            raise SpaceConflict(f"{', '.join(limits)}: the constraints refuse everything the limits keep")
        return out

    def given(self, knob, value) -> "SettingSpace":
        """This space with ``knob`` given: one listed value, whether it was swept or solved."""
        axes = tuple(replace(a, values=(value,), solved_by=None) if a.knob == knob else a for a in self.axes)
        self.axis(knob)
        return replace(self, axes=axes)

    def digest(self) -> str:
        """A hash of what the space permits: two spaces with one digest walk the same points.

        Holds each axis's fields and values, each constraint's name and what it allows on its own axes, and the scenarios."""
        h = hashlib.sha256()
        for a in self.axes:
            h.update(repr((a.knob, a.range, a.tied, a.solved_by, a.relative_to, a.source, a.columns, a.fixed)).encode())
            if isinstance(a.values, np.ndarray) and a.values.dtype != object:
                h.update(repr(a.values.shape).encode())
                h.update(a.values.tobytes())
            elif a.values is not None:
                h.update(repr(a.values).encode())
        for c in self.constraints:
            h.update(repr((c.name, c.knobs, c.after_apply)).encode())
            h.update(repr(self._positions(tuple(self.axis(k) for k in c.knobs), (c,))).encode())
        for s in self.scenarios:
            h.update(repr((s.name, sorted(s.settings.items()))).encode())
        return h.hexdigest()[:24]
