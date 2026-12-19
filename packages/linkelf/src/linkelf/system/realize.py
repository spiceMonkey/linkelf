"""The realization pass: the circuits below a design's system level, block by block or in co-designed groups.

The system level is unchanged: each block keeps its own rows (a TIA its transimpedance, bandwidth and shape; an ESD network its
damping; a photodiode its responsivity, capacitance and bandwidth). Below it, each block's topology reaches its circuit through its
contract: ``from_response`` (the closed form) for a block realized alone, and for a group, ``free_variables()`` (what its
closed form leaves free, with bounds whose sources are profile rows) and ``realize(values)`` (the circuit at those values). The pass
runs before :func:`~linkelf.system.config.configure`; no engine imports it.

- A block in no group realizes alone, from its response with the exact admittance its neighbours put at its port as its loading.
- A **group** (:class:`Group`) is data in a design's profile: its members in signal order, the blocks on either side of its span
  (its stated boundaries) and an objective. The pieces inside its span that are not members are fixed two-ports. The design gives the
  pass each member's free variables and one evaluation, which realizes every member at a set of values, reduces the span exactly
  (the two-ports cascaded, the Norton equivalent at each active port) and returns the objective with what each member misses of its
  own specification. :func:`realize_group` solves for the objective and hands each member its values; a member that misses its
  specification at the solved point is refused with its reason (:class:`GroupRefused`): the solver never overrides a member's
  specification, which is never among the free variables.
- :func:`declare_groups` refuses groups that overlap (a block in two groups, or two spans that cross), that are open-ended (a
  boundary not stated, or not the block next to the span) or whose members are out of order.
- A group of one member realizes it alone: nothing is co-designed with one block, so the pass gives what the block's own
  ``realize({})`` gives (its closed form), to the bit.

The solve is deterministic: Powell's method (:func:`scipy.optimize.minimize`) from a few of the seeds (each member's closed form),
the caller's starts and a fixed Sobol spread, taken by rank and kept apart by :data:`START_SPACING` (:func:`spread_starts`), on the
variables mapped to [0, 1] (logarithmically where a variable spans a factor of 4 or more), whole-number variables taken at their
nearest value, a point that misses a specification penalized by how far it misses (each member's measure), a point no circuit gives
taken as the worst.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Callable, Mapping, NamedTuple

import numpy as np

from linkelf.core.signal.analog.circuit_contract import UnrealizableResponse

__all__ = ["Group", "GroupDeclarationError", "GroupRefused", "Evaluation", "GroupRealization", "Search", "declare_groups",
           "realize_group", "spread_starts", "OBJECTIVES", "START_SPACING"]

#: the least distance between two of :func:`realize_group`'s Powell starts on the [0, 1] map, as the root mean square of the
#: coordinates' differences (the solver fix): the ranked points within it of a start already taken are skipped, so the starts
#: spread across basins (a solve's best few by rank alone crowd one basin and miss a better one beside it). Its value is set by a
#: rule, not fitted to a case: half the root mean square distance between two points drawn uniformly in the box, whose square is
#: 1/6 per coordinate, so sqrt(1/6) / 2 = 0.204 whatever the number of variables (the box's own diagonal is 1 on this measure):
#: two starts nearer than half the typical spacing of random points share a neighbourhood
START_SPACING = 0.5 * math.sqrt(1.0 / 6.0)

#: the objectives a group may name: what its evaluation returns as the figure to make least
OBJECTIVES = {"least_optical_noise": "the receive front end's output noise referred to the optical input, W RMS",
              "least_value": "the evaluation's own figure (a test's)"}


class GroupDeclarationError(ValueError):
    """Groups that overlap, are open-ended or name what the design does not have."""


class GroupRefused(UnrealizableResponse):
    """A group whose solved point leaves a member's specification unmet: the reasons, by member, and the point."""

    def __init__(self, message: str, reasons: tuple = (), values: Mapping | None = None):
        super().__init__(message)
        self.reasons = tuple(reasons)
        self.values = dict(values or {})


@dataclass(frozen=True)
class Group:
    """A co-designed group: data in a design's profile.

    Parameters
    ----------
    name : str
    members : tuple of str
        The blocks it realizes together, in signal order.
    objective : str
        One of :data:`OBJECTIVES`.
    before, after : str
        The stated boundaries: the block just before its span and the one just after it.

    Examples
    --------
    >>> g = Group("rx_front", ("pd", "rx_esd", "tia"), "least_optical_noise", before="plant", after="ac")
    >>> g.members
    ('pd', 'rx_esd', 'tia')
    """

    name: str
    members: tuple
    objective: str
    before: str | None = None
    after: str | None = None

    def __post_init__(self):
        object.__setattr__(self, "members", tuple(str(m) for m in self.members))
        if not self.members:
            raise GroupDeclarationError(f"group {self.name!r} has no members")
        if len(set(self.members)) != len(self.members):
            raise GroupDeclarationError(f"group {self.name!r} names a member twice: {self.members}")
        if self.objective not in OBJECTIVES:
            raise GroupDeclarationError(f"group {self.name!r}: the objective is one of {sorted(OBJECTIVES)}, not {self.objective!r}")

    @classmethod
    def from_row(cls, row) -> "Group":
        """A group from a profile row's value, ``(name, members, objective, before, after)``."""
        name, members, objective, before, after = row
        return cls(str(name), tuple(members), str(objective), before, after)


def declare_groups(groups, order) -> tuple:
    """``groups`` checked against the blocks' signal ``order``.

    Raises
    ------
    GroupDeclarationError
        A member not in ``order``, members out of order, a boundary not stated or not the block next to the span (open-ended), a
        block in two groups or two spans that cross (overlapping), two groups of one name.

    Examples
    --------
    >>> order = ("plant", "pd", "bump", "rx_esd", "tia", "ac")
    >>> declare_groups([Group("g", ("pd", "rx_esd", "tia"), "least_value", "plant", "ac")], order)[0].name
    'g'
    >>> declare_groups([Group("g", ("pd", "tia"), "least_value", "plant", None)], order)
    Traceback (most recent call last):
    ...
    linkelf.system.realize.GroupDeclarationError: group 'g' is open-ended: it states no block after its span (the block after it is 'ac')
    """
    order = tuple(order)
    index = {b: i for i, b in enumerate(order)}
    spans, seen, names = [], {}, set()
    out = []
    for g in groups:
        g = g if isinstance(g, Group) else Group.from_row(g)
        if g.name in names:
            raise GroupDeclarationError(f"two groups are named {g.name!r}")
        names.add(g.name)
        missing = [m for m in g.members if m not in index]
        if missing:
            raise GroupDeclarationError(f"group {g.name!r} names blocks the design does not have: {missing}")
        idx = [index[m] for m in g.members]
        if idx != sorted(idx):
            raise GroupDeclarationError(f"group {g.name!r}'s members are not in signal order: {g.members}")
        lo, hi = idx[0], idx[-1]
        for side, stated, i in (("before", g.before, lo - 1), ("after", g.after, hi + 1)):
            actual = order[i] if 0 <= i < len(order) else None
            if stated is None:
                raise GroupDeclarationError(f"group {g.name!r} is open-ended: it states no block {side} its span (the block {side} "
                                            f"it is {actual!r})")
            if stated != actual:
                raise GroupDeclarationError(f"group {g.name!r} is open-ended: its boundary {side} its span is {stated!r}, but the "
                                            f"block there is {actual!r}")
        for m in g.members:
            if m in seen:
                raise GroupDeclarationError(f"block {m!r} is in two groups, {seen[m]!r} and {g.name!r}")
            seen[m] = g.name
        for other, (a, b) in spans:
            if not (hi < a or lo > b):
                raise GroupDeclarationError(f"groups {other!r} and {g.name!r} overlap: their spans share blocks")
        spans.append((g.name, (lo, hi)))
        out.append(g)
    return tuple(out)


class Evaluation(NamedTuple):
    """What a group's evaluation returns at a point.

    Attributes
    ----------
    objective : float
        The figure to make least.
    violations : tuple
        ``((member, reason, amount), ...)``: what each member misses of its specification, ``amount`` above 0 by how far.
    realized : dict
        Each member's realized circuit.
    figures : dict
        Anything the design reports beside it.
    """

    objective: float
    violations: tuple = ()
    realized: dict = {}
    figures: dict = {}


class GroupRealization(NamedTuple):
    """A group's solved point.

    Attributes
    ----------
    group : Group
    values : dict
        ``{member: {variable: value}}``.
    evaluation : Evaluation
        At the solved point.
    seed : Evaluation or None
        At the seeds (each member's closed form); None where the seeds give no circuit.
    evaluations : int
    variables : tuple
        ``((member, FreeVariable), ...)``.
    searches : tuple of Search
        Every Powell search the solve ran, the ranked starts' first and the polish's after, in order (a landscape with more than
        one basin shows as ends apart); empty for a group solved in closed form.
    """

    group: Group
    values: dict
    evaluation: Evaluation
    seed: Evaluation | None
    evaluations: int
    variables: tuple
    searches: tuple = ()


class Search(NamedTuple):
    """One Powell search of :func:`realize_group`.

    Attributes
    ----------
    kind : str
        ``"start"`` (from one of the group's own ranked candidates), ``"seed"`` (from one of the caller's seeds, on their own
        budget) or ``"polish"`` (fresh directions from the best end).
    start, end : dict
        ``{member: {variable: value}}``.
    start_cost, end_cost : float
        The search's cost there: the objective over the first realizable point's, plus the penalty of any miss (1e6 where no circuit
        gives the point).
    end_objective : float or None
        The objective at the end; None where no circuit gives it.
    end_met : bool
        Every member meets its specification at the end.
    """

    kind: str
    start: dict
    end: dict
    start_cost: float
    end_cost: float
    end_objective: float | None
    end_met: bool


@dataclass
class _Map:
    member: str
    var: object
    log: bool = field(init=False)

    def __post_init__(self):
        v = self.var
        self.log = v.low > 0 and v.high / v.low >= 4.0

    def to_u(self, x: float) -> float:
        v = self.var
        if v.high == v.low:
            return 0.0
        x = min(max(float(x), v.low), v.high)
        if self.log:
            return math.log(x / v.low) / math.log(v.high / v.low)
        return (x - v.low) / (v.high - v.low)

    def from_u(self, u: float) -> float:
        v = self.var
        u = min(max(float(u), 0.0), 1.0)
        x = v.low * (v.high / v.low) ** u if self.log else v.low + u * (v.high - v.low)
        return float(round(x)) if v.integer else float(x)


def realize_group(group: Group, variables: Mapping, evaluate: Callable[[dict], Evaluation], *, max_evaluations: int = 1500,
                  xtol: float = 1e-4, penalty: float = 100.0, start_points: int = 256, restarts: int = 6,
                  start_spacing: float = START_SPACING, starts: tuple = (), seeds: tuple = (), seed_restarts: int = 6,
                  polish: int = 3) -> GroupRealization:
    """Solve ``group`` for its objective.

    Parameters
    ----------
    group : Group
    variables : mapping
        ``{member: (FreeVariable, ...)}``, each member's free variables with their seeds and bounds.
    evaluate : callable
        ``evaluate({member: {variable: value}})`` -> :class:`Evaluation`; raises
        :class:`~linkelf.core.signal.analog.circuit_contract.UnrealizableResponse` (or :class:`ValueError`) where no circuit gives
        the point.
    max_evaluations : int, default 1500
        Each Powell search's limit.
    xtol : float, default 1e-4
        The step on the [0, 1] map at which a search stops.
    penalty : float, default 100
        The weight of a member's miss against the objective's ratio to the first realizable point's.
    start_points : int, default 256
        The points of an unscrambled Sobol sequence over the variables ranked beside the seeds (a fixed spread, so the solve stays
        deterministic; rounded up to a power of two).
    restarts : int, default 6
        Powell's method runs from this many starts, taken by rank and spread by ``start_spacing``; the best end is kept. Fewer run
        where fewer ranked points are realizable and spread.
    start_spacing : float, default :data:`START_SPACING`
        The least distance between two of Powell's starts on the [0, 1] map (the root mean square of the coordinates'
        differences, so between 0 and 1 whatever the number of variables): the ranked points are taken in order, each skipped that
        lies nearer than this to a start already taken, so the starts spread across basins rather than crowding the best-ranked
        one. 0 takes the best-ranked as they come.
    starts : tuple of mapping, default ()
        The caller's own starts, each ``{member: {variable: value}}`` (the rest at their seeds), ranked with the others.
    seeds : tuple of mapping, default ()
        Points from elsewhere (another design's solutions), each ``{member: {variable: value}}`` (the rest at their seeds, each
        value clipped into its bounds). They are ranked apart from the group's own candidates (its members' seeds, ``starts`` and
        the Sobol spread) and run on a budget of their own, ``seed_restarts`` Powell searches (kind ``"seed"``) spread among
        themselves by ``start_spacing``, after the ``restarts`` from the own candidates: a seed adds a search and never displaces
        one of the group's own, so a solve with seeds runs every search the solve without them runs.
    seed_restarts : int, default 6
        The most Powell searches from ``seeds``; fewer where fewer are realizable and spread. Each search's cost is in
        ``searches`` and ``evaluations``.
    polish : int, default 3
        At most this many more Powell searches from the best end, each with a fresh set of directions, while one lowers the cost
        by more than 1e-6 of it: a search whose directions have grown along one ridge stops short of a minimum a fresh set
        reaches.

    Returns
    -------
    GroupRealization

    Raises
    ------
    GroupRefused
        The solved point (or, for a group of one, the closed form) leaves a member's specification unmet; the reasons by member.

    Examples
    --------
    A toy group whose objective is least at x = 2, y = 3, each member's specification met everywhere:

    >>> from linkelf.core.signal.analog.circuit_contract import FreeVariable
    >>> g = Group("toy", ("a", "b"), "least_value", "s", "t")
    >>> var = {"a": (FreeVariable("x", 1.0, 0.0, 5.0),), "b": (FreeVariable("y", 1.0, 0.0, 5.0),)}
    >>> ev = lambda v: Evaluation((v["a"]["x"] - 2) ** 2 + (v["b"]["y"] - 3) ** 2 + 1.0)
    >>> r = realize_group(g, var, ev, xtol=1e-8)
    >>> round(r.values["a"]["x"], 5), round(r.values["b"]["y"], 5)
    (2.0, 3.0)
    """
    from scipy.optimize import minimize

    members = tuple(group.members)
    maps = [_Map(m, v) for m in members for v in variables.get(m, ())]
    if len(members) == 1 or not maps:
        point = {m: {} for m in members}
        ev = evaluate(point)
        _refuse_if_missed(group, ev, point)
        return GroupRealization(group, point, ev, ev, 1, tuple((mp.member, mp.var) for mp in maps))

    def decode(u) -> dict:
        out = {m: {} for m in members}
        for mp, x in zip(maps, u):
            out[mp.member][mp.var.name] = mp.from_u(x)
        return out

    seed_u = np.array([mp.to_u(mp.var.value) for mp in maps])
    try:
        seed = evaluate(decode(seed_u))
    except (UnrealizableResponse, ValueError):
        seed = None
    scale = abs(seed.objective) if seed is not None and math.isfinite(seed.objective) and seed.objective != 0 else None
    count = [0]
    cache, evs = {}, {}

    def cost(u) -> float:
        key = tuple(np.round(np.clip(u, 0.0, 1.0), 12))
        if key in cache:
            return cache[key]
        count[0] += 1
        try:
            ev = evaluate(decode(u))
        except (UnrealizableResponse, ValueError):
            cache[key] = 1e6
            return 1e6
        evs[key] = (float(ev.objective), not ev.violations)      # the figure and whether it meets, kept lean
        nonlocal scale
        if scale is None and math.isfinite(ev.objective) and ev.objective != 0:
            scale = abs(ev.objective)
        miss = sum(max(float(a), 0.0) for _, _, a in ev.violations)
        val = ev.objective / (scale or 1.0) + penalty * miss + (penalty if ev.violations else 0.0)
        cache[key] = float(val) if math.isfinite(val) else 1e6
        return cache[key]

    from scipy.stats import qmc

    def point_u(given):                         # a partial point (the rest at their seeds), clipped onto the map
        u = seed_u.copy()
        for k, mp in enumerate(maps):
            if mp.var.name in (given.get(mp.member) or {}):
                u[k] = mp.to_u(given[mp.member][mp.var.name])
        return u

    candidates = [seed_u] + [point_u(given) for given in starts or ()]      # the caller's own starts with the members' seeds
    if start_points > 0:                       # a fixed spread: an unscrambled Sobol sequence, so the solve stays deterministic
        candidates.extend(qmc.Sobol(len(maps), scramble=False).random_base2(int(math.ceil(math.log2(max(start_points, 2))))))

    def by_rank(points) -> list:
        out, seen = [], set()
        for u in sorted(points, key=cost):
            key = tuple(np.round(u, 9))
            if key not in seen:
                seen.add(key)
                out.append(u)
        return out

    ranked = by_rank(candidates)
    seeded = by_rank([point_u(given) for given in seeds or ()])    # the caller's seeds: ranked apart, on their own budget
    searches = []

    def search(kind: str, u0):
        res = minimize(cost, u0, method="Powell", bounds=[(0.0, 1.0)] * len(maps),
                       options={"xtol": xtol, "ftol": 1e-10, "maxfev": int(max_evaluations)})
        end = evs.get(tuple(np.round(np.clip(res.x, 0.0, 1.0), 12)))
        searches.append(Search(kind, decode(u0), decode(res.x), float(cost(u0)), float(cost(res.x)),
                               None if end is None else end[0], end is not None and end[1]))
        return res

    best_u = min([ranked[0], *seeded[:1]], key=cost)
    for u0 in spread_starts(ranked, max(int(restarts), 1), start_spacing, cost):   # Powell from each, the best end kept
        res = search("start", u0)
        best_u = min((best_u, res.x, u0), key=cost)
    for u0 in spread_starts(seeded, max(int(seed_restarts), 0), start_spacing, cost):   # then from the seeds, never instead
        res = search("seed", u0)
        best_u = min((best_u, res.x, u0), key=cost)
    for _ in range(max(int(polish), 0)):         # fresh directions from the best end while they lower the cost
        if cost(best_u) >= 1e6:
            break
        res = search("polish", best_u)
        if not cost(res.x) < cost(best_u) * (1.0 - 1e-6):
            break
        best_u = res.x
    point = decode(best_u)
    try:
        ev = evaluate(point)
    except (UnrealizableResponse, ValueError) as exc:
        raise GroupRefused(f"group {group.name!r}: no circuit at the solved point: {exc}", (), point) from exc
    _refuse_if_missed(group, ev, point)
    return GroupRealization(group, point, ev, seed, count[0], tuple((mp.member, mp.var) for mp in maps), tuple(searches))


def spread_starts(ranked, n: int, spacing: float, cost: Callable | None = None) -> list:
    """The starts taken from ``ranked`` (points on the [0, 1] map, best first): in rank order, each point skipped that lies nearer
    than ``spacing`` to one already taken (the root mean square of the coordinates' differences), until ``n`` are taken. With
    ``cost``, the points from the first whose cost is 1e6 or more (no circuit) on are not taken.

    Examples
    --------
    Two points crowd the best; the third, far off, is taken second:

    >>> import numpy as np
    >>> pts = [np.array([0.50, 0.50]), np.array([0.52, 0.50]), np.array([0.51, 0.49]), np.array([0.10, 0.90])]
    >>> [p.tolist() for p in spread_starts(pts, 2, 0.1)]
    [[0.5, 0.5], [0.1, 0.9]]
    >>> [p.tolist() for p in spread_starts(pts, 2, 0.0)]
    [[0.5, 0.5], [0.52, 0.5]]
    """
    taken: list = []
    for u in ranked:
        if len(taken) >= n:
            break
        if cost is not None and cost(u) >= 1e6:
            break
        u = np.asarray(u, dtype=float)
        if spacing > 0 and any(float(np.sqrt(np.mean((u - t) ** 2))) < spacing for t in taken):
            continue
        taken.append(u)
    return taken


def _refuse_if_missed(group: Group, ev: Evaluation, point: dict) -> None:
    if ev.violations:
        reasons = tuple((m, r) for m, r, _ in ev.violations)
        text = "; ".join(f"{m}: {r}" for m, r in reasons)
        raise GroupRefused(f"group {group.name!r}: a member misses its specification at the solved point: {text}", reasons, point)
