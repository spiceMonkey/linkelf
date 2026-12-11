"""A cable assembly's channel set against its type: the crosstalk paths a COM run takes, counted against those its type calls for.

A COM run takes whatever crosstalk files its sheet or its caller lists. IEEE Std 802.3ck-2022 162.11.7.2 computes a cable assembly's
COM with the near-end paths k = 1 to n and the far-end paths k = 1 to n, n the numbers of Table 162-22 for the cable assembly type;
P802.3dj D3.3 179.11.4.2.2 gives them by Table 179-25 (:mod:`linkelf.profiles.cable_assemblies`). :func:`check_crosstalk_paths`
reports, for a victim at one end of a type, the NEXT and FEXT counts the table calls for, the counts the set has, where the paths come
from plug by plug, and a verdict:

- **fewer paths than the table: not proven**. The clause's COM includes every path of its count; a set with fewer is
  incomplete evidence: a COM run on it leaves out crosstalk the clause includes, so it proves no pass (it can read higher than the
  clause's COM), and it does not show that the cable assembly fails either. The notes name the missing counts.
- **more paths than the table: a note on a pass.** The set holds the paths the clause takes and others; the clause's COM takes n of
  them (k = 1 to n), so the run that is the clause's takes those n. A run on the whole set adds crosstalk the clause's COM does not
  take, which adds noise: the note says how many are extra and that the clause's COM is the run on its n.
- **the same count: a pass** of the set's count. The check counts paths; which aggressor each file is, and whether it was measured
  as the clause says, is the file's.

The check proves no fail: a count can only be met or short. A type the PMD does not define is refused.

A set has exactly one signal path (THRU, the victim's, Equation (162-25)); none or several is refused, as is a noise path a sheet
that calibrates a receiver takes (not crosstalk: it is counted apart and noted). The victim's end is given by its connector
(``victim=``), and may be left out only where both ends give the same counts.

**The far end of a breakout.** For a victim at the end with one plug, the far end's several plugs are read once, by their connector
(the table's FEXT column names a connector, not a number of plugs): the table's count is every far-end transmitter in the cable less
the victim's own signal, which the result shows plug by plug (:func:`~linkelf.profiles.cable_assemblies.crosstalk_origin`): the
victim's own lane's plug gives its lane partners and each other plug its lanes. For a victim at a plug of a breakout the far end is
the one plug at the other end.

A channel set is read from a :class:`~linkelf.system.reference.ChannelFiles` (a run's files), the channel list of
:func:`~linkelf.io.com_channels.channel_file_set` (a COM command line's), a link built from a sheet (its crosstalk aggressor paths,
:class:`~linkelf.blocks.link.Link`, a :class:`~linkelf.system.config.ConfiguredLink`, a :class:`~linkelf.system.run.SystemResult` or a
compliance report's ``MarginRun``), or a :class:`ChannelSet` (:func:`channel_set`). :func:`matching_types` lists the types (and victim
ends) a set's counts equal.

A module of its own, not :mod:`linkelf.system.electrical_checks`: that module's checks read S-parameter measurements in a clause's
reference (about 1,200 lines of that machinery); this one counts the channels of a set and reads no measurement.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Mapping

from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.profiles.cable_assemblies import (CableAssemblyType, cable_assemblies_profile, cable_assembly_type, cable_assembly_types,
                                               crosstalk_origin, crosstalk_paths, printed_table)

__all__ = ["VERDICTS", "ChannelSet", "PathCount", "CrosstalkPathCheck", "channel_set", "check_crosstalk_paths", "matching_types"]

#: the check's verdicts: a short count is not proven, never a fail
VERDICTS = ("pass", "not proven")


@dataclass(frozen=True)
class ChannelSet:
    """A COM run's channels by role: ``thru`` (the victim's signal path), ``next`` and ``fext`` (crosstalk paths), ``noise`` (a
    noise path, not crosstalk), each a tuple of names (files or a link's paths), and ``source`` (what they were read from)."""

    thru: tuple = ()
    next: tuple = ()
    fext: tuple = ()
    noise: tuple = ()
    source: str = ""


def _names(xs) -> tuple:
    return tuple(Path(x).name if isinstance(x, (str, Path)) else str(x) for x in xs)


def _from_link(link, source: str) -> ChannelSet:
    agg = list(getattr(link, "aggressors", ()))
    return ChannelSet(("through",), tuple(a.name for a in agg if a.kind == "next"), tuple(a.name for a in agg if a.kind == "fext"), (),
                      source)


def channel_set(channels) -> ChannelSet:
    """A channel set from what a run takes (the module's notes).

    Parameters
    ----------
    channels : ChannelSet, ChannelFiles, sequence of mapping, Link, ConfiguredLink, SystemResult or MarginRun
        A sequence of mappings is :func:`~linkelf.io.com_channels.channel_file_set`'s list (each with ``"type"`` ``"THRU"``,
        ``"FEXT"``, ``"NEXT"`` or ``"NOISE"``).

    Raises
    ------
    TypeError
        Something else.
    ValueError
        A channel of an unknown role; a run that keeps no link.

    Examples
    --------
    >>> from linkelf.system.reference import ChannelFiles
    >>> s = channel_set(ChannelFiles("a/THRU.s4p", fext=["a/FEXT1.s4p", "a/FEXT2.s4p"]))
    >>> s.thru, len(s.next), s.fext
    (('THRU.s4p',), 0, ('FEXT1.s4p', 'FEXT2.s4p'))
    """
    from linkelf.blocks.link import Link
    from linkelf.system.config import ConfiguredLink
    from linkelf.system.reference import ChannelFiles
    from linkelf.system.run import SystemResult

    if isinstance(channels, ChannelSet):
        return channels
    if isinstance(channels, ChannelFiles):
        thru = _names([channels.thru]) if channels.thru not in (None, "") else ()
        return ChannelSet(thru, _names(channels.next), _names(channels.fext), (), "channel files")
    if type(channels).__name__ == "MarginRun":           # the compliance report's (it imports this module)
        channels = channels.result
    if isinstance(channels, SystemResult):
        if channels.link is None:
            raise ValueError("the run keeps no link: give its channel files")
        channels = channels.link
    if isinstance(channels, ConfiguredLink):
        return _from_link(channels.link, "a configured link's crosstalk paths")
    if isinstance(channels, Link):
        return _from_link(channels, "a link's crosstalk paths")
    if isinstance(channels, (list, tuple)) and all(isinstance(c, Mapping) for c in channels):
        by = {"THRU": [], "NEXT": [], "FEXT": [], "NOISE": []}
        for c in channels:
            role = str(c.get("type", "")).upper()
            if role not in by:
                raise ValueError(f"a channel of role {c.get('type')!r}: the roles are {list(by)}")
            by[role].append(c.get("filename", c.get("base", "")))
        return ChannelSet(_names(by["THRU"]), _names(by["NEXT"]), _names(by["FEXT"]), _names(by["NOISE"]), "a COM channel list")
    raise TypeError(f"no channel set in a {type(channels).__name__}: give ChannelFiles, a COM channel list, a link or a run")


@dataclass(frozen=True)
class PathCount:
    """One kind of crosstalk path, counted: ``kind`` (``"next"`` or ``"fext"``), ``called_for`` (the table's), ``given`` (the set's),
    ``margin`` (given less called for), ``passed`` (given at least called for: the count is met), ``note`` (more than called for:
    what that means; fewer: the missing count), ``origin`` (:class:`~linkelf.profiles.cable_assemblies.PlugShare` per plug) and
    ``source``; :attr:`verdict`."""

    kind: str
    called_for: int
    given: int
    margin: int
    passed: bool
    note: str
    origin: tuple
    source: str

    @property
    def verdict(self) -> str:
        """``"pass"`` where the count is met, ``"not proven"`` where the set is short of it."""
        return "pass" if self.passed else "not proven"


@dataclass(frozen=True)
class CrosstalkPathCheck:
    """What :func:`check_crosstalk_paths` finds.

    Attributes
    ----------
    profile : str
        The cable assemblies profile.
    cable_type : CableAssemblyType
    victim, other : str
        The connectors at the victim's end and at the other end.
    other_plugs : int
        The plugs at the other end (several: the far end of a breakout, read once).
    channels : ChannelSet
    next, fext : PathCount
    verdict : str
        ``"pass"`` (both counts met) or ``"not proven"`` (a count short: incomplete evidence) (:data:`VERDICTS`).
    notes : tuple of str
    rules : mapping
        The verdict's rules and their sources.
    """

    profile: str
    cable_type: CableAssemblyType
    victim: str
    other: str
    other_plugs: int
    channels: ChannelSet
    next: PathCount
    fext: PathCount
    verdict: str
    notes: tuple
    rules: Mapping

    @property
    def passed(self) -> bool:
        """Both counts met (a short count is not proven, never a fail)."""
        return self.verdict == "pass"

    @property
    def counts(self) -> tuple:
        return self.next, self.fext


def _rules(p: Profile, table: str) -> dict:
    src = f"{p.value('document')} {printed_table(p, table).subclause}"
    return {"fewer": f"not proven: the clause's COM takes every path of {table}'s count for the type ({src}); a set "
                     "with fewer is incomplete evidence: a COM run on it leaves out crosstalk the clause includes, so it proves no pass "
                     "(it can read higher than the clause's), and it does not show that the cable assembly fails either",
            "more": f"a note: the set holds the paths {table} calls for and more; the clause's COM takes that many of them, so its run is "
                    "the one on those, and a run on the whole set adds crosstalk the clause's does not take",
            "same": "a pass of the count; which aggressor each file is, and how it was measured, is the file's",
            "far_end": ("a breakout's far end is read once, by its plugs' connector: the table's count is every far-end transmitter in the "
                        "cable less the victim's own signal (shown plug by plug)")}


def _resolve(p: Profile, cable_type, pmd, one_end, other_end) -> CableAssemblyType:
    if cable_type is not None:
        if pmd is not None or one_end is not None or other_end is not None:
            raise ValueError("give a cable assembly type, or its PMD and two ends, not both")
        if not isinstance(cable_type, CableAssemblyType):
            raise TypeError(f"a cable assembly type is a CableAssemblyType, not {type(cable_type).__name__}")
        if cable_type.profile != p.name:
            raise ValueError(f"{cable_type.label} is a type of {cable_type.profile}, not of {p.name}")
        # a type made by hand is held to the clause's tables as one resolved from its ends is
        again = cable_assembly_type(p, cable_type.pmd, (cable_type.one_end, cable_type.one_end_plugs),
                                    (cable_type.other_end, cable_type.other_end_plugs))
        if (again.supportable_pmds, again.table, again.row) != (cable_type.supportable_pmds, cable_type.table, cable_type.row):
            raise ValueError(f"{cable_type.label} is not the clause's: {again.table or 'an unlisted combination'} row {again.row} "
                             f"supports {again.supportable_pmds} PMDs")
        return cable_type
    if pmd is None or one_end is None or other_end is None:
        raise ValueError("give a cable assembly type, or its PMD and two ends")
    return cable_assembly_type(p, pmd, one_end, other_end)


def _victim(p: Profile, t: CableAssemblyType, victim) -> str:
    ends = (t.one_end, t.other_end)
    if victim is not None:
        return victim                       # an end the type does not have is refused by the type (end_opposite)
    both = {(x.next, x.fext) for x in (crosstalk_paths(p, a, b) for a, b in (ends, ends[::-1]))}
    if len(both) > 1 or t.one_end_plugs != t.other_end_plugs:
        raise ValueError(f"{t.label}: the paths depend on which end the victim is at: give victim= ({t.one_end} or {t.other_end})")
    return t.one_end


def _count(kind: str, called: int, given: int, origin, source: str, table: str) -> PathCount:
    note = ""
    if given > called:
        note = (f"{given - called} more {kind.upper()} paths than {table} calls for ({called}): the clause's COM takes {called} of them; "
                "a run on the whole set adds crosstalk the clause's does not take")
    elif given < called:
        note = f"{called - given} fewer {kind.upper()} paths than {table} calls for ({called}; the set has {given})"
    return PathCount(kind, int(called), int(given), int(given - called), bool(given >= called), note, tuple(origin), source)


def check_crosstalk_paths(channels, profile, cable_type: CableAssemblyType | None = None, *, pmd: str | None = None, one_end=None,
                          other_end=None, victim: str | None = None) -> CrosstalkPathCheck:
    """A channel set's crosstalk paths against those its cable assembly type calls for (the module's notes).

    Parameters
    ----------
    channels
        The channel set (:func:`channel_set`).
    profile : Profile or str
        A cable assemblies profile (:mod:`linkelf.profiles.cable_assemblies`).
    cable_type : CableAssemblyType, optional
        The type (:func:`~linkelf.profiles.cable_assemblies.cable_assembly_types`); or give ``pmd``, ``one_end`` and ``other_end``
        (:func:`~linkelf.profiles.cable_assemblies.cable_assembly_type`).
    pmd : str, optional
    one_end, other_end : str or (str, int), optional
    victim : str, optional
        The connector at the victim's end; needed where the two ends give different counts.

    Returns
    -------
    CrosstalkPathCheck

    Raises
    ------
    ValueError
        A type of another clause, or one the PMD does not define (a connector it does not specify, a type of another PMD's table);
        a type and its ends both given, or neither; a victim end the type does not have, or none where the ends differ; a set with
        no signal path or several.
    TypeError
        A channel set of an unknown form.
    ProfileConflict
        The table's counts and the plug-by-plug shares of the connectors' lanes disagree (none of the clauses' types).

    Examples
    --------
    >>> from linkelf.system.reference import ChannelFiles
    >>> files = ChannelFiles("THRU.s4p", fext=["F1.s4p", "F2.s4p", "F3.s4p"], next=["N1.s4p", "N2.s4p", "N3.s4p", "N4.s4p"])
    >>> c = check_crosstalk_paths(files, "802.3ck-2022-162-CR", pmd="100GBASE-CR1", one_end="QSFP112", other_end="QSFP112")
    >>> c.verdict, (c.next.called_for, c.next.given), (c.fext.called_for, c.fext.given)
    ('pass', (4, 4), (3, 3))
    >>> b = check_crosstalk_paths(files, "802.3ck-2022-162-CR", pmd="100GBASE-CR1", one_end="QSFP112", other_end=("SFP112", 4),
    ...                           victim="SFP112")
    >>> b.verdict, b.next.called_for, b.next.note[:30], b.fext.called_for
    ('pass', 1, '3 more NEXT paths than Table 1', 3)

    The signal path alone: the type's one NEXT path missing, not proven (a COM on it proves neither a pass nor a fail):

    >>> s = check_crosstalk_paths(ChannelFiles("THRU.s4p"), "802.3ck-2022-162-CR", pmd="100GBASE-CR1", one_end="SFP112",
    ...                           other_end="SFP112")
    >>> s.verdict, s.next.verdict, s.notes[0]
    ('not proven', 'not proven', '1 fewer NEXT paths than Table 162-22 calls for (1; the set has 0)')
    """
    p = cable_assemblies_profile(profile) if isinstance(profile, str) else profile
    if not isinstance(p, Profile):
        raise TypeError("give a cable assemblies profile or its name")
    t = _resolve(p, cable_type, pmd, one_end, other_end)
    s = channel_set(channels)
    if len(s.thru) != 1:
        raise ValueError(f"a channel set of one victim has one signal path (THRU); this one has {len(s.thru)}")
    v = _victim(p, t, victim)
    other, other_plugs = t.end_opposite(v)
    table = crosstalk_paths(p, v, other)
    nxt_origin, fxt_origin = crosstalk_origin(p, t, v)
    shown = (sum(s.total for s in nxt_origin), sum(s.total for s in fxt_origin))
    if shown != (table.next, table.fext):
        raise ProfileConflict(f"{table.table} gives NEXT {table.next} and FEXT {table.fext} for a {v} victim with {other} at the other end; "
                              f"the connectors' lanes give {shown[0]} and {shown[1]} for {t.label}: the table and the lanes disagree")
    nxt = _count("next", table.next, len(s.next), nxt_origin, table.source, table.table)
    fxt = _count("fext", table.fext, len(s.fext), fxt_origin, table.source, table.table)
    verdict = "pass" if nxt.passed and fxt.passed else "not proven"
    rules = _rules(p, table.table)
    notes = [c.note for c in (nxt, fxt) if c.note]
    if verdict == "not proven":
        missing = " and ".join(f"{c.called_for - c.given} {c.kind.upper()}" for c in (nxt, fxt) if not c.passed)
        notes.append(f"missing {missing} path(s) of the type's: {rules['fewer']}")
    if s.noise:
        notes.append(f"{len(s.noise)} noise path(s) not counted: a noise path is not crosstalk")
    if other_plugs > 1:
        notes.append(f"the far end is {other_plugs} x {other}, read once: {rules['far_end']}")
    if not t.listed:
        notes.append(f"{t.label} is not one of the clause's listed types: {t.source}")
    return CrosstalkPathCheck(p.name, t, v, other, other_plugs, s, nxt, fxt, verdict, tuple(notes), rules)


def matching_types(channels, profile, *, pmd: str | None = None) -> tuple[tuple[CableAssemblyType, str], ...]:
    """The listed cable assembly types, and the victim's connector, whose NEXT and FEXT counts equal a channel set's: what the set
    fits (none: no type of the clause has its counts).

    Examples
    --------
    >>> from linkelf.system.reference import ChannelFiles
    >>> fits = matching_types(ChannelFiles("THRU.s4p", next=["N1.s4p"]), "802.3ck-2022-162-CR")
    >>> [(t.label, v) for t, v in fits]
    [('100GBASE-CR1: SFP112 to SFP112', 'SFP112')]
    >>> matching_types(ChannelFiles("THRU.s4p", fext=["F1.s4p", "F2.s4p"]), "P802.3dj-D3.3-179-CR")
    ()
    """
    s = channel_set(channels)
    out = []
    for t in cable_assembly_types(profile, pmd):
        for v in dict.fromkeys((t.one_end, t.other_end)):
            x = crosstalk_paths(profile, v, t.end_opposite(v)[0])
            if (x.next, x.fext) == (len(s.next), len(s.fext)):
                out.append((t, v))
    return tuple(out)
