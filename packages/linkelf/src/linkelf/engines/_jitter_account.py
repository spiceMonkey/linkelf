"""The jitter account of a run: every jitter input a configured link states, and what each engine does with it.

One home per jitter: each input a user can state is taken once in every mode, or the run says so. This module lists, for a
configured link and an engine, every input on its clocks (the transmitter's, the receiver sampler's, each crosstalk path's
transmitter's, a clock recovery's) with its status:

- ``"taken"``: drawn (the time domain) or carried on the pulse (the walk), once;
- ``"tracked"``: taken, then through the clock recovery's error transfer (what the loop leaves);
- ``"left out"``: the run leaves it out and says so, with the warning's text;
- ``"pending"``: taken by a model a later step replaces, the step named.

A clock recovery's own clocks (its clock path, and its reference clock, :meth:`clock_terms`) act inside
the loop and are tracked in both engines: the time domain draws them once per UI on the phases the loop hands out, the walk puts
them on the sampler the loop times. The loop's own jitter follows its mode: live, the time domain's loop runs; locked,
its model at the lock, the detector's own noise about its slope from the operating point the walk reads too and the
interpolator's rounding in the loop's own arithmetic; stated, none by the mode (the bypass holds the stated jitter only), which the
walk, reading the loop at its operating point in every mode, does not yet follow (pending).

Where the walk takes the jitter through each clock's own kernel (an edge-mode transmitter with jitter, or a sampler with jitter
ahead of an Rx FFE of more than one tap, :mod:`~linkelf.engines.statistical._jitter_kernels`), its
transmitter's and its sampler's every kind is taken, the bounded ones exactly; a walk on a sequence detector keeps the slope term,
and an edge-mode transmitter's jitter there is pending (EdgeJitterSlopeWarning).

It is private:
no engine reads the account, and a run reports what it leaves out through its warnings, which the engines raise from here
(:func:`warn_sheet_jitter`).

A sheet's ``sigma_RJ`` and ``A_DD`` (Table 93A-1's transmitter jitter, already tracked: rule 3) are on the transmitter of the
sheet's reference link, as the standard's per-symbol term: a time-domain run of it, or a walk of it alone, takes them
from the block, and a walk given the sheet's parameters through the annex's slope term, never both. Where a link's transmitter does
not hold them they stay in the record's ``unused``: a time-domain run, or a walk with no sheet's parameters, leaves them out, and
:func:`sheet_jitter_left_out` gives the text both raise as a :class:`~linkelf.core.noise.jitter.JitterNotTakenWarning`.

Rule 4, a stated receiver clock: with no clock recovery on the link, the transmitter's jitter reaches the decision untracked, and the
account says so of each input (a figure already tracked, a sheet's the transmitter holds, excepted). The clock recovery always
tracks: its stated mode takes a jitter transfer, given or the profile's reference clock recovery's, in a later step.
Until then a run raises :class:`~linkelf.core.noise.jitter.UntrackedJitterWarning` for it (:func:`untracked_jitter`, :func:`warn_untracked_jitter`), once per transmitter (the through path's and each crosstalk path's), raised
only, so a run's recorded warnings do not change. It is quiet where the figure is already tracked (rule 3): a sheet's that the
transmitter holds, a walk given a sheet's parameters, and the runs a compliance builder makes of its own stressed link, whose
transmitter states the clause's stress as measured after a reference receiver's clock recovery. A builder says so explicitly, by
running inside :func:`jitter_already_tracked`; nothing is guessed from the values.
"""

from __future__ import annotations

import contextlib
import contextvars
import functools
import warnings
from typing import NamedTuple

from linkelf.core.noise.jitter import (BoundedJitter, DutyCycle, FrequencyOffset, JitterNotTakenWarning, LaneSkew, PeriodicJitter,
                                       SpreadSpectrum, UntrackedJitterWarning)

__all__ = ["JitterEntry", "jitter_account", "sheet_held", "sheet_jitter_left_out", "warn_sheet_jitter", "jitter_already_tracked", "runs_already_tracked",
           "untracked_jitter", "warn_untracked_jitter"]

#: a sheet's transmitter jitter, by its parameter names (Table 93A-1): already tracked by the reference receiver's clock recovery
SHEET_JITTER = ("sigma_RJ", "A_DD")
#: the transmitter's input kind each of :data:`SHEET_JITTER` is held as
SHEET_KINDS = {"sigma_RJ": "rj", "A_DD": "dd"}

#: the engines an account is written for
ENGINES = ("time_domain", "walk")


class JitterEntry(NamedTuple):
    """One input of the account: the block that states it, the input (a field, or a level's type), the status and how."""

    block: str
    input: str
    status: str
    how: str


def sheet_jitter_left_out(conf) -> list:
    """The text a run raises where a configured link's profile gives a sheet's transmitter jitter that reaches no block:
    ``sigma_RJ`` or ``A_DD`` in the record's ``unused``. Empty otherwise."""
    unused = tuple(getattr(getattr(conf, "record", None), "unused", ()) or ())
    names = [n for n in SHEET_JITTER if n in unused]
    if not names:
        return []
    return [f"the profile's {' and '.join(names)} (a sheet's transmitter jitter, Table 93A-1, already tracked by the reference "
            "receiver's clock recovery) reach no block of this link: the run takes no jitter from them; a walk given the sheet's "
            "parameters takes them, or state them on the transmitter (jitter_rj_ui, jitter_dd_ui) to have them drawn"]


def warn_sheet_jitter(conf, stacklevel: int = 3) -> None:
    """Raise :class:`~linkelf.core.noise.jitter.JitterNotTakenWarning` with :func:`sheet_jitter_left_out`'s text, at the caller of the
    run. Raised only: a run's recorded warnings do not change."""
    for text in sheet_jitter_left_out(conf):
        warnings.warn(text, JitterNotTakenWarning, stacklevel=stacklevel)


#: set while a compliance builder runs its own stressed link (:func:`jitter_already_tracked`)
_ALREADY_TRACKED = contextvars.ContextVar("linkelf_transmitter_jitter_already_tracked", default=False)


@contextlib.contextmanager
def jitter_already_tracked():
    """While it is entered, the transmitter's jitter of every run is already tracked (rule 3), and no run raises
    :class:`~linkelf.core.noise.jitter.UntrackedJitterWarning`: for the runs a compliance builder makes of its own
    link, whose transmitter states the clause's stress, a jitter measured after a reference receiver's clock recovery, and for a
    run a tool makes of the part of a link before its clock recovery (the S-curve's prefix), the link itself having one. The caller
    enters it explicitly around its runs; no value is read to guess it. Nothing else of a run changes."""
    token = _ALREADY_TRACKED.set(True)
    try:
        yield
    finally:
        _ALREADY_TRACKED.reset(token)


def runs_already_tracked(fn):
    """A compliance builder's function whose runs are all inside :func:`jitter_already_tracked`: its own runs of the
    clause's stressed transmitter, and the runs of every builder it calls. The function is otherwise as it was (its name, signature
    and docstring kept)."""
    @functools.wraps(fn)
    def inner(*args, **kwargs):
        with jitter_already_tracked():
            return fn(*args, **kwargs)

    return inner


def untracked_jitter(conf, *, sheet: bool = False) -> list:
    """The texts of :class:`~linkelf.core.noise.jitter.UntrackedJitterWarning` for a configured link (rule 4): one per
    transmitter, the through path's and each crosstalk path's, that states jitter, where the link has no clock recovery. A drift
    (a frequency offset, a spread spectrum) is not counted here (a run says what it does with it), nor a sheet's figure the
    transmitter holds (already tracked, rule 3). Empty on a link with a clock recovery, and for a walk given a sheet's parameters
    (``sheet``), whose jitter is the sheet's."""
    link = conf.link
    clocks = _clocks(link)
    if sheet or any(role == "clock recovery" for role, _ in clocks):
        return []
    held = sheet_held(conf)
    out = []
    for role, block in clocks:
        if role not in ("transmitter", "crosstalk transmitter"):
            continue
        names = [name for name, kind in _inputs(role, block) if kind != "drift" and not (role == "transmitter" and kind in held)]
        if not names:
            continue
        names = [n if names.count(n) == 1 else f"{n} x{names.count(n)}" for n in dict.fromkeys(names)]
        who = "a crosstalk path's transmitter: its" if role == "crosstalk transmitter" else "its"
        out.append(f"{block.name}: {who} stated jitter ({', '.join(names)}) reaches the decision untracked: the link has no clock "
                   "recovery, so the run counts all of it, its slow part too, where a receiver's clock recovery would follow that part. "
                   "Put a ClockRecovery on the link to have it tracked, in mode='stated' for its design's transfer alone with no "
                   "jitter of its own. Where the figure is already what a reference clock recovery leaves (a clause's stress), "
                   "the run counts it as it should and this does not apply")
    return out


def warn_untracked_jitter(conf, *, sheet: bool = False, stacklevel: int = 3) -> None:
    """Raise :class:`~linkelf.core.noise.jitter.UntrackedJitterWarning` with :func:`untracked_jitter`'s texts, at the caller of the run,
    unless the run is inside :func:`jitter_already_tracked`. Raised only: a run's recorded warnings do not change."""
    if _ALREADY_TRACKED.get():
        return
    for text in untracked_jitter(conf, sheet=sheet):
        warnings.warn(text, UntrackedJitterWarning, stacklevel=stacklevel)


def sheet_held(conf) -> frozenset:
    """The transmitter's input kinds (``"rj"``, ``"dd"``) that hold a profile's sheet jitter, configure having found the through
    transmitter at the profile's value: named by the profile and not in the record's ``unused``. Already tracked
    (rule 3)."""
    profile = getattr(conf, "profile", None)
    record = getattr(conf, "record", None)
    if profile is None or record is None:
        return frozenset()
    given = {n.lower() for n in profile.parameters}
    unused = {n.lower() for n in (record.unused or ())}
    return frozenset(SHEET_KINDS[n] for n in SHEET_JITTER if n.lower() in given and n.lower() not in unused)


def _clocks(link) -> list:
    """``(role, block)`` of the link's clocks: the through path's transmitter and sampler, each crosstalk path's transmitter, each
    clock recovery."""
    from linkelf.blocks import ClockRecovery, PamTransmitter, Sampler

    out = []
    for name in link.through:
        b = link.blocks[name]
        if isinstance(b, PamTransmitter):
            out.append(("transmitter", b))
        elif isinstance(b, Sampler):
            out.append(("sampler", b))
    for a in link.aggressors:
        out += [("crosstalk transmitter", link.blocks[n]) for n in a.blocks if isinstance(link.blocks[n], PamTransmitter)]
    out += [("clock recovery", b) for b in link.blocks.values() if isinstance(b, ClockRecovery)]
    return out


def _inputs(role, block) -> list:
    """``(input, kind)`` of what a clock states, kind one of rj, dd, spectrum, source, tone, dcd, lanes, buj, drift, ddj,
    noise."""
    if role == "clock recovery":
        out = [(f"noise {getattr(s, 'source_id', s)}", "noise") for s in getattr(block, "noise", ())]
        kinds = {"random": "rj", "two-point": "dd", "spectrum": "spectrum", "tone": "tone", "per-phase": "phases", "static": "skew",
                 "bounded": "buj"}
        for t in block.clock_terms(1.0 / block.timebase.ui_s):
            out.append((f"{t.source} {t.size_ui:g}", kinds.get(t.kind, "other")))
        return out
    out = []
    if float(getattr(block, "jitter_rj_ui", 0.0)):
        out.append((f"jitter_rj_ui {float(block.jitter_rj_ui):g}", "rj"))
    if float(getattr(block, "jitter_dd_ui", 0.0)):
        out.append((f"jitter_dd_ui {float(block.jitter_dd_ui):g}", "dd"))
    for s in getattr(block, "jitter_sources", ()):
        out.append((f"jitter_sources {s.source_id}", "spectrum" if s.spectrum is not None else "source"))
    for lv in getattr(block, "jitter_extra", ()):
        kind = {PeriodicJitter: "tone", DutyCycle: "dcd", LaneSkew: "lanes", BoundedJitter: "buj", FrequencyOffset: "drift",
                SpreadSpectrum: "drift"}.get(type(lv), "other")
        out.append((f"jitter_extra {type(lv).__name__}", kind))
    if getattr(block, "ddj_ui", ()):
        out.append(("ddj_ui", "ddj"))
    return out


def jitter_account(conf, engine: str, *, sheet: bool = False) -> tuple:
    """Every jitter input a configured link states, and what ``engine`` does with it (module notes).

    Parameters
    ----------
    conf : ConfiguredLink
    engine : {"time_domain", "walk"}
    sheet : bool, default False
        A walk given a sheet's parameters (its jitter is the sheet's, the blocks' is not read).

    Returns
    -------
    tuple of JitterEntry

    Raises
    ------
    ValueError
        An unknown engine.
    """
    from linkelf.engines.statistical.walk import moves_pulses

    if engine not in ENGINES:
        raise ValueError(f"engine is one of {ENGINES}, not {engine!r}")
    link = conf.link
    clocks = _clocks(link)
    cdr = next((b for r, b in clocks if r == "clock recovery"), None)
    out = []
    kernels = engine == "walk" and _kernels(link, sheet)[0]
    held = sheet_held(conf)
    for role, block in clocks:
        edge = getattr(block, "jitter_mode", None) == "edge"
        for name, kind in _inputs(role, block):
            status = _status(engine, role, kind, block, cdr, edge, sheet, moves_pulses, kernels)
            if role == "transmitter" and kind in held:            # a sheet's, on the transmitter
                status = (("taken", "the sheet's figure, which the transmitter holds, through the annex's slope term; the block's is "
                           "not read again") if engine == "walk" and sheet else (status[0], status[1] + "; already tracked (rule 3)"))
            elif role == "transmitter" and cdr is None and kind != "drift" and not (engine == "walk" and sheet) \
                    and status[0] in ("taken", "tracked"):
                status = (status[0], status[1] + "; untracked: no clock recovery, and a stated clock takes no jitter transfer yet "
                                                  "(rule 4; UntrackedJitterWarning)")
            out.append(JitterEntry(block.name, name, *status))
    if cdr is not None:
        out.append(JitterEntry(cdr.name, "the loop's own jitter", *_own(engine, cdr)))
    for text in sheet_jitter_left_out(conf):
        out.append(JitterEntry("profile", " and ".join(n for n in SHEET_JITTER if n in conf.record.unused),
                               *(("taken", "a sheet's walk takes them") if engine == "walk" and sheet else ("left out", text))))
    return tuple(out)


def _own(engine, cdr) -> tuple:
    """``(status, how)`` of a clock recovery's own jitter under its mode (module notes)."""
    mode = getattr(cdr, "mode", "live")
    if engine == "time_domain":
        return {"live": ("taken", "the loop runs"),
                "locked": ("taken", "its model at the lock: the detector's own noise about its slope, white per update, from the "
                                    "operating point (the aliases), and the interpolator's rounding in the loop's own "
                                    "arithmetic"),
                "stated": ("taken", "none, by the mode: the stated clock holds the stated jitter only")}[mode]
    if mode == "locked" and cdr.phase_detector.edge_samples:
        return "taken", ("the bang-bang loop's own noise from its operating point, the model the time domain's locked mode draws"
                         "; its hunting where its linearized loop is not stable")
    if mode == "stated":
        return "pending", ("the walk reads the loop at its operating point in every mode, its own noise included; the stated mode's "
                           "none is a later step")
    return "pending", ("the loop's own jitter: a time-domain run's loop moves the instant; the walk takes a bang-bang loop's dither "
                       "where its linearized loop is stable and no Mueller-Muller wander (the clock recovery step)")


def _kernels(link, sheet) -> tuple:
    """``(kernels, sequences)``: whether a walk of the link takes its jitter through each clock's own kernel, and whether it decides
    by sequences (its slope term kept)."""
    from linkelf.blocks import PamTransmitter, Sampler
    from linkelf.blocks.receiver import SymbolFFE
    from linkelf.engines.statistical._jitter_kernels import uses_kernels
    from linkelf.engines.statistical.walk import _detects_sequences

    through = [link.blocks[n] for n in link.through]
    tx = next((b for b in through if isinstance(b, PamTransmitter)), None)
    smp = next((b for b in through if isinstance(b, Sampler)), None)
    ffe = next((b for b in through if isinstance(b, SymbolFFE)), None)
    sequences = any(_detects_sequences(b) for b in through if hasattr(b, "stages"))
    return (not sheet and not sequences and uses_kernels(tx, smp, ffe)), sequences


def _status(engine, role, kind, block, cdr, edge, sheet, moves_pulses, kernels=False) -> tuple:
    """``(status, how)`` of one input under one engine (module notes); ``kernels``: the walk takes the through path's clocks through
    their own kernels."""
    if role == "clock recovery":
        if kind == "noise":
            return "left out", "a clock recovery's noise is drawn by neither engine (BlockNoiseNotTakenWarning)"
        if kind == "skew":
            return "taken", "the lock moves by it (the edge samples only)"
        if engine == "time_domain":
            return "tracked", "drawn once per UI on the phases the loop hands out, inside the loop: it leaves it through 1 - H"
        if kind == "phases":
            return "tracked", "two phases as a duty-cycle distortion on the sampler, more by the moved pulses; their mean the lock"
        return "tracked", "on the sampler the loop times, as the sampler's own jitter inside the loop: through 1 - H"
    tracked = cdr is not None and role != "crosstalk transmitter"
    if engine == "time_domain":
        if kind == "source":
            return "taken", "drawn from its distribution, once per UI"
        how = "drawn once per UI" + ("; its timing table folded into 0 to f_b / 2 where it runs past it" if kind == "spectrum" else "")
        return ("tracked" if tracked else "taken"), how + ("; the loop follows what it tracks" if tracked else "")
    if sheet and role in ("transmitter", "sampler") and kind in ("rj", "dd"):
        return "left out", "a sheet's walk takes the sheet's sigma_RJ and A_DD, not the blocks'"
    if kind in ("ddj", "source", "other"):
        return "left out", "not on a pulse (JitterNotTakenWarning)"
    if kind == "drift":
        if role == "sampler" and cdr is not None:
            return "tracked", "a drift the clock recovery follows (clock_rotation)"
        return "left out", "a drift nothing follows on the walk's pulse (JitterNotTakenWarning)"
    if kind == "lanes" and role in ("transmitter", "sampler"):
        return ("left out", "a walk with a sheet's parameters refuses lanes that differ") if sheet else \
            ("taken", "each lane's pulse moved by its own offset, the figure the mean over the lanes' phases" if role == "transmitter" else
             "each lane's sample at its own instant, the figure the mean over the lanes' phases")
    if kind == "lanes" and role != "crosstalk transmitter":
        return "left out", "its lanes' skew is not on a pulse (JitterNotTakenWarning)"
    if kind in ("dcd", "lanes", "buj"):
        if role == "crosstalk transmitter":
            return "taken", ("its own distribution through its " + ("kernel (its transitions moved)" if edge else "pulse's slope")
                             + ", to first order, in the path's interference")
        if kernels and role in ("transmitter", "sampler"):
            return "taken", "exactly through its clock's own kernel, jointly with the interference"
        moved = role == "sampler" or moves_pulses(block)
        if not moved:
            return "pending", "an edge-mode or FFE-output transmitter's: not on a pulse (JitterNotTakenWarning)"
        return "taken", "by the moved pulses"
    form = {"rj": "the slope term", "spectrum": "the slope term, its variance from 0 to f_b / 2", "dd": "a dual-Dirac on the slope",
            "tone": "at its peak on the dual-Dirac bound, combined by phase with a tone on the other clock"}[kind]
    if role == "crosstalk transmitter":
        return "taken", form + " through the crosstalk path's own " + ("kernel (its transitions moved)" if edge else "pulse") + ", untracked"
    if kernels and role in ("transmitter", "sampler"):
        form = {"rj": "by its correlation through its clock's own kernel", "spectrum": "by its correlation through its clock's own "
                "kernel, its table folded into 0 to f_b / 2", "dd": "exactly through its clock's own kernel, jointly with the "
                "interference", "tone": "at its peak through its clock's own kernel, combined by phase with a tone on the other "
                "clock"}[kind] + ""
    elif edge and role == "transmitter":
        return "pending", form + "; a walk on a sequence detector takes an edge-mode transmitter's jitter by the slope term, which " \
                                 "reads low for fast jitter (EdgeJitterSlopeWarning)"
    return ("tracked" if tracked else "taken"), form + ("; through the loop's error transfer" if tracked else "")
