"""What every engine run returns.

- ``values``: the results (the slicer margin, eye, BER, ...).
- ``budget``: the per-source noise budget through the adapted settings.
- ``provenance``: enough to reproduce and to judge the run: profiles and overrides used (with the
  annex and the named method of each procedure where the standards differ), seeds,
  for the time-domain engine the run mode, chunk size and how it was chosen and whether the run was
  exact or relaxed, and what this engine version was validated against.

There is one statistical engine (revised 2026-11-03).

:class:`EngineOptions` is what a run takes from :func:`~linkelf.system.config.configure` beside the link: an engine reads
that and no profile.

An :class:`Optimizer` holds the decisions of a run. :class:`NoSearch` makes none: a search is something a caller starts.
:class:`GridSearch` evaluates a listed product of knobs, or every point a setting space permits, and :class:`BayesianSearch` a few of them, chosen
as it goes; its result is an estimate. Both walk an evaluator through :meth:`evaluate`, which shares what points have in common.
"""

from __future__ import annotations

import itertools
import math
from dataclasses import dataclass, field

import numpy as np
from typing import TYPE_CHECKING, Any, Callable, Literal, Mapping

if TYPE_CHECKING:
    from linkelf.core.signal.dsp.taps import TapRules
    from linkelf.core.signal.analog.network import ResponseRules

__all__ = ["Mode", "EngineOptions", "SearchRecord", "Provenance", "Result", "Engine", "Solver", "Solvers", "SolverRegistry", "SOLVERS",
           "SOLVER_INPUTS", "check_solver_inputs", "Observation", "Objective", "Optimizer", "NoSearch", "GridSearch", "BayesianSearch",
           "RunEvaluator", "RunScope", "RunOutcome"]

#: what a solver may take: a pulse response, or a capture (whole pattern periods of a waveform with their symbols).
#: An adaptation algorithm (role ``"adaptation"``) takes neither and declares none: it acts during a run, or between runs, on what
#: the blocks emit, as one of a link's adapters through its routes, never as a field of :class:`Solvers`, so
#: :func:`check_solver_inputs` never meets it; whether a run can hold it is the engine mode's question (a Live one needs a
#: closed-loop time-domain run). Every other role's entries declare one of these.
SOLVER_INPUTS = ("pulse", "capture")

#: time-domain run mode: whether any Live loop crosses between blocks
Mode = Literal["open_loop", "closed_loop"]


@dataclass(frozen=True)
class EngineOptions:
    """What a run takes from configure: numbers and named methods, resolved, with no profile in them.

    Attributes
    ----------
    n_levels : int or None
        Levels of the run. None: the first block's.
    section_rules : ResponseRules
        What each network section follows.
    tap_rules : TapRules
        The limits on an Rx FFE and a DFE, which a loop applies to the blocks it drives.
    ffe_anchor : int or None
        The tap a Live FFE holds under a Mueller-Muller CDR, counted from its cursor; None holds none.
    ffe_anchor_given : bool
        Whether a profile named that tap, so that a tap the FFE does not have is an error and not the default's absence.
    """

    n_levels: int | None
    section_rules: ResponseRules
    tap_rules: TapRules
    ffe_anchor: int | None
    ffe_anchor_given: bool


@dataclass(frozen=True)
class Observation:
    """How far one candidate got.

    Attributes
    ----------
    settings : mapping
        The knobs of the scope, by name.
    stage : {"partial", "illegal", "bound", "dropped", "figure"}
        ``"partial"``: still running, what an objective's bound reads. ``"illegal"``: the Rx FFE broke its limits.
        ``"bound"``: a bound fell below the floor. ``"dropped"``: the figure has no value here (the eye is below its
        limit). ``"figure"``: the candidate has a figure of merit.
    bounds : mapping
        The upper bounds on the figure reached, by the stage that gave them: ``"rx_ffe"`` from the cursor and the
        residual cursors before the DFE, ``"dfe"`` from the ISI after it.
    figure : float or None
        The figure of merit, at stage ``"figure"``.
    values : mapping
        The named observables so far: the working candidate, which the next candidate overwrites, so read it before
        opening another scope.
    """

    settings: Mapping[str, object]
    stage: Literal["partial", "illegal", "bound", "dropped", "figure"]
    bounds: Mapping[str, float] = field(default_factory=dict)
    figure: float | None = None
    values: Mapping[str, object] = field(default_factory=dict)


@dataclass(frozen=True)
class SearchRecord:
    """What a run records of its optimization.

    Attributes
    ----------
    optimizer : str
        Its name; a wrapped search as ``"calibration(grid_search)"``.
    options : tuple of (str, object)
        What it was built with.
    objective : str
        The objective given to the run; ``""``: the engine's own.
    solvers : tuple of str
        The solvers given to the run; empty: the engine's own.
    space_digest : str
        Of the setting space it was allowed.
    evaluated : int
        The candidates that reached a figure, over every search of the run.
    estimate : bool
        The optimizer did not evaluate every setting it was allowed, so its best is an estimate of the best.
    """

    optimizer: str
    options: tuple = ()
    objective: str = ""
    solvers: tuple = ()
    space_digest: str = ""
    evaluated: int = 0
    estimate: bool = False


@dataclass(frozen=True)
class Provenance:
    """What a run records of itself: enough to reproduce it and to judge it.

    Each engine's run fills what it knows, and a field it does not fill keeps its default: a sheet's run (a
    :class:`~linkelf.engines.statistical.setup.SheetSetup`, or a sheet's link through :func:`~linkelf.system.run.run_system`) fills
    most; a link's walk fills ``engine``, ``warnings``, ``linkelf_version`` and ``config``; the time domain fills its own. :func:`~linkelf.system.run.run_system` adds ``search``, and on a sheet's link
    run with no search a warning for each block that held taps or a gain the run solved.

    Attributes
    ----------
    engine : {"statistical", "time_domain"}
        The engine that ran.
    profiles : tuple of str
        The names of the profiles the link was configured with, as :func:`~linkelf.system.config.configure` recorded them; on a
        sheet's run followed by the sheet's path: the config file :func:`~linkelf.engines.statistical.setup.sheet_setup` was given,
        or on a link :func:`~linkelf.system.lower.lower`'s ``config_file``, by default the sheet the profile was read from. Empty on
        a walk, whose ``config`` holds the names, and on a run of a link configured with no profile.
    overrides : tuple of str
        The procedure overrides the profiles made, then the run's notes on how it ran: on a sheet's run the annex and its methods,
        the ADC chain, the switches toward the text of Annex 178A and the verification switches on; in the time domain its notes.
        Empty where there are none.
    seeds : tuple of int
        The time domain's seed. Empty for the statistical engine, which draws nothing.
    mode : {"open_loop", "closed_loop"} or None
        The time domain's run mode (:data:`Mode`): whether a Live loop crosses between blocks. None for the
        statistical engine.
    chunk_ui : int or None
        The time domain's chunk, in UI. None for the statistical engine.
    chunk_choice : {"auto", "given"} or None
        Whether the time domain chose its chunk or was given it. None for the statistical engine.
    exact : bool, default True
        Whether the result does not depend on the chunk size. Every run today is exact. Exact here is to
        rounding, not to the bit: filters carry their state across chunks and overlap-save convolutions add in another order
        with another chunk size, so samples agree to about 1e-12 of their size, and a decision that sits within that of a
        threshold can fall the other way.
    limiting_loop : str or None
        In a time-domain run with loops between blocks, those loops, each with its update interval and latency in UI, which
        bound the chunk. None otherwise.
    validated_against : str
        What the engine is checked against, the engine's ``VALIDATED_AGAINST``. Filled by a sheet's run and by the time domain;
        empty on a walk.
    linkelf_version : str
        The installed package's version; empty in a source tree that is not installed.
    warnings : tuple of str
        Each a sentence on what the run could not do as asked, did by an approximation, or found doubtful, naming the block or the
        step. They are not raised as Python warnings: read them here. Empty when there is nothing to say.
    workers : int or None
        The processes of a sheet's run's equalizer search. None where the run used no pool: a walk, the time domain.
    annex : str
        The annex whose procedures the run used where the standards differ, the profile's or inferred from the sheet,
        such as ``"93A"`` or ``"178A"``. Empty on a walk, and in the time domain when the profiles name none.
    methods : tuple of (str, str)
        Each procedure and the method it used, the annex's or the profile's choice. Empty on a walk.
    config : ConfigRecord or None
        How the link was configured (:class:`~linkelf.system.config.ConfigRecord`): the profiles' names, the annex and methods,
        the overrides, the changes made to the blocks and a digest. None when the run took no configured link (a setup made by
        :func:`~linkelf.engines.statistical.setup.sheet_setup`).
    search : SearchRecord or None
        What optimized the run (:class:`SearchRecord`), set by :func:`~linkelf.system.run.run_system` on every run it makes, with
        ``"no_search"`` when it was given no optimizer. None from an engine's own ``run``.
    """

    engine: Literal["statistical", "time_domain"]
    profiles: tuple[str, ...] = ()
    overrides: tuple[str, ...] = ()
    seeds: tuple[int, ...] = ()
    mode: Mode | None = None
    chunk_ui: int | None = None
    chunk_choice: Literal["auto", "given"] | None = None
    exact: bool = True
    limiting_loop: str | None = None
    validated_against: str = ""
    linkelf_version: str = ""
    warnings: tuple[str, ...] = ()
    _quirks: tuple[str, ...] = ()
    _quirks_reference: str = ""
    workers: int | None = None
    annex: str = ""
    methods: tuple[tuple[str, str], ...] = ()
    config: object = None
    search: SearchRecord | None = None


@dataclass(frozen=True)
class Result:
    """What every engine run gives: its figures by name, its noise budget and its provenance.

    :func:`~linkelf.system.run.run_system` gives a :class:`~linkelf.system.run.SystemResult`, which adds the settings a search
    chose and the link at them. Each engine's ``run`` says what its ``values`` hold
    (:meth:`StatisticalEngine.run <linkelf.engines.statistical.engine.StatisticalEngine.run>`,
    :meth:`TimeDomainEngine.run <linkelf.engines.timedomain.engine.TimeDomainEngine.run>`), and an objective reads them by name
    (the engine's ``observables``).

    Attributes
    ----------
    values : mapping of str to object
        The run's results by name. The statistical engine's ``margin_db`` (the slicer margin at the detector error ratio) is a list,
        one per package case on a sheet's run and
        one on a walk, beside ``reports`` on a sheet's run and the pulses, the sampling instant (``cursor``) and the PDFs on a
        walk, with the error ratios where the walk reads levels side by side. The time domain's hold the counted ``errors``, ``ser`` and ``ber``, the
        decisions and the outputs it was asked to record.
    budget : mapping of str to float
        The noise terms at the slicer, RMS in V, by name: on a sheet's run those of the package case with the lowest
        margin; on a walk the terms it computed. Empty from the time domain, which counts errors instead, and
        where a run reached no figure.
    provenance : Provenance or None, default None
        What the run records of itself (:class:`Provenance`). Every engine's run sets it.
    """

    values: Mapping[str, Any]
    budget: Mapping[str, float] = field(default_factory=dict)
    provenance: Provenance | None = None


class Engine:
    """The superclass of the engines: :meth:`run` analyses a link and gives a :class:`Result`.

    The same blocks and paths reach every engine, and only the analysis differs: both run a configured link
    (:class:`~linkelf.system.config.ConfiguredLink`) at the settings it holds. :func:`~linkelf.system.run.run_system` is the entry
    that adds an optimizer, which walks an evaluator: :meth:`evaluator` gives one that runs the link at each candidate's settings.
    """

    name = ""
    #: what a run's ``values`` hold that an objective may read
    observables = frozenset()
    #: what its runs give a solver, of :data:`SOLVER_INPUTS`: a solver that takes anything else is refused
    produces = frozenset()

    def run(self, *args, **kwargs) -> Result:
        raise NotImplementedError(f"{type(self).__name__} has no run")

    def evaluator(self, conf, **options) -> "RunEvaluator":
        """An evaluator of ``conf`` that runs it at each candidate's settings, with ``options`` as :meth:`run`'s keywords."""
        return RunEvaluator(self, conf, **options)

    def objective(self) -> "Objective":
        """What a search of this engine's runs maximizes when it is not told."""
        raise ValueError(f"{type(self).__name__}: give an objective")


class Solver:
    """The inner layer of optimization: a solve for one candidate, such as an MMSE or zero-forcing equalizer, a
    sampling instant or a gain. A closed-loop time-domain run replaces it with its loops.

    A solver is called like a function, and a plain function serves wherever a solver is taken. This class is for a
    solve that carries a name and options of its own: :meth:`SolverRegistry.make` gives one.

    Parameters
    ----------
    name : str, optional
    function : callable, optional
        The solve; a subclass overrides :meth:`solve` instead.
    takes : {"pulse", "capture"}, optional
        What it acts on (:data:`SOLVER_INPUTS`): a run refuses it when its engine does not produce that
        (:func:`check_solver_inputs`). None: not declared, as a plain function.
    **options
        Keywords of every call.

    Examples
    --------
    >>> s = Solver("double", lambda x, *, by: x * by, by=2)
    >>> s(21), s.name, s.options, s.takes
    (42, 'double', {'by': 2}, None)
    """

    def __init__(self, name="", function=None, *, takes=None, **options):
        if takes is not None and takes not in SOLVER_INPUTS:
            raise ValueError(f"a solver takes one of {SOLVER_INPUTS}, not {takes!r}")
        self.name, self.function, self.takes, self.options = name, function, takes, options

    def solve(self, *args, **kwargs):
        if self.function is None:
            raise NotImplementedError(f"{type(self).__name__} has no solve")
        return self.function(*args, **self.options, **kwargs)

    def __call__(self, *args, **kwargs):
        return self.solve(*args, **kwargs)


@dataclass(frozen=True)
class Solvers:
    """The solvers of a run, by what they solve. Owned by the optimization, called by the engine at the stage where
    their inputs exist. Each is a :class:`Solver` or a plain function; what it takes is the engine's.

    Attributes
    ----------
    instant : callable
        The sampling instant.
    rx_ffe : callable or None
        The Rx FFE's taps; None without one.
    dfe : callable or None
        The DFE's taps.
    adc_clip : callable or None
        The ADC's clip level; None takes the engine's default.
    reference_equalizer : callable or None
        A compliance measurement's reference equalizer and its score, on a capture (role ``"reference_equalizer"``, TDECQ's ``min_tdecq`` and ``mmse_phase_scan``, :mod:`linkelf.engines.timedomain.solvers`); None without one.
    """

    instant: Callable
    rx_ffe: Callable | None = None
    dfe: Callable | None = None
    adc_clip: Callable | None = None
    reference_equalizer: Callable | None = None


def check_solver_inputs(engine, solvers) -> None:
    """Refuse a solver whose declared input ``engine``'s runs do not produce.

    A solver declares what it takes (:attr:`Solver.takes`: a pulse response or a capture); an engine what its runs give
    (:attr:`Engine.produces`). A plain function declares nothing and passes.

    Parameters
    ----------
    engine : Engine
    solvers : Solvers or None

    Raises
    ------
    ValueError
        Naming the role, the solver, what it takes and what the engine produces.

    Examples
    --------
    >>> class Pulses(Engine):
    ...     name, produces = "pulses", frozenset({"pulse"})
    >>> check_solver_inputs(Pulses(), Solvers(instant=Solver("peak", len, takes="pulse")))
    >>> check_solver_inputs(Pulses(), Solvers(instant=len, reference_equalizer=Solver("scan", len, takes="capture")))
    Traceback (most recent call last):
    ValueError: the reference_equalizer solver 'scan' takes a capture, which a pulses run does not produce (it produces: pulse)
    """
    if solvers is None:
        return
    import dataclasses

    for f in dataclasses.fields(solvers):
        s = getattr(solvers, f.name)
        takes = getattr(s, "takes", None)
        if takes is not None and takes not in engine.produces:
            made = ", ".join(sorted(engine.produces)) or "nothing a solver takes"
            raise ValueError(f"the {f.name} solver {getattr(s, 'name', '')!r} takes a {takes}, which a {engine.name} run does not "
                             f"produce (it produces: {made})")


def _polarity_note(block: str, how: str, *, levels_fall: bool = False, negated_from: str = "the sampler's output",
                   figure: str = "the figure") -> str:
    """The run warning of a receiver that corrected a link's polarity, every engine's: ``block`` the decision device
    (or where the decision is), ``how`` how its polarity was read, ``negated_from`` where the receiver's DSP starts to read the signal
    negated, ``figure`` what the run gives. A trained receiver detects a lane's polarity in training and corrects it (IEEE P802.3dj
    D3.3 178B.7.7, a draft); each engine reads it at the decision device's input against the direction of the device's levels.

    Examples
    --------
    >>> _polarity_note("dfe", "the cursor -0.42 V")[:94]
    'dfe: the signal at its input falls as the symbol rises, against its levels, which rise (the cu'
    """
    sense, levels = ("rises", "fall") if levels_fall else ("falls", "rise")
    out = (f"{block}: the signal at its input {sense} as the symbol rises, against its levels, which {levels} ({how}), so the receiver "
           f"corrected the polarity, as a receiver does when it trains (IEEE P802.3dj D3.3 178B.7.7): its DSP reads the signal negated "
           f"from {negated_from} on, and {figure} is ")
    return out + ("that of the link read with its levels' polarity" if levels_fall else
                  "the link's not inverted")


class SolverRegistry:
    """The named algorithms of the optimization, by role.

    A role is what an algorithm sets, a free string: ``"rx_ffe"`` for a solver. An entry is any object: a plain function, a
    :class:`Solver`, or an adaptation algorithm with its own interface. A solver and an adaptation algorithm are the same kind of
    thing, a named function of what the blocks show that sets block settings, and they differ only in when they run,
    so a run names either the same way. An engine registers its own when it is imported.

    Each solver declares what it takes: ``"pulse"``, a pulse response, as the statistical engine's
    (:mod:`linkelf.engines.statistical.solvers`), or ``"capture"``, whole pattern periods of a waveform with their symbols, as the
    time domain's reference equalizers (:mod:`linkelf.engines.timedomain.solvers`). :meth:`make` gives the solver that
    declaration, and a run refuses a solver whose input its engine does not produce (:func:`check_solver_inputs`). An
    adaptation algorithm acts during a run on what the blocks emit, neither a pulse nor a capture, so it declares nothing.

    Examples
    --------
    >>> r = SolverRegistry()
    >>> r.register("gain", "fixed", lambda x, *, db: x + db, takes="pulse")  # doctest: +ELLIPSIS
    <function <lambda> at 0x...>
    >>> r.names("gain"), r.make("gain", "fixed", db=3.0)(1.0), r.takes("gain", "fixed")
    (('fixed',), 4.0, 'pulse')
    >>> r.roles()
    ('gain',)
    """

    def __init__(self):
        self._entries = {}
        self._takes = {}

    def register(self, role, name, entry, *, takes=None):
        """Add ``entry`` under ``role`` and ``name``, which must be free, taking ``takes`` (of :data:`SOLVER_INPUTS`; None for an
        adaptation algorithm). Returns the entry."""
        if (role, name) in self._entries:
            raise ValueError(f"{role} {name!r} is already registered")
        if takes is not None and takes not in SOLVER_INPUTS:
            raise ValueError(f"{role} {name!r}: a solver takes one of {SOLVER_INPUTS}, not {takes!r}")
        self._entries[role, name] = entry
        self._takes[role, name] = takes
        return entry

    def takes(self, role, name) -> str | None:
        """What the entry declared it takes."""
        self.get(role, name)
        return self._takes[role, name]

    def get(self, role, name):
        """The entry itself."""
        try:
            return self._entries[role, name]
        except KeyError:
            raise ValueError(f"no {role} {name!r}; registered: {self.names(role)}") from None

    def names(self, role) -> tuple[str, ...]:
        """The names of a role, sorted."""
        return tuple(sorted(n for r, n in self._entries if r == role))

    def roles(self) -> tuple[str, ...]:
        """The roles that have an entry, sorted."""
        return tuple(sorted({r for r, _ in self._entries}))

    def make(self, role, name, **options) -> Solver:
        """A :class:`Solver` of the entry ``name``, with ``options`` on every call and the input the entry declared."""
        return Solver(name, self.get(role, name), takes=self._takes[role, name], **options)


#: the solvers and, later, the adaptation algorithms of every engine
SOLVERS = SolverRegistry()


class Objective:
    """What an optimization maximizes: a system metric read from observations, which any engine can give.

    Attributes
    ----------
    name : str
    needs : frozenset of str
        The observables it reads.
    stages : tuple of str
        The stages at which :meth:`bound` has something to say, in order. An objective with none gets no early skips.
    """

    name = ""
    needs = frozenset()
    stages = ()

    def bound(self, stage, partial) -> float:
        """An upper bound on the figure from what is known at ``stage``; infinite when there is none."""
        return math.inf

    def value(self, obs):
        """The figure of a whole observation, or None to drop the candidate."""
        raise NotImplementedError(f"{type(self).__name__} has no value")

    def better(self, a, b) -> bool:
        """Whether figure ``a`` beats ``b``: strictly higher, so that of equal figures the first stays."""
        return a > b


class Optimizer:
    """The outer layer of optimization: it chooses what to evaluate next, against a system metric, and holds every
    decision of a search. The numbers come from the evaluator it walks (3.6)."""

    name = ""
    parallel = False  #: whether a process pool can run it
    estimate = False  #: whether it leaves out settings it was allowed, so that its best is an estimate
    sheet_only = False  #: whether it walks a sheet's evaluator, so that a link built from blocks cannot run it
    #: whether a calibrating sheet runs it only inside :class:`~linkelf.engines.statistical.flow.Calibration`: alone it would give the
    #: margin of the first pass, at no receiver noise. Every optimizer does, but a calibration and a :class:`NoSearch` at a stated noise
    needs_calibration = True

    def search(self, ev, space, objective, solvers, *, pool=None):
        """The best of ``space`` by ``objective``, evaluated on ``ev`` with ``solvers``."""
        raise NotImplementedError(f"{type(self).__name__} has no search")

    def for_scenario(self, i: int) -> "Optimizer":
        """What runs on scenario ``i``, counted from 0: itself, unless it holds something per scenario."""
        return self

    def options(self) -> tuple:
        """What it was built with, as (name, value) for a run's record."""
        return ()

    def resolved(self, points) -> "Optimizer":
        """This optimizer on a link. ``points(settings)`` gives each scenario's point for settings given as :class:`NoSearch` takes them;
        one that chooses its own settings has no use for it."""
        return self


class NoSearch(Optimizer):
    """No search: one evaluation at the settings given. What a run does unless it is given an optimizer.

    Settings that nothing gives are solved at that one setting by the run's solvers, so that no search does not mean no equalizer:
    on a sheet's link the sampling instant when the sampler is at the reference link's neutral value, and the Rx FFE and DFE taps.
    A sampler's phase between grid samples is the instant with its fraction, as a search's settings carry it; a whole
    phase is that grid sample (:class:`~linkelf.engines.statistical.evaluate.Evaluator`, a given instant).

    Parameters
    ----------
    settings : mapping or sequence of mappings, optional
        Keys ``"block.knob"``, over what the link's blocks hold, as :attr:`SystemResult.settings
        <linkelf.system.run.SystemResult.settings>` gives them. A sequence has one mapping per scenario.
    sigma_bn : float, optional
        A receiver calibration's noise, in V, which no block holds. None: 0, and on a sheet that calibrates a receiver it is
        refused, since its margin would be the first pass's: wrap it in a calibration, or state the noise, as a replay of a
        calibrated run does.

    Examples
    --------
    >>> NoSearch().name, NoSearch({"ctle.index": 2}).settings
    ('no_search', {'ctle.index': 2})
    >>> NoSearch().needs_calibration, NoSearch(sigma_bn=1e-3).needs_calibration
    (True, False)
    """

    name = "no_search"

    def __init__(self, settings=None, *, sigma_bn: float | None = None):
        self.settings, self.sigma_bn = settings, 0.0 if sigma_bn is None else float(sigma_bn)
        self.needs_calibration = sigma_bn is None
        self.points, self.point = (), {}

    def _again(self) -> "NoSearch":
        return NoSearch(self.settings, sigma_bn=None if self.needs_calibration else self.sigma_bn)

    def resolved(self, points) -> "NoSearch":
        out = self._again()
        out.points = tuple(points(self.settings))
        return out

    def for_scenario(self, i: int) -> "NoSearch":
        out = self._again()
        out.points, out.point = self.points, self.points[i] if self.points else {}
        return out

    def options(self) -> tuple:
        return (("sigma_bn", self.sigma_bn),)

    def search(self, ev, space, objective, solvers, *, pool=None):
        """The one point on ``ev``, which ``space`` holds an instant to."""
        return ev.at(self.point, objective, solvers, space)


def _first_best(observations, objective):
    """The position of the first observation with the best figure, None when none has one."""
    best = None
    for i, obs in enumerate(observations):
        if obs.figure is not None and obs.stage == "figure" and (best is None or objective.better(obs.figure, observations[best].figure)):
            best = i
    return best


class GridSearch(Optimizer):
    """Every point of a listed product of knobs, or of what a setting space permits; the first with the best figure wins.

    A grid needs no order, so it asks its evaluator for all its points at once (``evaluate``), and the evaluator shares what they
    have in common. Over every point a standard permits it gives the standard's best (93A.1.6). The space's constraints apply, and a
    run with scenarios grids each one.

    Parameters
    ----------
    knobs : mapping, optional
        Values per knob, in the space's names (a row of taps for a knob of rows). None: every point the space permits. Knobs it does
        not list keep the point the link holds.
    inner : Optimizer, optional
        Run at each point of the grid on what the grid leaves free, and the best of those kept; the evaluator must offer
        ``narrow(space, point)``.

    Examples
    --------
    >>> GridSearch({"ctle.index": [0, 1]}).name, GridSearch().options()
    ('grid_search', (('knobs', ()),))
    """

    name = "grid_search"

    def __init__(self, knobs=None, *, inner=None):
        self.knobs, self.inner = (None if knobs is None else {k: list(v) for k, v in knobs.items()}), inner
        self.points, self.point = (), {}

    def options(self) -> tuple:
        return (("knobs", () if self.knobs is None else tuple(self.knobs)),) + ((("inner", self.inner.name),) if self.inner else ())

    def resolved(self, points) -> "GridSearch":
        out = GridSearch(self.knobs, inner=None if self.inner is None else self.inner.resolved(points))
        out.points = tuple(points(None))
        return out

    def for_scenario(self, i: int) -> "GridSearch":
        out = GridSearch(self.knobs, inner=None if self.inner is None else self.inner.for_scenario(i))
        out.points, out.point = self.points, self.points[i] if self.points else {}
        return out

    def _inner_at(self, point) -> Optimizer:
        """The inner optimizer, holding the grid's point where it holds the link's."""
        import copy

        inner = copy.copy(self.inner)
        inner.point = {**getattr(self.inner, "point", {}), **point}
        return inner

    @staticmethod
    def _evaluate(ev, points, objective, solvers):
        """The points, a run of shared scopes at a time, each run with the best so far as its floor: a candidate whose bound is
        below it can neither win nor tie, so the winner is the one every point would give. Of each run only what the choice reads is
        kept, the settings, the stage and the figure: a candidate's observables are a copy of its working record (a pulse, a CTLE's
        response, a DFE's taps), and those of every point a sheet permits do not fit a machine's memory."""
        axes = tuple(getattr(ev, "axes", ()))[:-1]
        observed, start, at = [], 0, None
        while start < len(points):
            key = tuple(points[start].get(a) for a in axes)
            stop = start + 1
            while stop < len(points) and tuple(points[stop].get(a) for a in axes) == key:
                stop += 1
            floor = -math.inf if at is None or not objective.better(1.0, 0.0) else observed[at].figure
            new = [Observation(o.settings, o.stage, o.bounds, o.figure)
                   for o in ev.evaluate(points[start:stop], objective, solvers, floor=floor)]
            k = _first_best(new, objective)                      # the best so far, kept as it goes: the first of equal figures stays
            if k is not None and (at is None or objective.better(new[k].figure, observed[at].figure)):
                at = len(observed) + k
            observed += new
            start = stop
        return observed

    def search(self, ev, space, objective, solvers, *, pool=None):
        """The grid on ``ev``: its points, evaluated, and the first best kept."""
        points = ev.points(space, self.knobs, self.point)
        if not points:
            raise ValueError("the grid has no point the space permits")
        if self.inner is not None:
            outcomes = [self._inner_at(p).search(ev, ev.narrow(space, p), objective, solvers) for p in points]
            ok = [o for o in outcomes if not o.eq_failed]
            if not ok:
                return outcomes[-1]
            best = ok[0]
            for o in ok[1:]:
                if objective.better(o.figure, best.figure):
                    best = o
            best.candidates = sum(o.candidates for o in outcomes)
            return best
        observed = self._evaluate(ev, points, objective, solvers)
        if _first_best(observed, objective) is None and getattr(ev, "relax", lambda: False)():
            observed = self._evaluate(ev, points, objective, solvers)
        at = _first_best(observed, objective)
        evaluated = sum(1 for o in observed if o.stage == "figure")
        if at is None:
            return ev.chosen(None, objective, solvers, evaluated)
        return ev.chosen(points[at], objective, solvers, evaluated)


class BayesianSearch(Optimizer):
    """A few points of a grid, each chosen by the expected improvement of a Gaussian process fitted to the figures so far.

    The candidates are a :class:`GridSearch`'s. The first ``n_init`` are drawn at random, then each next one is the candidate whose expected
    improvement over the best figure is largest, under a Gaussian process with a squared-exponential kernel on the candidates'
    positions along each knob, scaled to [0, 1]. It stops after ``n_iter`` more, or when every candidate is evaluated. It cannot
    show that it found the best of what it was allowed, so its result is an estimate. A candidate whose figure is not
    finite (-inf where an eye is closed on one side; +inf where a side has no interference) is left out of the fit, as
    one with no figure is, and is not asked again; it is still a figure, so the result is the best evaluated: +inf wins, and a search
    whose every figure is -inf keeps the first.

    Parameters
    ----------
    knobs : mapping, optional
        As :class:`GridSearch`'s.
    n_init : int, default 8
    n_iter : int, default 24
    seed : int, default 0
    length : float, default 0.3
        The kernel's length, on the scaled positions.
    noise : float, default 1e-6
        Added to the kernel's diagonal, relative to the figures' variance.

    Examples
    --------
    >>> b = BayesianSearch(n_init=4, n_iter=6)
    >>> b.name, b.estimate, dict(b.options())["n_iter"]
    ('bayesian_search', True, 6)
    """

    name = "bayesian_search"
    estimate = True

    def __init__(self, knobs=None, *, n_init=8, n_iter=24, seed=0, length=0.3, noise=1e-6):
        if n_init < 1 or n_iter < 0:
            raise ValueError("n_init must be at least 1 and n_iter at least 0")
        self.knobs, self.n_init, self.n_iter, self.seed, self.length, self.noise = knobs, int(n_init), int(n_iter), int(seed), float(length), float(noise)
        self.points, self.point = (), {}

    def options(self) -> tuple:
        return (("knobs", () if self.knobs is None else tuple(self.knobs)), ("n_init", self.n_init), ("n_iter", self.n_iter), ("seed", self.seed),
                ("length", self.length))

    def resolved(self, points) -> "BayesianSearch":
        out = BayesianSearch(self.knobs, n_init=self.n_init, n_iter=self.n_iter, seed=self.seed, length=self.length, noise=self.noise)
        out.points = tuple(points(None))
        return out

    def for_scenario(self, i: int) -> "BayesianSearch":
        out = self.resolved(lambda _: self.points)
        out.point = self.points[i] if self.points else {}
        return out

    @staticmethod
    def positions(points) -> np.ndarray:
        """Each candidate's position along each knob, in [0, 1]: the rank of its value among the knob's values."""
        keys = sorted({k for p in points for k in p})
        cols = []
        for k in keys:
            values = [repr(np.asarray(p.get(k)).tolist()) for p in points]
            order = {v: i for i, v in enumerate(sorted(set(values)))}
            n = max(len(order) - 1, 1)
            cols.append([order[v] / n for v in values])
        return np.array(cols, dtype=float).T if cols else np.zeros((len(points), 0))

    def _next(self, x, done, y, taken=None):
        """The candidate not in ``taken`` (default: ``done``) with the largest expected improvement over the best of ``y``, the figures
        at ``done``. The process is fitted to the finite figures only: a figure that is not finite has no place on a
        Gaussian's scale; with none, the first candidate not taken."""
        from scipy.special import ndtr

        ys = np.asarray(y, dtype=float)
        keep = np.isfinite(ys)                                   # a closed candidate (-inf) or one with no interference (+inf): out
        rest = np.setdiff1d(np.arange(len(x)), done if taken is None else taken)
        if not keep.any():
            return int(rest[0])
        xs, ys = x[np.asarray(done)[keep]], ys[keep]
        mu0, sd0 = float(np.mean(ys)), float(np.std(ys)) or 1.0
        z = (ys - mu0) / sd0
        d2 = ((xs[:, None, :] - xs[None, :, :]) ** 2).sum(-1)
        k = np.exp(-0.5 * d2 / self.length ** 2) + self.noise * np.eye(len(xs))
        alpha = np.linalg.solve(k, z)
        ks = np.exp(-0.5 * ((x[rest][:, None, :] - xs[None, :, :]) ** 2).sum(-1) / self.length ** 2)
        mean = ks @ alpha
        var = np.clip(1.0 - np.einsum("ij,ji->i", ks, np.linalg.solve(k, ks.T)), 1e-12, None)
        sd = np.sqrt(var)
        gap = mean - z.max()
        ei = gap * ndtr(gap / sd) + sd * np.exp(-0.5 * (gap / sd) ** 2) / np.sqrt(2 * np.pi)
        return int(rest[int(np.argmax(ei))])

    def search(self, ev, space, objective, solvers, *, pool=None):
        """A few points of ``ev``'s grid, chosen as it goes."""
        points = ev.points(space, self.knobs, self.point)
        if not points:
            raise ValueError("the search has no point the space permits")
        x = self.positions(points)
        rng = np.random.default_rng(self.seed)
        done = [int(i) for i in rng.permutation(len(points))[: min(self.n_init, len(points))]]
        observed = dict(zip(done, ev.evaluate([points[i] for i in done], objective, solvers)))
        for _ in range(self.n_iter):
            if len(done) == len(points):
                break
            # a point with no figure, or one not finite, is left out of the fit and not asked again
            scored = [i for i in done if observed[i].figure is not None and observed[i].stage == "figure"
                      and math.isfinite(float(observed[i].figure))]
            if len(scored) < 2:
                i = int(rng.choice(np.setdiff1d(np.arange(len(points)), done)))
            else:
                y = [objective_value(observed[i], objective) for i in scored]
                i = self._next(x, np.asarray(scored), y, done)
            done.append(i)
            observed[i] = ev.evaluate([points[i]], objective, solvers)[0]
        order = sorted(done)
        at = _first_best([observed[i] for i in order], objective)
        evaluated = sum(1 for i in done if observed[i].stage == "figure")
        return ev.chosen(None if at is None else points[order[at]], objective, solvers, evaluated)


def objective_value(obs, objective) -> float:
    """A figure as a number to maximize: an objective that wants it low is turned around."""
    return float(obs.figure) if objective.better(1.0, 0.0) else -float(obs.figure)


@dataclass
class RunOutcome:
    """What a search on a :class:`RunEvaluator` kept.

    Attributes
    ----------
    settings : mapping
        Keys ``"block.knob"``: the point, over what the link holds.
    result : Result or None
        The run at it; None when no point had a figure.
    figure : float or None
    candidates : int
        The points that reached a figure.
    conf : object, optional
        The configured link at the point, when the search built it itself (an adapter does).
    """

    settings: Mapping[str, object]
    result: Result | None
    figure: float | None
    candidates: int = 0
    conf: object = None

    @property
    def eq_failed(self) -> bool:
        return self.result is None


class RunScope:
    """A partial setting of a :class:`RunEvaluator`: it only collects knobs, and :meth:`observe` runs the link at them."""

    def __init__(self, ev, settings):
        self.ev, self.settings = ev, dict(settings)

    def scope(self, **settings) -> "RunScope":
        """A narrower setting: these knobs over this scope's."""
        return RunScope(self.ev, {**self.settings, **settings})

    def observe(self, objective, solvers=None, *, floor=-math.inf) -> Observation:
        """The run at the settings, and its figure. A run has no stages, so ``floor`` stops nothing. A setting the engine cannot
        evaluate, a sampling instant outside the pulse say, is ``"illegal"``, with the engine's reason in ``values["refused"]``."""
        try:
            result = self.ev.run(self.settings)
        except (ValueError, IndexError) as e:
            return Observation(self.settings, "illegal", values={"refused": f"{type(e).__name__}: {e}"})
        obs = Observation(self.settings, "partial", values=result.values)
        figure = objective.value(obs)
        return Observation(self.settings, "dropped" if figure is None else "figure", {}, figure, result.values)


def _key(settings) -> str:
    return repr(sorted((k, np.asarray(v).tolist()) for k, v in settings.items()))


class RunEvaluator:
    """A configured link evaluated by running it, in any engine: a scope only collects settings, and observing it runs the link.

    Nothing is shared between candidates but the seeds: every run has the options given, its seed among them, so two candidates
    differ only by their settings. A later form can keep a waveform at a cut point and run only the blocks after it.

    Parameters
    ----------
    engine : Engine
    conf : ConfiguredLink
    **options
        The keywords of ``engine.run`` beyond the link: a time-domain run's ``stimulus`` and ``n_symbols`` among them.

    Attributes
    ----------
    axes : tuple
        Empty: no knob is costlier to change than another.
    """

    axes = ()

    def __init__(self, engine, conf, **options):
        self.engine, self.conf, self.options = engine, conf, options
        self._runs = {}

    def run(self, settings) -> Result:
        """The run at ``settings``, once: a point asked for again is the same run."""
        key = _key(settings)
        if key not in self._runs:
            conf = self.conf if not settings else _with_settings(self.conf, settings)
            if self.engine.name == "time_domain":
                options = dict(self.options)
                self._runs[key] = self.engine.run(conf, options.pop("stimulus"), options.pop("n_symbols"), **options)
            else:
                self._runs[key] = self.engine.run(conf, **self.options)
        return self._runs[key]

    def scope(self, **settings) -> RunScope:
        return RunScope(self, settings)

    def points(self, space, knobs=None, held=None) -> list[dict]:
        """The product of ``knobs``' values, keys ``"block.knob"``, over ``held``; less what ``space``'s constraints on those knobs
        refuse. With no knobs, the one point ``held``."""
        held = dict(held or {})
        if not knobs:
            return [held]
        names = list(knobs)
        rules = [] if space is None else [c for c in space.constraints if set(c.knobs) <= set(names)]
        out = []
        for values in itertools.product(*(knobs[n] for n in names)):
            point = {**held, **dict(zip(names, values))}
            if all(c.allows(point) for c in rules):
                out.append(point)
        return out

    def evaluate(self, points, objective, solvers=None, *, floor=-math.inf) -> list:
        """Each point run, in the order asked."""
        missing = set(getattr(objective, "needs", ())) - set(self.engine.observables)
        if missing:
            raise ValueError(f"{objective.name} reads {sorted(missing)}, which a {self.engine.name} run does not give")
        return [self.scope(**p).observe(objective, solvers, floor=floor) for p in points]

    def at(self, point, objective, solvers=None, space=None) -> RunOutcome:
        obs = self.evaluate([point], objective, solvers)[0]
        return self.chosen(point if obs.stage == "figure" else None, objective, solvers, int(obs.stage == "figure"), fallback=point)

    def chosen(self, point, objective, solvers, evaluated, *, fallback=None) -> RunOutcome:
        """The kept point and its run; with none, the outcome of a search that found no figure."""
        if point is None:
            return RunOutcome(dict(fallback or {}), None, None, evaluated)
        obs = self.scope(**point).observe(objective, solvers)
        return RunOutcome(dict(point), self.run(point), obs.figure, evaluated)

    def narrow(self, space, point):
        """``space`` with the knobs of ``point`` given, for a search inside a grid point: the knobs a run evaluator takes are
        not on the space, so it is the space itself."""
        return space


def _with_settings(conf, settings):
    """``conf`` with ``settings`` on its blocks; the configuration's record is the configuration's."""
    import dataclasses

    return dataclasses.replace(conf, link=conf.link.with_settings(settings))
