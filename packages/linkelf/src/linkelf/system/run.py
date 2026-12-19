"""The system loop's public entry: an engine runs a configured link, and a search happens only when one is asked for.

:func:`run_system` takes what :func:`~linkelf.system.config.configure` gives. A profile alone evaluates the settings given:
with no optimizer the run is :class:`~linkelf.engines.base.NoSearch`, one evaluation at the settings the link's blocks hold. An optimizer
is passed by name, and only it decides what to try.

**Two ways to evaluate.** A link built from a whole sheet goes through :func:`~linkelf.system.lower.lower` to the statistical engine's
evaluator, which is exact to the sheet, reports what a sheet's run reports, shares work between candidates and solves what no block
gives. Any other link is evaluated by running it: the engine's :meth:`~linkelf.engines.base.Engine.evaluator`
runs the link at each candidate's settings, a walk through its blocks' stages in the statistical engine
(:func:`~linkelf.engines.statistical.walk.walk`) and a run of symbols in the time domain. A search there reads the slicer margin
(:class:`~linkelf.engines.statistical.objective.Margin`) or the bit error ratio counted
(:class:`~linkelf.engines.timedomain.objective.Ber`), unless it is given another objective.

**Optimizers.** :class:`~linkelf.engines.base.GridSearch` evaluates a listed product of knobs, or every point a sheet permits, which is the
standard's best (93A.1.6); :class:`~linkelf.engines.base.BayesianSearch` a few, chosen as it goes, and its result is an estimate, which
:attr:`~linkelf.engines.base.SearchRecord.estimate` says; :class:`~linkelf.system.adapt.AdaptBetweenRuns` steps an adapter of the
link between runs.

**Scenarios.** The package cases of a sheet are scenarios of its setting space: a result holds one
:class:`ScenarioResult` per case, and :attr:`SystemResult.settings` and :attr:`SystemResult.link` are the worst case's.

Examples
--------
With no sheet the link is walked at the settings it holds:

>>> from linkelf.blocks import DecisionFeedback, Link, PamTransmitter, Sampler
>>> from linkelf.core.operators.distributions import pam_levels
>>> from linkelf.core.types import TimeBase
>>> from linkelf.engines.statistical.engine import StatisticalEngine
>>> from linkelf.system import configure
>>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
>>> tx = PamTransmitter("tx", tb, n_levels=2)
>>> link = Link.chain(tx, Sampler("sampler", tb, phase_samples=4 + tx.delay_samples), DecisionFeedback("dfe", pam_levels(2), tb))
>>> res = run_system(configure(link), StatisticalEngine())
>>> len(res.values["margin_db"]), res.link.link is not None, res.provenance.search.optimizer
(1, True, 'no_search')

A grid over the sampling phase, by the slicer margin:

>>> from linkelf.engines.base import GridSearch
>>> phases = [p + tx.delay_samples for p in (4.0, 5.0, 6.0)]
>>> best = run_system(configure(link), StatisticalEngine(), optimizer=GridSearch({"sampler.phase_samples": phases}))
>>> best.provenance.search.objective, best.provenance.search.evaluated
('margin', 3)
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass
from typing import Mapping

import numpy as np

from linkelf.blocks.analog import Ctle
from linkelf.blocks.link import Link
from linkelf.blocks.network import _piece_methods, touchstone_checks
from linkelf.blocks.paths import sampling_instant
from linkelf.blocks.receiver import DecisionFeedback, Sampler, SymbolFFE
from linkelf.engines.base import NoSearch, Objective, Optimizer, Result, SearchRecord, Solvers, check_solver_inputs
from linkelf.system.config import ConfiguredLink, at_settings
from linkelf.system.lower import lower
from linkelf.system.reference import _first, chosen_of_record, neutral_phase, to_time_domain_settings

__all__ = ["ScenarioResult", "SystemResult", "run_system"]

#: the Rx FFE's cursor gain: an axis of the search, and no block holds it
RX_GAIN = "rx_ffe.cursor_gain"


@dataclass(frozen=True)
class ScenarioResult:
    """What a run chose and evaluated for one scenario.

    Attributes
    ----------
    name : str
    settings : mapping
        Keys ``"block.knob"``: every setting, swept and solved, and the Rx FFE's cursor gain, which no block holds
        (``"rx_ffe.cursor_gain"``). :class:`~linkelf.engines.base.NoSearch` takes this. The sampler's phase holds the sampling
        instant with its fraction between grid samples where the search resolved one, so that the settings given
        back read the instant the search read.
    link : ConfiguredLink
        The link at those settings, ready for an engine.
    margin_db : float
    """

    name: str
    settings: Mapping[str, object]
    link: ConfiguredLink
    margin_db: float


@dataclass(frozen=True)
class SystemResult(Result):
    """A :class:`~linkelf.engines.base.Result`, with what the run settled on.

    Attributes
    ----------
    settings : mapping
        Of the worst scenario, as :attr:`ScenarioResult.settings`. With a walked or time-domain link: what its blocks hold.
    link : ConfiguredLink
        The link at those settings.
    scenarios : tuple of ScenarioResult
        One per scenario that reached a figure; empty on a link with no scenarios.
    verdict : str
        A design's run (its profile carries a builder): ``"pass"`` or ``"fail"`` from the statistical engine, the bit error ratio
        at most the target or not; from the time domain ``"pass"``, ``"fail"`` or ``"not proven"``, as its count proves
        (:func:`~linkelf.core.analysis.interference_tolerance.error_ratio_verdict`). Empty on any other run.
    target : float or None
        A design's run: the profile's target bit error ratio, ``DER_0``. None on any other run.
    search : mapping
        A design's run: what its profile's own receiver search found (its candidates, the setting chosen and its figure, the
        seconds it took); empty when the settings were given, and on any other run.
    """

    settings: Mapping[str, object] = dataclasses.field(default_factory=dict)
    link: ConfiguredLink | None = None
    scenarios: tuple[ScenarioResult, ...] = ()
    verdict: str = ""
    target: float | None = None
    search: Mapping[str, object] = dataclasses.field(default_factory=dict)


def _held(link: Link) -> dict:
    """What a link's blocks hold, as ``"block.knob"``."""
    return {f"{n}.{k}": v for n, b in link.blocks.items() for k, v in b.settings().items()}


def _point(link: Link, settings: Mapping[str, object]) -> dict:
    """``settings`` over what a sheet's link holds, in the terms of the statistical evaluator: see :meth:`Evaluator.at
    <linkelf.engines.statistical.evaluate.Evaluator.at>`. A sampler at the neutral phase gives no instant; one between grid samples
    gives the nearest sample and the fraction."""
    tx_name, ctle, sampler = link.through[0], _first(link, Ctle), _first(link, Sampler)
    held = _held(link) | dict(settings)
    tx = link.blocks[tx_name].with_settings(ffe_taps=held[f"{tx_name}.ffe_taps"])
    taps = np.atleast_1d(tx.ffe_taps)
    point = {"rx_gain": held.get(RX_GAIN), "tx_taps": taps, "tx_cursor": int(np.argmax(np.abs(taps)))}
    if ctle is not None:
        point["ctle"] = int(held[f"{ctle}.index"]) + 1
        shelf = held.get(f"{ctle}.shelf_index")
        point["lf"] = 1 if shelf is None else int(shelf) + 1
    block = link.blocks[sampler].with_settings(phase_samples=held[f"{sampler}.phase_samples"])
    if float(block.phase_samples) != neutral_phase(block.timebase.samples_per_ui) + tx.delay_samples:     # after the hold's delay
        point["sample"], fraction = sampling_instant(block, tx, 0)
        if fraction:
            point["fraction"] = fraction
    return point


def _per_scenario(settings, n: int) -> list:
    if settings is None or isinstance(settings, Mapping):
        return [settings or {}] * n
    settings = list(settings)
    if len(settings) != n:
        raise ValueError(f"settings for {len(settings)} scenarios, and the space has {n}")
    return settings


def _taps_not_held(link: Link, chosen: Mapping[str, object]) -> tuple:
    """A warning for each block that holds taps other than the ones the run solved, which it left out."""
    out = []
    for n in (_first(link, SymbolFFE), _first(link, DecisionFeedback)):
        block = None if n is None else link.blocks[n]
        held = None if block is None else np.atleast_1d(np.asarray(block.taps, dtype=float))
        solved = chosen.get(f"{n}.taps")
        if held is None or solved is None or held.size == 0 or (np.count_nonzero(held) == 1 and np.max(held) == 1):  # nothing given
            continue
        if held.shape != np.shape(solved) or not np.array_equal(held, np.asarray(solved, dtype=float)):
            out.append(f"{n}: the run solved its taps, and evaluated those: a run of the walk evaluates the taps a block holds")
    return tuple(out)


def _gain_not_held(conf, report) -> tuple:
    """A warning for a VGA that holds another gain than the one the run solved under the profile's ADC chain, which it left out (as :func:`_taps_not_held` for taps). ``report`` is the scenario's: its ``vga_gain_db``, the gain the run realized."""
    from linkelf.blocks.gain import Vga
    from linkelf.system.lower import _profile_chain

    chain = _profile_chain(conf.profile)
    n = _first(conf.link, Vga)
    if n is None or not chain or not chain.solved or report is None or "vga_gain_db" not in report:
        return ()
    held, solved = float(conf.link.blocks[n].setting.gain_db), float(report["vga_gain_db"])
    if held == solved:
        return ()
    return (f"{n}: the run solved its gain under the ADC chain (vga_gain_db 'solved'), {solved:.12g} dB, and evaluated that: the block "
            f"holds {held:.12g} dB, which a run of the walk evaluates",)


#: what sets, on a sheet's run, what an adapter of each kind would set
_SHEET_SETS = {"CtleAdaptation": "the sheet's search sets the CTLE's setting itself at every candidate (result.settings gives the one "
                                 "it chose)",
               "EqualizerAdaptation": "the sheet's run solves the Rx FFE's and the DFE's taps itself at every candidate (result.settings "
                                      "gives those it chose)",
               "GainControl": "the VGA's gain is the profile's ADC chain's (vga_gain_db)"}


def _adapters_left_out(conf) -> tuple:
    """A warning per adapter of a sheet's link: an adapter is not a block, so :func:`~linkelf.system.lower.lower` leaves
    it out, in any mode, with no refusal, and the sheet's run sets what it would set by its own rules. A gain control that configure
    settled is not named: what it set is on the VGA, which the sheet's run reads (a Live one's VGA is refused by lower)."""
    settled = conf.settled or {}
    other = "the sheet's run sets what it drives by its own rules"
    return tuple(f"{n}: a {type(a).__name__} ({getattr(a, 'mode', 'off')}) is an adapter, not a block, and a sheet's run leaves it out: "
                 f"{_SHEET_SETS.get(type(a).__name__, other)}; a time-domain run takes it"
                 for n, a in conf.link.adapters.items() if n not in settled)


def _on_the_sheet(conf, engine, search, objective, solvers, workers, keep_records, options) -> SystemResult:
    """The run of a link built from a whole sheet: lowered, and evaluated scenario by scenario."""
    setup = lower(conf, workers=workers, **options)
    space = conf.space
    scenarios = space.scenarios if space is not None and space.scenarios else ()
    resolved = search.resolved(lambda given: [_point(conf.link, g) for g in _per_scenario(given, len(scenarios) or 1)])
    result = engine.run(setup, True, optimizer=resolved, objective=objective, solvers=solvers)
    values = dict(result.values)
    records = values["cases"] if keep_records else values.pop("cases", [])
    done, reports = [], list(values.get("reports") or ())
    for k, rec in enumerate(records):
        if rec is None:
            continue
        chosen = to_time_domain_settings(chosen_of_record(rec, aggressors=bool(conf.link.aggressors)), conf.link)
        knobs = {**(scenarios[k].settings if scenarios else {}), **chosen}
        settings = knobs | ({RX_GAIN: rec.par.run.ffe_gain} if np.any(np.asarray(rec.par.ffe.use)) else {})
        done.append((ScenarioResult(scenarios[k].name if scenarios else "", settings, at_settings(conf, knobs), rec.margin_db),
                     reports[k] if k < len(reports) else None))
    at_worst = min(done, key=lambda s: s[0].margin_db, default=None)
    worst = None if at_worst is None else at_worst[0]
    done = [s for s, _ in done]
    held = (_taps_not_held(conf.link, worst.settings) + _gain_not_held(conf, at_worst[1])
            if worst is not None and isinstance(search, NoSearch) else ())
    held += _adapters_left_out(conf)                                     # an adapter the sheet's run leaves out
    prov = dataclasses.replace(result.provenance, warnings=result.provenance.warnings + held)
    return SystemResult(values, result.budget, prov, {} if worst is None else worst.settings, conf if worst is None else worst.link, tuple(done))


def _on_the_link(conf, engine, search, objective, solvers, options) -> SystemResult:
    """A search on a link that is not a sheet's: each candidate is a run of the link at its settings."""
    if solvers is not None:
        raise ValueError(f"{engine.name}: a run of a link solves what its blocks do; solvers are a sheet's evaluator's")
    if getattr(search, "sheet_only", False):
        raise ValueError(f"{search.name} walks a sheet's evaluator: give it a link built from a whole sheet, with the statistical engine")
    space = conf.space
    scenarios = space.scenarios if space is not None and space.scenarios else ()
    links = [at_settings(conf, s.settings) for s in scenarios] or [conf]
    resolved = search.resolved(lambda given: _per_scenario(given, len(links)))
    done = []
    for k, link in enumerate(links):
        outcome = resolved.for_scenario(k).search(engine.evaluator(link, **options), space, objective, solvers)
        if outcome.result is None:
            raise ValueError(f"{search.name}: no candidate had a figure ({objective.name})")
        at = outcome.conf if outcome.conf is not None else at_settings(link, outcome.settings)
        done.append((scenarios[k].name if scenarios else "", outcome, at))
    figures = [o.figure for _, o, _ in done]                     # the worst scenario stands for the run
    k = int(np.argmin(figures)) if objective.better(1.0, 0.0) else int(np.argmax(figures))
    name, outcome, at = done[k]
    held = _held(at.link)
    scen = tuple(ScenarioResult(n, _held(c.link), c, float(o.figure)) for n, o, c in done) if scenarios else ()
    values = dict(outcome.result.values) | {"candidates": sum(o.candidates for _, o, _ in done), "figure": outcome.figure}
    return SystemResult(values, outcome.result.budget, outcome.result.provenance, held, at, scen)


def run_system(conf: ConfiguredLink, engine, *, optimizer: Optimizer | None = None, objective: Objective | None = None,
               solvers: Solvers | None = None, workers: int | None = None, keep_records: bool = False, **options) -> SystemResult:
    """Run a configured link on an engine, with an optimizer if one is passed.

    Parameters
    ----------
    conf : ConfiguredLink
    engine : Engine
    optimizer : Optimizer, optional
        What chooses the settings. Default: :class:`~linkelf.engines.base.NoSearch`, one evaluation at the settings given. A search
        happens only when one is passed.
    objective : Objective, optional
        What the optimizer maximizes. Default: on a sheet's link its figure of merit; on any other link the slicer margin in the statistical
        engine and the counted bit error ratio in the time domain.
    solvers : Solvers, optional
        What it calls for the settings it does not choose, on a sheet's link. Default: the sheet's.
    workers : int, optional
        Processes of a search. Default: as :attr:`~linkelf.engines.statistical.setup.SheetSetup.workers`.
    keep_records : bool, default False
        Also return, per package case, a :class:`~linkelf.engines.statistical.records.CaseRecord` in ``values["cases"]``.
    **options
        On a sheet's link, :func:`~linkelf.system.lower.lower`'s keywords. Otherwise those of the engine's ``run``: a walk's, or a
        time-domain run's, with its ``stimulus`` and ``n_symbols``.

    Returns
    -------
    SystemResult
        ``provenance.config`` is how the link was configured and ``provenance.search`` what optimized it. A search on a link that is
        not a sheet's adds ``values["candidates"]`` and ``values["figure"]``, the kept point's.

    Raises
    ------
    ValueError
        A solver whose declared input the engine's runs do not produce (a pulse solver on the time domain, a capture
        solver on the statistical engine); solvers for a link that is not a sheet's, which solves what its blocks do; a search in which no candidate had a figure;
        settings for another count of scenarios; on a sheet's link, a Tx FFE or a gain that is not on the sheet's tables; an objective
        that reads what the engine's runs do not give.

    Notes
    -----
    With no search the Rx FFE and DFE taps of a sheet's link are solved at that one setting, and a provenance warning names a block that
    held others: the walk evaluates a block's taps (:meth:`StatisticalEngine.run
    <linkelf.engines.statistical.engine.StatisticalEngine.run>`). So is the gain of a VGA under an ADC chain whose gain is solved
    (``vga_gain_db`` ``"solved"``): a warning names a VGA that held another gain, with its gain and the solved one.
    Any other setting the sheet's run would leave out is refused (:func:`~linkelf.system.lower.lower`). An adapter of a sheet's
    link is not a block, so the sheet's run leaves it out in any mode, and a warning names it and what sets its settings instead (the
    sheet's search, or the profile's ADC chain); a gain control configure settled is on its VGA and is not named.

    **S-parameters from data.** Where the link's pieces hold S-parameters from data (``sparams=`` on a
    :class:`~linkelf.blocks.network.PackageNetwork`, :class:`~linkelf.blocks.network.BoardNetwork`,
    :class:`~linkelf.blocks.network.ConnectorNetwork` or a lumped part, or a :class:`~linkelf.blocks.network.TouchstoneNetwork`
    alone or in a group; not a channel block's own files), the result's warnings say what each file holds against what the run
    needs and whether each section's cascade is passive (:func:`~linkelf.blocks.network.touchstone_checks`: its span, its lowest
    frequency, its reference, its port order, its phase step and its passivity), and the provenance's
    ``methods`` name each piece with the model it took (parametric, or its files with their grids, references and port orders)
    and each such section with the modes it was cascaded in and the piece that set them. Nothing repairs the data, and causality
    is not checked. A link with no piece from data has its provenance as before.

    **A design's link.** Where the link's profile carries a builder (:attr:`Profile.builder <linkelf.profiles.base.Profile.builder>`:
    a reference design built by :func:`~linkelf.system.build.build_link`) and the run is given no objective and no solvers, the run is
    the design's own against its target: with no optimizer the profile's own receiver search finds the settings (the NRZ reference
    links' over their Tx FFE, CTLE, DFE and loop; the 100G PAM4 pluggable's over the CTLE settings of its ``g_DC`` within the
    profile's limits, its receiver solved at each), and :class:`~linkelf.engines.base.NoSearch` with settings runs at those (with none,
    at what the blocks hold). ``options`` are then the design's: ``stimulus``, ``n_symbols``, ``settle_ui``, ``seed`` and, on the
    NRZ links, ``error_propagation``. The result carries :attr:`SystemResult.verdict`, :attr:`SystemResult.target` and
    :attr:`SystemResult.search`; ``provenance.search`` names the optimizer ``"profile_search"`` or ``"no_search"``. Another
    optimizer, an objective or solvers run the link as any other.
    """
    check_solver_inputs(engine, solvers)
    design = _design(conf, optimizer, objective, solvers)
    if design is not None:
        return _file_checks(_design_run(conf, engine, design, optimizer, options), conf)
    return _file_checks(_run_link(conf, engine, optimizer=optimizer, objective=objective, solvers=solvers, workers=workers,
                                  keep_records=keep_records, **options), conf)


def _file_checks(result: SystemResult, conf: ConfiguredLink) -> SystemResult:
    """The result with what the link's S-parameter data hold against the run in its warnings
    (:func:`~linkelf.blocks.network.touchstone_checks`) and each piece's model in its provenance's methods;
    the same result when the link holds no data."""
    said = [w for w in touchstone_checks(conf.link, rules=getattr(conf.engine, "section_rules", None)) if w not in result.provenance.warnings]
    pieces = tuple(m for m in _piece_methods(conf.link) if m not in result.provenance.methods)
    if not said and not pieces:
        return result
    return dataclasses.replace(result, provenance=dataclasses.replace(result.provenance, warnings=(*result.provenance.warnings, *said),
                                                                      methods=(*result.provenance.methods, *pieces)))


def _design(conf: ConfiguredLink, optimizer, objective, solvers):
    """The builder whose run a design's link takes (:func:`run_system`'s notes), or None."""
    if objective is not None or solvers is not None or conf.reference_options or conf.profile is None:
        return None
    if optimizer is not None and not isinstance(optimizer, NoSearch):
        return None
    from linkelf.system._designs import builder_of

    design = builder_of(conf.profile)
    return design if design is not None and design.run is not None else None


def _design_run(conf: ConfiguredLink, engine, design, optimizer, options) -> SystemResult:
    """A design's run: its profile's search, or the settings a :class:`~linkelf.engines.base.NoSearch` gives."""
    unknown = sorted(set(options) - set(design.run_options))
    if unknown:
        raise ValueError(f"{conf.profile.name}: the design's run takes {list(design.run_options)}, not {unknown}")
    settings = None
    if optimizer is not None:
        if optimizer.settings is not None and not isinstance(optimizer.settings, Mapping):
            raise ValueError(f"{conf.profile.name}: a design's link has one scenario; give NoSearch one mapping of settings")
        settings = dict(optimizer.settings or {})
    result = design.run(conf, engine, conf.profile, settings=settings, **options)
    found = result.search.get("candidates", ())
    record = SearchRecord("profile_search" if optimizer is None else "no_search", () if optimizer is None else optimizer.options(), "",
                          (), "" if conf.space is None else conf.space.digest(),
                          int(found) if isinstance(found, (int, np.integer)) else len(found), False)
    return dataclasses.replace(result, provenance=dataclasses.replace(result.provenance, search=record))


def _run_link(conf: ConfiguredLink, engine, *, optimizer: Optimizer | None = None, objective: Objective | None = None,
              solvers: Solvers | None = None, workers: int | None = None, keep_records: bool = False, **options) -> SystemResult:
    """:func:`run_system` on any link, a design's included, as its blocks and the optimizer say (a design's run takes it for its
    own evaluations)."""
    check_solver_inputs(engine, solvers)
    search = NoSearch() if optimizer is None else optimizer
    if engine.name == "statistical" and conf.reference_options:
        result = _on_the_sheet(conf, engine, search, objective, solvers, workers, keep_records, options)
    elif isinstance(search, NoSearch) and search.settings is None and objective is None and solvers is None:
        plain = engine.run(conf, **options)
        result = SystemResult(plain.values, plain.budget, plain.provenance, _held(conf.link), conf)
    else:
        objective = engine.objective() if objective is None else objective
        result = _on_the_link(conf, engine, search, objective, solvers, options)
    given = () if solvers is None else tuple(f"{f.name}={getattr(getattr(solvers, f.name), 'name', '')}" for f in dataclasses.fields(solvers)
                                             if getattr(solvers, f.name) is not None)
    record = SearchRecord(search.name, search.options(), getattr(objective, "name", ""), given, "" if conf.space is None else conf.space.digest(),
                          int(result.values.get("candidates", 0)), bool(getattr(search, "estimate", False)))
    return dataclasses.replace(result, provenance=dataclasses.replace(result.provenance, search=record))
