"""The statistical engine: :class:`StatisticalEngine`, whose ``run`` is its one entry.

From a channel set (THRU, FEXT and NEXT aggressors) and a parameter set the engine finds the best
reference-receiver setting and reports the slicer margin at the detector error ratio (``margin_db``, by the method of IEEE 802.3
Annex 93A), the noise budget behind it and the companion figures (ERL, ICN, VEO, eye width, ...). The engine follows the IEEE 802.3
text where it says something and LinkElf's documented choices elsewhere.

A run takes a configured link and evaluates the settings its blocks hold, through their stages. While every curve of the link is
linear that is its pulse (:func:`~linkelf.engines.statistical.walk.walk`); a link with any other curve, an optical
link's square law or a driver's compression, is taken by its symbol patterns (:func:`~linkelf.engines.statistical.patterns.pattern_walk`), or with ``nonlinear="linearized"`` by the labelled linearized screen
(:func:`~linkelf.engines.statistical.patterns.linearized_walk`). The pattern path's result also gives the symbol and bit error ratios,
which the ``Ber`` objective reads. On a link that precodes both paths take the precoder and decoder as off and warn
(:func:`~linkelf.engines.statistical.walk.precoding_stages`): the error ratios a run gives are the detector's, named
``detector_ser``, ``detector_ber`` (and ``detector_ser_error``, ``detector_level_ser``), and an objective that reads ``ser`` or ``ber``,
the decoded error ratio there, is refused, as it is on a sheet's setup, whose run gives none. :func:`~linkelf.system.run.run_system`
is the entry that adds an optimizer: it takes a link built from a sheet to a
:class:`~linkelf.engines.statistical.setup.SheetSetup` (:func:`~linkelf.system.lower.lower`), and an optimizer given to ``run`` chooses on
that. :func:`~linkelf.engines.statistical.setup.sheet_setup` reads a setup straight from a sheet's command line and config sheet.

Parallel search: ``sheet_setup(..., workers=4)`` (or :attr:`~linkelf.engines.statistical.setup.SheetSetup.workers`)
lets an optimizer that can run on a process pool evaluate the equalizer candidates on a "spawn" pool (macOS, Windows,
Linux; :func:`~linkelf.engines.statistical.search.optimize`, Notes). ``workers=None`` (the default) uses ``LINKELF_WORKERS``
if set, else ``os.cpu_count()`` capped at 8; 1 is serial. The result is bit-identical to the serial one for any worker count;
the provenance records the count used.

Profiles reach a run through :func:`~linkelf.system.config.configure`: the annex and methods a profile selects replace the inference
from the config, and the provenance copies what configure recorded: the profile names, the annex, the methods
(:attr:`~linkelf.engines.base.Provenance.methods`) and the procedure overrides. Without a profile the engine infers the annex from the
config, and the provenance says so. A setup's result has ``values["reports"]``, one record per package case
(:func:`~linkelf.engines.statistical.report.fill_report`).
"""

from __future__ import annotations

import copy
import math
from importlib.metadata import PackageNotFoundError, version

import numpy as np

from linkelf._reference import COM_REFERENCE_VERSION
from linkelf.engines.base import Engine, Provenance, Result, RunEvaluator, check_solver_inputs
from linkelf.engines.statistical._records import truth
from linkelf.engines.statistical.flow import RunResult, run_setup
from linkelf.engines.statistical.setup import SheetSetup, SetupError

__all__ = ["StatisticalEngine", "statistical_noise_definitions", "VALIDATED_AGAINST"]

VALIDATED_AGAINST = ("IEEE 802.3 COM reference code 4.17.0: 104 cases (14 recorded cases, 19 coverage cases and the 71-case matrix); "
                     "equivalence mode reproduces it, clean mode differs only by registered quirks")


def _linkelf_version() -> str:
    try:
        return version("linkelf")
    except PackageNotFoundError:  # pragma: no cover - source tree without install
        return ""


def _scalar(x):
    a = np.asarray(x)
    return float(np.real(a.ravel()[0])) if a.size else float("nan")


_BUDGET = {  # report field -> budget name (V, at the slicer, after equalization)
    "sgm_TX": "sigma_tx_v", "sgm_N": "sigma_rx_v", "sgm_rjit": "sigma_rj_v", "sgm_G": "sigma_gaussian_v",
    "sgm_p_DD": "sigma_dd_jitter_v", "sgm_isi": "sigma_isi_v", "sgm_xt": "sigma_xtalk_v", "sgm_Q": "sigma_adc_v",
    "sgm_clip": "sigma_clip_v",
}


def statistical_noise_definitions(par) -> str:
    """The noise definitions the statistical engine evaluates for a parameter set: ``"physical"``
    (Annex 178A's S_tn and S_rn, for an Rx FFE optimized by MMSE) or ``"slicer"`` (Eq. (93A-30) and
    (93A-35), for every other receiver). The engine's noise follows the receiver, not the profile; a
    profile whose ``noise_placement`` differs gets a provenance warning.

    Examples
    --------
    >>> from linkelf.core.parameters import Parameters
    >>> par = Parameters()
    >>> par.ffe.opt_method, par.ffe.use = "MMSE", True
    >>> statistical_noise_definitions(par)
    'physical'
    >>> par.ffe.opt_method = "FV-LMS"
    >>> statistical_noise_definitions(par)
    'slicer'
    """
    rx_ffe = 0 if par.ffe.use is None else par.ffe.use
    return "physical" if str(par.ffe.opt_method) == "MMSE" and bool(np.any(np.asarray(rx_ffe))) else "slicer"


def _noise_warnings(setup: SheetSetup, m, rec) -> tuple:
    out = []
    evaluated = statistical_noise_definitions(setup.par)
    if m.noise_placement != evaluated:
        who = "the profile places" if rec is not None else f"annex {m.annex} ({setup.annex_origin}) places"
        out.append(f"{who} noise '{m.noise_placement}' but the statistical engine evaluates the "
                   f"'{evaluated}' definitions for this receiver (FFE_OPT_METHOD = {setup.par.ffe.opt_method}, "
                   f"Rx FFE {'on' if truth(setup.par.ffe.use) else 'off'}); a profile names the method with "
                   "ProcedureOverride('noise_placement', ..., method=...)")
    if rec is not None and rec.noise_set == "physical":
        out.append("the profile's noise set is 'physical': the statistical engine evaluates the standard's noise "
                   "definitions; physical noise declarations apply to the time-domain engine")
    return tuple(out)


def _pdf_bin_notes(reports) -> tuple:
    """One warning for a run whose final PDFs' bin took its floor in any package case (each report's ``pdf_bin_floor``,
    :func:`~linkelf.engines.statistical.candidate.pdf_bin`), naming the cases; none otherwise. A search's candidates
    below the floor are scored on it and say nothing."""
    from linkelf.engines.statistical.candidate import PdfBin, _pdf_bin_warning

    held = [(i, r["pdf_bin_floor"]) for i, r in enumerate(reports, start=1) if r.get("pdf_bin_floor") is not None]
    if not held:
        return ()
    f = min((h[1] for h in held), key=lambda b: b.A_s_v / b.peak_v)   # the case furthest below, for the figures the warning gives
    where = f"package case{'s' if len(held) > 1 else ''} {', '.join(str(k) for k, _ in held)}"
    return (_pdf_bin_warning(where, PdfBin(f.bin_v, True, f.A_s_v / 1000), f.A_s_v, f.peak_v),)


def _polarity_notes(reports) -> tuple:
    """One warning for a sheet's run whose receiver corrected the through channel's polarity (each report's ``polarity_corrected``,
    :func:`~linkelf.engines.statistical.flow._through_polarity`), naming the package cases; none otherwise."""
    from linkelf.engines.base import _polarity_note

    held = [(i, r["polarity_corrected"]) for i, r in enumerate(reports, start=1) if r.get("polarity_corrected") is not None]
    if not held:
        return ()
    note = held[0][1]
    where = f"package case{'s' if len(held) > 1 else ''} {', '.join(str(k) for k, _ in held)}"
    how = (f"the largest sample of the through channel's unequalized pulse, the one its cursor search reads, {note.peak_v:+.4g} V at "
           f"sample {note.sample}, in {where}")
    return (_polarity_note("the sheet's receiver", how, negated_from="the sampler's output (the through channel's responses negated)",
                           figure="every candidate's figure, the margin among them,"),)


def _adc_chain_notes(setup: SheetSetup, reports) -> tuple[tuple, tuple]:
    """Provenance of an ADC chain: the option line, and a warning per package case whose clip probability
    is above P_qc with a range that is given, or that the VGA's limits moved off the rule.
    The reported probability is the at-the-ADC form, so a range is judged by what clips; the rule's level
    has no warning of its own, by construction."""
    c = setup.adc_chain
    warnings = ()
    if setup.adc_clipping_forced:
        warnings += ("the reference code's form forces adc_clipping off: the IEEE 802.3 COM reference code models no clipping",)
    if c is None:
        return (), warnings
    gain = "solved per candidate" if c.solved else f"{c.gain_db:g} dB"
    fixed = "the clip rule" if c.full_scale_v is None else f"full scale {c.full_scale_v:g} V, VGA gain {gain}"
    if c.clip_backoff_db:
        fixed += f", clip backoff {c.clip_backoff_db:g} dB"
    options = (f"ADC range: {fixed}, source {c.source}; adc_clipping = {c.clipping}",)
    for i, r in enumerate(reports, start=1):
        p = r.get("adc_clip_probability")
        if p is None or not (c.source == "given" or r.get("vga_gain_limited")):
            continue
        p_qc = float(setup.par.rx.p_qc)
        if p > p_qc:
            what = ("the saturation error is modelled as additive white noise (adc_clipping = 'tail')"
                    if c.clipping == "tail" else "clipping distortion is not modelled (adc_clipping = 'off')")
            warnings += (f"package case {i}: the ADC clips with probability {p:.3g} at +-{r['peak_clip']:.4g} V "
                         f"(referred to the VGA's input), above P_qc = {p_qc:g}; {what}",)
    return options, warnings


#: the error ratios a run of a link gives when it reads them (a level table or set thresholds, or a link taken by its patterns); on a
#: link that precodes they are the detector's, and are given with the prefix ``detector_``
_ERROR_RATIOS = ("ser", "ber", "ser_error", "level_ser")

#: what an objective reads that is a link's error ratio: on a link that precodes, the decoded one
_DECODED = frozenset(("ser", "ber"))


def _at_the_detector(values: dict, precoded) -> dict:
    """A run's values on a link that precodes (``precoded``: :func:`~linkelf.engines.statistical.walk.precoding_stages`), its error
    ratios named as the detector's: ``detector_ser`` for ``ser``, and so for ``ber``, ``ser_error`` and ``level_ser``. The plain
    names would read as the link's error ratio, which there is the decoded one, and a statistical run does not give it. ``values``
    itself when the link does not precode."""
    if not precoded:
        return values
    return {(f"detector_{k}" if k in _ERROR_RATIOS else k): v for k, v in values.items()}


def _error_ratio_refusal(objective, precoded=(), *, sheet: bool = False) -> str:
    """Why the statistical engine refuses an objective that reads a link's error ratio: on a link that precodes it is the decoded one,
    which the engine does not give; a sheet's run gives none."""
    read = " and ".join(sorted(set(getattr(objective, "needs", ())) & _DECODED))
    out = f"the {objective.name!r} objective reads {read}, the error ratio a run counts"
    if precoded:
        out += (f", which on a link that precodes ({', '.join(n for n, _ in precoded)}) is the decoded one: the statistical engine takes "
                "the precoding as off and gives the error ratio at the detector only" + ("" if sheet else " (detector_ser, detector_ber)")
                + ", since the decoded one depends on the bursts of a DFE's error propagation, which it does not model")
        out += "; a sheet's run gives none: it reads the slicer margin and its figure of merit" if sheet else ""
    elif sheet:
        out += ", which a sheet's run does not give: it reads the slicer margin and its figure of merit"
    return out + (". Count it in the time-domain engine (TimeDomainEngine), which decodes a precoded lane's decisions and counts them "
                  "against the symbols sent")


class _PrecodedRunEvaluator(RunEvaluator):
    """A run evaluator of a link that precodes: an objective that reads the link's error ratio, the decoded one there, is refused with
    the reason, before any run."""

    def __init__(self, engine, conf, precoded, **options):
        super().__init__(engine, conf, **options)
        self.precoded = tuple(precoded)

    def evaluate(self, points, objective, solvers=None, *, floor=-math.inf) -> list:
        if set(getattr(objective, "needs", ())) & _DECODED:
            raise ValueError(_error_ratio_refusal(objective, self.precoded))
        return super().evaluate(points, objective, solvers, floor=floor)


class StatisticalEngine(Engine):
    """The channel operating margin of IEEE 802.3 Annex 93A as a LinkElf engine.

    Examples
    --------
    >>> StatisticalEngine().name
    'statistical'
    """

    name = "statistical"
    observables = frozenset(("margin_db", "A_s", "A_ni", "cursor", "pulses", "pdf", "cdf", "xt_phases"))
    #: its solvers act on a candidate's pulse response
    produces = frozenset({"pulse"})

    def evaluator(self, conf, **options):
        """An evaluator of ``conf`` that runs it at each candidate's settings. A link whose curves are not all linear is taken by its
        patterns, whose runs also give the error ratios (``"ser"``, ``"ber"``), so the ``Ber`` objective applies to it; so does a
        walk read side by side, with a level table or set thresholds. A link that precodes gives the error ratios at
        the detector only (``"detector_ser"``, ``"detector_ber"``), and an objective that reads the link's error ratio,
        the decoded one there, is refused with a message that names the time-domain engine."""
        from linkelf.engines.statistical.patterns import by_patterns
        from linkelf.engines.statistical.walk import by_sides, precoding_stages

        engine = self
        precoded = precoding_stages(conf.link)
        if by_patterns(conf.link) or by_sides(conf.link):
            engine = copy.copy(self)
            engine.observables = self.observables | ({"detector_ser", "detector_ber"} if precoded else {"ser", "ber"})
        return _PrecodedRunEvaluator(engine, conf, precoded, **options) if precoded else RunEvaluator(engine, conf, **options)

    def objective(self):
        """The slicer margin (:class:`~linkelf.engines.statistical.objective.Margin`): what a search of a link's runs maximizes when it is not
        told."""
        from linkelf.engines.statistical.objective import Margin

        return Margin()

    def _walk(self, conf, **options) -> Result:
        """A configured link at its blocks' settings, through their stages (:func:`~linkelf.engines.statistical.walk.walk`), or by
        its patterns when a curve is not linear (:mod:`~linkelf.engines.statistical.patterns`)."""
        from linkelf.engines.statistical.patterns import by_patterns
        from linkelf.engines.statistical.walk import precoding_stages, refuse_time_domain_stages, walk

        nonlinear = options.pop("nonlinear", "patterns")
        if nonlinear not in ("patterns", "linearized"):
            raise ValueError(f"nonlinear is 'patterns' or 'linearized', not {nonlinear!r}")
        refuse_time_domain_stages(conf.link)
        if by_patterns(conf.link):
            return self._patterns(conf, nonlinear, **options)
        r = walk(conf, **options)
        precoded = precoding_stages(conf.link)
        values = {"margin_db": [r.margin_db], "A_s": r.A_s, "A_ni": r.A_ni, "cursor": r.cursor, "pulses": r.pulses, "pdf": r.pdf, "cdf": r.cdf,
                  "xt_phases": r.xt_phases}
        if r.levels_v is not None:                                    # read side by side
            values.update(levels_v=r.levels_v, thresholds_v=r.thresholds_v, margins_db=r.margins.margin_db, ser=r.ser, ber=r.ber,
                          level_ser=r.level_ser)
        if r.clock is not None:                                       # a bang-bang clock recovery's operating point
            values["clock"] = r.clock
        if r.interpolator is not None:                                # what a clock recovery's phase interpolator adds
            values["interpolator"] = r.interpolator
        if r.mlse is not None:                                        # a sequence detector's figure (178A.1.10)
            values["mlse"] = r.mlse
        values = _at_the_detector(values, precoded)                  # a precoded link's error ratios are the detector's
        budget = {k: float(np.real(r.budget[k])) for k in ("sigma_N", "sigma_TX", "sigma_rjit", "sigma_G") if k in r.budget}
        return Result(values=values, budget=budget, provenance=Provenance(engine="statistical", warnings=r.warnings, linkelf_version=_linkelf_version(),
                                                                          config=conf.record))

    def _patterns(self, conf, nonlinear, **options) -> Result:
        """A link whose curves are not all linear: by its patterns, or by the labelled linearized screen."""
        from linkelf.engines.statistical.patterns import linearized_walk, pattern_walk
        from linkelf.engines.statistical.walk import precoding_stages

        precoded = precoding_stages(conf.link)                       # its error ratios are the detector's
        if nonlinear == "linearized":
            r = linearized_walk(conf, **options)
            w = r.walk
            values = {"margin_db": [w.margin_db], "A_s": w.A_s, "A_ni": w.A_ni, "cursor": w.cursor, "pulses": w.pulses, "pdf": w.pdf, "cdf": w.cdf,
                      "xt_phases": w.xt_phases, "ser": r.ser, "ber": r.ber, "method": "linearized", "label": r.label}
            values = _at_the_detector(values, precoded)
            budget = {k: float(np.real(w.budget[k])) for k in ("sigma_N", "sigma_TX", "sigma_rjit", "sigma_G") if k in w.budget}
            return Result(values=values, budget=budget, provenance=Provenance(
                engine="statistical", warnings=r.warnings, linkelf_version=_linkelf_version(), config=conf.record,
                methods=(("nonlinear", "linearized"),)))
        r = pattern_walk(conf, **options)
        values = {"margin_db": [r.margin_db], "ser": r.ser, "ber": r.ber, "ser_error": r.ser_error, "pdf": r.pdf, "cdf": np.cumsum(r.pdf.y),
                  "level_pdfs": r.pdfs, "levels_v": r.levels_v, "thresholds_v": r.thresholds_v, "level_ser": r.level_ser,
                  "margins_db": r.margins.margin_db, "window": r.window, "method": "patterns", "label": r.label}
        if r.clock is not None:                                       # a clock recovery's lock, gain and jitter
            values["clock"] = r.clock
        values = _at_the_detector(values, precoded)
        budget = {f"sigma_{k}": float(np.sqrt(np.mean(np.square(v)))) for k, v in r.budget.items()}
        return Result(values=values, budget=budget, provenance=Provenance(
            engine="statistical", warnings=r.warnings, linkelf_version=_linkelf_version(), config=conf.record,
            methods=(("nonlinear", "patterns"), ("window", r.window.method))))

    def run(self, conf, keep_records: bool = False, *, optimizer=None, objective=None, solvers=None, **options) -> Result:
        """Evaluate a configured link at the settings it holds, or let an optimizer choose on a sheet's setup.

        Parameters
        ----------
        conf : ConfiguredLink or SheetSetup
            A :class:`~linkelf.system.config.ConfiguredLink` is evaluated at the settings its blocks hold, through their stages
            (:func:`~linkelf.engines.statistical.walk.walk`). A :class:`SheetSetup` holds a sheet's ranges, not settings, so it needs
            ``optimizer``: :func:`~linkelf.system.run.run_system` is the way there from a link.
        keep_records : bool, default False
            With a setup, also return, per package case, a :class:`~linkelf.engines.statistical.records.CaseRecord`
            (pulse responses, chosen setting, noise spectra and sigma terms, PDFs and CDF, the
            parameter set, an ``eye_contours(ber)`` helper) in ``values["cases"]``.
        optimizer : Optimizer, optional
            With a setup: what chooses the settings. A search happens only when one is given.
        objective : Objective, optional
            With a setup: what it maximizes. Default: the sheet's figure of merit.
        solvers : linkelf.engines.base.Solvers, optional
            With a setup: the solvers it calls. Default: the sheet's. One that declares another input than a pulse response
            is refused (:func:`~linkelf.engines.base.check_solver_inputs`).
        **options
            With a configured link, :func:`~linkelf.engines.statistical.walk.walk`'s; with one whose curves are not all linear,
            :func:`~linkelf.engines.statistical.patterns.pattern_walk`'s, and ``nonlinear``: ``"patterns"`` (the default) or
            ``"linearized"``, the labelled screen (:func:`~linkelf.engines.statistical.patterns.linearized_walk`).

        Returns
        -------
        Result
            ``values``: ``margin_db`` (per package case), ``reports`` (per package case, see
            :func:`~linkelf.engines.statistical.report.fill_report`), ``eq_failed``, ``sigma_bn`` (Rx calibration),
            ``candidates`` (settings evaluated), ``seconds`` and, with ``keep_records``, ``cases`` (one record per package case). ``budget``: the noise terms (RMS at the slicer, V) of the package case
            with the lowest margin. ``provenance``: the config, the overrides (with
            ``mmse_tap_limits = 'constrained'`` when the setup asks for it), the search's worker count (``workers``) and
            what the engine was validated against, ``annex``: the annex whose procedures were used
            (the profile's, given, or inferred from the config) and ``methods``: the
            named method of each procedure. With a profile: its names first in ``profiles``, its
            procedure overrides in ``overrides``, and a warning when its noise
            placement is not what the engine evaluates for the receiver
            (:func:`statistical_noise_definitions`). With an ADC chain (a profile's ``adc_full_scale_v``,
            ``adc_clip_backoff_db``, ``vga_gain_db``, ``adc_clipping``;
            :mod:`linkelf.engines.statistical.noise`): each report adds
            ``adc_clip_probability`` (at the clip level in force, both tails, in the at-the-ADC form),
            ``adc_range_source``, ``adc_full_scale_v``, ``vga_gain_db``, ``vga_gain_limited``, ``sgm_clip_at_adc`` and ``sgm_clip``
            (sigma_c at the ADC and after the Rx FFE, 0 with clipping off), and the provenance warns
            when a given range clips above P_qc. A run whose annex is 178A, or that names its switches toward the text of
            Annex 178A (the setup's ``text_switches``, :class:`linkelf.core.methods.TextSwitches`), has an override that
            names the switches it took and how (``text_switches = <switches or none> (<the annex's default or given>)``). A run whose receiver corrected an inverting through channel's polarity (:mod:`~linkelf.engines.statistical.flow`) says so in its warnings, and its reports hold ``polarity_corrected``; a
            walk's, the pattern path's and the screen's warnings say so of a link that inverts.

        Raises
        ------
        SetupError
            A setup with no optimizer: nothing says which of its settings to evaluate.
        TypeError
            A configured link with an optimizer: :func:`~linkelf.system.run.run_system` takes those.
        ValueError
            With a setup, an objective that reads an error ratio (``ser``, ``ber``), which a sheet's run does not give; the message
            names the time-domain engine, and a link that precodes.

        Notes
        -----
        On a configured link that precodes, the error ratios in ``values`` are the detector's, with the prefix ``detector_``.
        A setup that :func:`~linkelf.system.lower.lower` made from such a link holds them in
        :attr:`SheetSetup.precoded <linkelf.engines.statistical.setup.SheetSetup.precoded>`, and its provenance gives the walk's warning.
        """
        if not isinstance(conf, SheetSetup):
            if optimizer is not None or objective is not None or solvers is not None:
                raise TypeError("an optimizer runs on a link through run_system")
            return self._walk(conf, **options)
        if optimizer is None:
            raise SetupError("a sheet's setup holds ranges, not settings: a search has to be asked for")
        check_solver_inputs(self, solvers)
        if objective is not None and set(getattr(objective, "needs", ())) & _DECODED:
            raise ValueError(_error_ratio_refusal(objective, conf.precoded, sheet=True))
        run: RunResult = run_setup(conf, optimizer, keep_records, objective=objective, solvers=solvers)
        reports = [c.report for c in run.cases]
        com = [_scalar(r.get("margin_db", np.nan)) for r in reports]
        budget = {}
        if reports and any(np.isfinite(com)):
            worst = reports[int(np.nanargmin(com))]
            budget = {name: _scalar(worst[k]) for k, name in _BUDGET.items() if k in worst and np.size(worst[k])}
        from linkelf.engines.statistical.walk import precoding_warning

        warnings = (precoding_warning(conf.precoded),) if conf.precoded else ()       # the link's, taken as off
        warnings += ("equalization failed: no candidate setting gave a figure of merit",) if run.eq_failed else ()
        options = () if conf.mmse_tap_limits == "sequential" else (f"mmse_tap_limits = '{conf.mmse_tap_limits}'",)
        m = conf.resolved_methods
        options += (f"annex = {m.annex} ({conf.annex_origin}): FOM crosstalk {m.fom_xtalk}, DFE floating banks "
                    f"{m.dfe_bank_placement}, noise placement {m.noise_placement}",)
        rec = conf.record
        sheet = (str(conf.config_file),) if conf.config_file else ()            # the sheet's path, where the run names one
        profiles = sheet if rec is None else rec.names + sheet
        if rec is not None:
            options += rec.overrides
        warnings += _noise_warnings(conf, m, rec)
        warnings += _pdf_bin_notes(reports)
        warnings += _polarity_notes(reports)                          # an inverting through channel corrected
        chain_options, chain_warnings = _adc_chain_notes(conf, reports)
        options += chain_options
        warnings += chain_warnings
        switches = conf.resolved_text_switches  # the switches toward the text of Annex 178A the run took
        if switches.any() or conf.text_switches is not None or m.annex == "178A":
            options += (f"text_switches = {', '.join(switches.applied()) or 'none'} ({conf.text_switches_origin})",)
        applied = conf._quirks.applied_ids()
        if applied:
            options += (f"_quirks = IEEE 802.3 COM reference code {COM_REFERENCE_VERSION}: {len(applied)} quirks",)
        prov = Provenance(engine="statistical", profiles=profiles,
                          overrides=tuple(str(v) for v in conf.overrides.values()) + options,
                          validated_against=VALIDATED_AGAINST, linkelf_version=_linkelf_version(), warnings=warnings,
                          _quirks=applied, _quirks_reference=COM_REFERENCE_VERSION if applied else "",
                          workers=run.workers, annex=m.annex, methods=tuple(m.as_dict().items()), config=rec)
        values = {"margin_db": com, "reports": reports, "eq_failed": run.eq_failed, "sigma_bn": run.sigma_bn,
                  "candidates": run.candidates, "seconds": run.seconds}
        if keep_records:
            values["cases"] = [c.record for c in run.cases]
        return Result(values=values, budget=budget, provenance=prov)
