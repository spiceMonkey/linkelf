"""The statistical engine's top-level flow: per scenario, channels to the slicer margin.

:class:`SetupEvaluator` holds one setup, prepared once: the channels and what survives from one pass to the next. A pass walks the
scenarios, the package cases of the sheet: load and package the channels, TDR and ERL, frequency-domain
figures, time-domain responses, the optimizer it was given, the chosen setting, the interference-and-noise PDF, the margin and the report.

:class:`Calibration` is an optimizer around another: in receiver calibration (``par.calibration.rx`` or ``par.calibration.psd``) the
pass repeats with a calibration noise level ``sigma_bn``, searched until COM lands within 0.1 dB of the pass threshold (93A.2 adjusts
sigma_bn until the target COM is reached).

A search has to be asked for: :func:`run_setup` takes the optimizer.

An inverting through channel: a channel whose unequalized pulse's largest sample is below 0 (its receive pair swapped,
a negative amplitude) is corrected before each search, as a trained receiver corrects a lane's polarity (IEEE P802.3dj D3.3 178B.7.7,
a draft): the through channel's responses are read negated (:func:`_through_polarity`), so the cursor search, every candidate's figure
and COM are the channel's not inverted (to rounding: the receive pair swapped in a file negates SDD21 by another order of sums). The
crosstalk channels and the noise are symmetric about 0 and left as they are. Each report then holds ``polarity_corrected`` (the sample
read), and the run warns once (:meth:`StatisticalEngine.run <linkelf.engines.statistical.engine.StatisticalEngine.run>`).

The flow has no display, file output or interactive prompts.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field

import numpy as np

from linkelf.core.operators import transforms as R
from linkelf.engines.base import NoSearch, Optimizer
from linkelf.engines.space import Scenario
from linkelf.engines.statistical import channels as CH
from linkelf.engines.statistical import noise as SN
from linkelf.engines.statistical import report as RP
from linkelf.engines.statistical import search as SR
from linkelf.engines.statistical._records import empty, quirks, truth, vec
from linkelf.engines.statistical.records import CaseRecord, Rec, _case_record
from linkelf.engines.statistical.setup import SheetSetup, SetupError

__all__ = ["CaseResult", "RunResult", "builds_responses", "SetupEvaluator", "Calibration", "run_setup", "one_feedback_tap"]

#: the knob of a sheet's channel that a package case sets
PACKAGE_CASE = "channel.package_case"


@dataclass
class CaseResult:
    """One package case: the report and the working records behind it."""

    report: Rec
    search: Rec | None = None
    noise: Rec | None = None
    figures: Rec | None = None
    record: CaseRecord | None = None  #: with ``keep_records``: see :mod:`~linkelf.engines.statistical.records`


@dataclass
class RunResult:
    """A sheet's run, from :func:`run_setup`: what :meth:`StatisticalEngine.run
    <linkelf.engines.statistical.engine.StatisticalEngine.run>` reads its result from.

    Attributes
    ----------
    cases : list of CaseResult
        One per package case, in the sheet's order: its report and the working records behind it.
    eq_failed : bool, default False
        No candidate setting of a search gave a figure of merit; the cases are those reached.
    sigma_bn : float, default 0
        The receiver calibration's noise, in V, as searched (93A.2); 0 on a run that is not a calibration.
    seconds : float, default 0
        The run's wall-clock time.
    candidates : int, default 0
        The candidates evaluated to a figure of merit, over every search of the run.
    workers : int, default 1
        The processes of the equalizer search (``par.run.workers``).
    annex : str, default ""
        The annex whose procedures were used (:attr:`SheetSetup.resolved_annex
        <linkelf.engines.statistical.setup.SheetSetup.resolved_annex>`).
    """

    cases: list = field(default_factory=list)
    eq_failed: bool = False
    sigma_bn: float = 0.0
    seconds: float = 0.0
    candidates: int = 0
    workers: int = 1
    annex: str = ""


def _row(a, k):
    a = np.asarray(a)
    if a.ndim >= 2:
        return a[int(k) - 1, :]
    if a.size == 1:
        return a.reshape(-1)
    return a if k == 1 else a[int(k) - 1]


def _next_sigma_bn(state, min_com, par):
    """One step of the search for the calibration noise of 93A.2: linear increase until COM is low, then binary search.

    Returns the new ``sigma_bn`` or None when done."""
    if abs(min_com - par.report.pass_threshold_db) < 0.1 or (state["sigma_bn"] == 0 and min_com < par.report.pass_threshold_db):
        return None
    if min_com > par.report.pass_threshold_db:
        if state["low_found"]:
            par.calibration.sigma_step_v = par.calibration.sigma_step_v / 2 if par.calibration.sigma_step_v > 0 else -par.calibration.sigma_step_v / 2
    else:
        state["low_found"] = True
        par.calibration.sigma_step_v = -par.calibration.sigma_step_v / 2 if par.calibration.sigma_step_v > 0 else par.calibration.sigma_step_v / 2
    state["sigma_bn"] += par.calibration.sigma_step_v
    return state["sigma_bn"]


def builds_responses(first_pass, n_packages, *, first_pass_only=False) -> bool:
    """Whether a calibration pass builds the package case's responses from its channels.

    Annex 93A.2 evaluates the calculations of 93A.1 on the test channel while it adjusts the noise, so each package case keeps
    its own responses on every pass. A single package case's are the same on every pass, so they are built once.

    Parameters
    ----------
    first_pass : bool
    n_packages : int
        The package cases of the run.
    first_pass_only : bool, default False
        Verification switch (``cal-td-first-pass-only``). True builds them on the first pass only, so that every
        later pass reads the last package case's.

    Returns
    -------
    bool

    Examples
    --------
    >>> builds_responses(True, 1), builds_responses(False, 1), builds_responses(False, 2)
    (True, False, True)
    >>> builds_responses(False, 2, first_pass_only=True), builds_responses(True, 2, first_pass_only=True)
    (False, True)
    """
    return bool(first_pass) or (int(n_packages) > 1 and not first_pass_only)


def _sheet_scenarios(par) -> tuple[Scenario, ...]:
    """The package cases of a sheet, in its order, each a row of the package table (``par.package.case_select``).

    Parameters
    ----------
    par : Parameters

    Returns
    -------
    tuple of Scenario

    Examples
    --------
    >>> from linkelf.core.parameters import Parameters
    >>> par = Parameters()
    >>> par.package.case_select = [3, 1]
    >>> [(s.name, s.settings[PACKAGE_CASE]) for s in _sheet_scenarios(par)]
    [('package case 1', 2), ('package case 2', 0)]
    """
    return tuple(Scenario(f"package case {i}", {PACKAGE_CASE: int(case) - 1}) for i, case in enumerate(vec(par.package.case_select), start=1))


def _refuse_unmodelled_receiver(par) -> None:
    """Refuse a receiver whose COM the engine cannot compute, before its search: a quantizer or a sequence detector with no Rx FFE.

    The quantization noise of IEEE P802.3dj D3.3 178A.1.7.6 is defined at the input of the discrete-time equalizer and reaches the
    detector through its feed-forward filter (178A.1.9.3, Equation (178A-46)); the sequence detector of 178A.1.10 takes the feedback
    coefficient of the minimum-MSE solve of 178A.1.8.1 and the noise spectra at the output of that filter. A receiver with no Rx FFE
    (``ffe_pre_tap_len = ffe_post_tap_len = 0``, the CTLE and DFE of Annex 93A) has neither, nor does an Rx FFE solved another way
    for the sequence detector.

    Parameters
    ----------
    par : Parameters

    Raises
    ------
    SetupError
        ``N_qb`` set with no Rx FFE, or ``MLSE`` set without an Rx FFE solved by MMSE.

    Examples
    --------
    >>> from linkelf.core.parameters import Parameters
    >>> par = Parameters()
    >>> par.ffe.use, par.ffe.opt_method, par.rx.n_qb, par.rx.mlse = False, "MMSE", 6, 0
    >>> _refuse_unmodelled_receiver(par)
    Traceback (most recent call last):
    linkelf.engines.statistical.setup.SetupError: N_qb = 6 sets a quantizer, whose noise reaches the detector through the Rx FFE (178A.1.7.6, 178A.1.9.3), but this receiver has no Rx FFE (ffe_pre_tap_len and ffe_post_tap_len are 0)
    >>> par.rx.n_qb, par.rx.mlse = 0, 1
    >>> _refuse_unmodelled_receiver(par)
    Traceback (most recent call last):
    linkelf.engines.statistical.setup.SetupError: MLSE is set, but the sequence detector of 178A.1.10 takes the feedback coefficient and the noise spectra of the minimum-MSE Rx FFE (178A.1.8.1), and this receiver has no Rx FFE solved by MMSE
    >>> par.ffe.use = True
    >>> _refuse_unmodelled_receiver(par)
    """
    rx_ffe = truth(par.ffe.use)
    n_qb = 0 if par.rx.n_qb is None else par.rx.n_qb
    if np.any(np.asarray(n_qb) != 0) and not rx_ffe:
        raise SetupError(f"N_qb = {np.ravel(n_qb)[0]:g} sets a quantizer, whose noise reaches the detector through the Rx FFE (178A.1.7.6, "
                         "178A.1.9.3), but this receiver has no Rx FFE (ffe_pre_tap_len and ffe_post_tap_len are 0)")
    mlse = 0 if par.rx.mlse is None else par.rx.mlse
    if np.any(np.asarray(mlse) != 0) and not (rx_ffe and str(par.ffe.opt_method).upper() == "MMSE"):
        raise SetupError("MLSE is set, but the sequence detector of 178A.1.10 takes the feedback coefficient and the noise spectra of the "
                         "minimum-MSE Rx FFE (178A.1.8.1), and this receiver has no Rx FFE solved by MMSE")


#: the through channel's responses that carry its signal to the receiver, which a receiver that corrects the polarity reads negated
_THRU_SIGNAL = ("uneq_imp_response", "uneq_pulse_response", "uneq_step_response")


def _through_polarity(chans, par) -> Rec | None:
    """The receiver's reading of the through channel's polarity, and its correction, before a search.

    The search's cursor search reads the through channel's unequalized pulse (its peak sets the range the sampling instant is sought
    in, :func:`~linkelf.engines.statistical.search.search_settings`), and every candidate's equalized pulse comes from it. Its largest
    sample, by magnitude, is the cursor where none is given; below 0 the channel inverts (a receive pair swapped, a negative
    amplitude), and the receiver reads its signal negated, as a trained receiver corrects a lane's polarity (IEEE P802.3dj D3.3
    178B.7.7): the through channel's impulse, pulse and step responses are negated in place, so every candidate's pulse, the cursor
    search and the figures are the channel's not inverted. The crosstalk channels and the noise are left: from symbols equally likely
    and symmetric about 0 each is symmetric, so negated or not it gives the same PDFs and spectra. A channel already corrected on an
    earlier pass reads normal and keeps its note.

    Returns the note (``peak_v``, the sample read, and ``sample``, 0-based), the channel's ``polarity_corrected``, or None when it does
    not invert.
    """
    thru = chans[0]
    m = int(par.signal.samples_per_ui)
    pulse = np.asarray(thru.uneq_pulse_response if truth(par.file.td_input) else R.boxcar_pulse(thru.uneq_imp_response, m),
                       dtype=float).ravel()
    if pulse.size:
        i = int(np.argmax(np.abs(pulse)))
        if pulse[i] < 0:
            for name in _THRU_SIGNAL:
                if name in thru and np.size(thru[name]):
                    thru[name] = -np.asarray(thru[name])
            thru.polarity_corrected = Rec(peak_v=float(pulse[i]), sample=i)
    return thru.get("polarity_corrected")


def one_feedback_tap(par) -> None:
    """COM_DFE of a sequence detector with one feedback tap, as IEEE P802.3dj D3.3 178A.1.10 computes it (switch
    ``mlse_one_feedback_tap`` of :class:`~linkelf.core.methods.TextSwitches`, on by default for annex ``"178A"``):
    with ``MLSE`` set, ``N_b`` becomes 1 and the feedback limits keep their first entry. Without ``MLSE``, or with ``N_b`` 1
    already, nothing changes.

    Raises
    ------
    SetupError
        Floating feedback taps, which the reference receiver of 178A.1.8.1 does not have.

    Examples
    --------
    >>> import numpy as np
    >>> from linkelf.core.parameters import Parameters
    >>> par = Parameters()
    >>> par.rx.mlse, par.dfe.n_taps, par.dfe.bmax, par.dfe.bmin, par.dfe.floating = 1, 3, np.array([0.85, 0.3, 0.2]), np.zeros(3), False
    >>> one_feedback_tap(par)
    >>> par.dfe.n_taps, par.dfe.bmax.tolist(), par.dfe.bmin.tolist()
    (1.0, [0.85], [0.0])
    """
    if not truth(0 if par.rx.mlse is None else par.rx.mlse) or float(par.dfe.n_taps) == 1:
        return
    if truth(par.dfe.floating):
        raise SetupError("mlse_one_feedback_tap: the reference receiver of 178A.1.8.1 has no floating feedback taps; "
                         "text_switches=TextSwitches(mlse_one_feedback_tap=False) keeps the parameter set's feedback taps")
    par.dfe.n_taps = 1.0
    par.dfe.bmax, par.dfe.bmin = vec(par.dfe.bmax)[:1].copy(), vec(par.dfe.bmin)[:1].copy()


def calibrating(par) -> bool:
    """Whether a sheet calibrates a receiver, so that its figure comes from a search for the noise."""
    return par.calibration.rx == 1 or truth(par.calibration.psd)


def _run_parameters(setup: SheetSetup) -> tuple:
    """``(par, methods)``: a copy of the setup's parameters with what a run of it settles before any case (its options, its annex's
    methods, its ADC chain, the switches toward the annex's text), and the methods: what the sheet's own run reads, and what a walk of the
    sheet's link reads to give the same figures (:mod:`linkelf.system.sheet_run`)."""
    par = setup.par.copy()
    par.run.mmse_tap_limits = setup.mmse_tap_limits  # LinkElf's run option (candidate.mmse_rxffe)
    par.run._quirks = setup._quirks  # the switches toward the COM reference code, all off by default
    par.run.workers = SR.resolve_workers(setup.workers)  # processes of the equalizer search (search.optimize)
    par.run.workers_auto = setup.workers is None  # small searches then run serially
    methods = setup.resolved_methods  # the profile's methods, else the (given or inferred) annex's
    par.run.annex, par.run.fom_xtalk_model, par.run.dfe_bank_placement = methods.annex, methods.fom_xtalk, methods.dfe_bank_placement
    if setup.adc_chain is not None:
        par.run.adc_chain = setup.adc_chain  # absent, the engine runs the clip rule as ever
    switches = setup.resolved_text_switches  # the annex's, or those given
    if switches.any():  # switches toward the text of Annex 178A, set only when one is on
        par.run.text_switches = switches
        if switches.mlse_one_feedback_tap:
            one_feedback_tap(par)
    return par, methods


class SetupEvaluator:
    """One setup, prepared once and evaluated pass by pass: what survives between passes is here.

    The channels are read once. Each pass rebuilds each scenario's responses, or reads the ones it has (:func:`builds_responses`).

    Parameters
    ----------
    setup : SheetSetup
    keep_records : bool, default False
        Keep a :class:`CaseRecord` per scenario and pass.

    Attributes
    ----------
    ready : bool
        False for a sheet with nothing to run: a calibration without its one noise path, or the package's own return loss.
    scenarios : tuple of Scenario
    stopped : bool
        A pass ended the run: ERL only, figures only, or no equalization.
    sigma_bn : float
        The noise of the last pass.
    """

    def __init__(self, setup: SheetSetup, keep_records: bool = False):
        self.keep_records = keep_records
        self.passes: dict = {}
        self.pass_no = 0
        self.t0 = time.perf_counter()
        par, methods = _run_parameters(setup)
        out = Rec(code_revision="4p17p0", config_file=setup.config_file)
        out.update(setup.overrides)
        self.par, self.out = par, out
        self.run = RunResult(workers=par.run.workers, annex=methods.annex)
        self.ready, self.stopped, self.failed, self.first_pass, self.sigma_bn = False, False, False, True, 0.0
        self.chans, self.results, self.scenarios = [], [], ()
        if par.calibration.rx == 1 and setup.n_fext != 1:
            return
        if vec(par.report.tfx_ns)[0] == -1 and truth(par.report.erl_only) and par.report.erl == 2 and setup.n_fext != 1:
            return
        self.chans = CH.channel_set(setup, par)
        self.scenarios = _sheet_scenarios(par)
        self.results = [None] * len(self.scenarios)
        self.ready = True

    def evaluate(self, search: Optimizer, sigma_bn: float, objective=None, solvers=None) -> float:
        """One pass: every scenario, with ``search`` choosing its setting.

        Parameters
        ----------
        search : Optimizer
        sigma_bn : float
            Calibration noise (Rx calibration).
        objective : Objective, optional
        solvers : linkelf.engines.base.Solvers, optional

        Returns
        -------
        float
            The lowest COM of the pass.
        """
        par, run, results = self.par, self.run, self.results
        chans, out = self.chans, self.out
        first_pass, passes, keep_records = self.first_pass, self.passes, self.keep_records
        self.sigma_bn = sigma_bn
        self.pass_no += 1
        pass_no = self.pass_no
        min_com = np.inf
        try:
            for case_i, scenario in enumerate(self.scenarios, start=1):
                case = int(scenario.settings[PACKAGE_CASE]) + 1
                out = Rec(out)
                par.run.lengths_tx_mm = _row(par.package.lengths_tx_mm, case)
                par.run.lengths_next_mm = _row(par.package.lengths_next_mm, case)
                par.run.lengths_fext_mm = _row(par.package.lengths_fext_mm, case)
                par.run.lengths_rx_mm = _row(par.package.lengths_rx_mm, case)
                par.run.ac_cm_rms_v = vec(par.noise.ac_cm_rms_v)[case - 1]
                par.run.tx_ffe_preset = (_row(par.package.tx_ffe_preset, case) if truth(np.asarray(par.package.tx_ffe_preset) != 0)
                                          else 0)
                par.run.z_c_ohm = par.package.z_c_ohm
                par.run.package_case_i = case_i
                chans = CH.load_channels(chans, par, out)
                if not truth(par.file.td_input):
                    CH.tdr_records(chans, par)
                    if np.size(chans[0].get("Rlcc_179mm", empty())):
                        for k in ("Rlcc_179mm_fail", "Rlcc_178mm_fail", "Rlcd_179mm_fail", "Rldc_179mm_fail"):
                            out[k] = chans[0][k]
                if truth(par.run.s2p):
                    par.report.erl_only = 1
                CH.tdr_erl_report(chans, par, out, case_i)
                if truth(par.report.erl_only):
                    self.results = results = [Rec(out)]
                    self.stopped = True
                    break
                par.run.n_files = len(chans)
                out.ICN_mV = 0
                out.MDNEXT_ICN_92_46_mV = 0
                out.MDFEXT_ICN_92_47_mV = 0
                par.run.snr_tx_db = vec(par.tx.snr_tx_db)[(int(par.package.tx_die_row) if truth(par.package.worst_case_port_z) else case) - 1]
                build = builds_responses(first_pass, len(self.scenarios), first_pass_only=quirks(par).cal_td_first_pass_only)
                CH.frequency_domain_figures(chans, out, par, build)
                if build and not truth(par.file.td_input):
                    chans = CH.to_time_domain(chans, par)
                    c0 = chans[0]
                    out.VCM_CD_HF_mV = c0.VCM_CD_HF_struct.CMn * 1000
                    out.VCM_DC_HF_mV = c0.VCM_DC_HF_struct.CMn * 1000
                    out.SCMR_TD_CD_ch_dB = c0.SCMR_CD_ch
                    out.SCMR_CH = c0.SCMR_CD_ch
                    out.SCMR_TD_CD_ch_pk_dB_ = c0.SCMR_CD_ch_pk
                    out.SCMR_TD_DC_ch_dB = c0.SCMR_DC_ch
                    out.SCMR_TD_DC_ch_pk_dB_ = c0.SCMR_DC_ch_pk
                    out.P_signal_TD = c0.P_signal
                    out.Sigma_ts_sqrd = c0.P_signal
                do_c2m = par.report.t_o_mui != 0 and par.search.min_veo_test_mv != 0
                par.run.compute_margin = False
                if truth(par.search.do_not_compute_margin):
                    out.file_names = '"%s"' % str(chans[0].base).rstrip()
                    results[case_i - 1] = Rec(out)
                    self.stopped = True
                    break
                _refuse_unmodelled_receiver(par)
                corrected = _through_polarity(chans, par)                 # an inverting through channel, corrected
                if corrected is not None:
                    out.polarity_corrected = corrected
                par.run.sigma_ns_v = sigma_bn
                sr = SR.optimize(chans, par, sigma_bn, do_c2m, search.for_scenario(case_i - 1), objective, solvers)
                run.candidates += sr.candidates
                if sr.eq_failed:
                    run.eq_failed = True
                    run.cases = [r if isinstance(r, CaseResult) else CaseResult(r) for r in results if r is not None]
                    self.stopped = self.failed = True
                    break
                fom = sr.result
                final = RP.final_figures(chans, fom, par, sigma_bn)
                psd, phases, ns, figs = final.psd, final.phases, final.ns, final.figs
                if final.noise_rms is not None:
                    out.noiseRMS_mV = final.noise_rms
                min_com = min(min_com, float(np.real(figs.COM)))
                if truth(par.report.sndr_ref):
                    out.SNDR_ref = RP._sndr_ref(chans[0].uneq_pulse_response, par, quirks=par.run._quirks).SNDR_ref
                out = RP.fill_report(Rec(out), sigma_bn, ns, figs, par, chans, fom)
                results[case_i - 1] = CaseResult(Rec(out), fom, ns, figs)
                if keep_records:
                    passes.setdefault(case_i, []).append(
                        _case_record(case_i, pass_no, sigma_bn, chans, fom, ns, figs, psd, par, phases, out))
        finally:
            self.chans, self.out = chans, out
        self.first_pass = False
        return min_com

    def finish(self) -> RunResult:
        """The run, with each scenario's result and records."""
        run = self.run
        if self.failed or not self.ready:
            if self.failed:
                run.seconds = time.perf_counter() - self.t0
            return run
        run.cases = [r if isinstance(r, CaseResult) else CaseResult(r if r is not None else Rec()) for r in self.results]
        for case_i, recs in self.passes.items():
            for r in recs[:-1]:
                r.final = False
            recs[-1].passes = list(recs)
            if case_i - 1 < len(run.cases):
                run.cases[case_i - 1].record = recs[-1]
        run.sigma_bn = self.sigma_bn
        run.seconds = time.perf_counter() - self.t0
        return run


class Calibration(Optimizer):
    """Receiver calibration (93A.2): the noise level that brings COM to the target, around whatever chooses the settings.

    Each pass is a run of ``inner`` over the scenarios at one noise level. The level steps up until COM is low, then a binary
    search lands it within 0.1 dB of the pass threshold (:func:`_next_sigma_bn`).

    Parameters
    ----------
    inner : Optimizer
        What runs at each noise level.

    Examples
    --------
    >>> from linkelf.engines.base import NoSearch
    >>> Calibration(NoSearch()).name
    'calibration(no_search)'
    """

    needs_calibration = False  #: it is the calibration

    def __init__(self, inner: Optimizer):
        self.inner = inner
        self.name = f"calibration({inner.name})"
        self.estimate = inner.estimate
        self.sheet_only = True  #: its passes are a sheet's

    def options(self) -> tuple:
        return self.inner.options()

    def resolved(self, points) -> "Calibration":
        return Calibration(self.inner.resolved(points))

    def search(self, ev, space, objective, solvers, *, pool=None):
        """The passes on ``ev``, a :class:`SetupEvaluator`; ``space`` plays no part, since each pass's own search reads its own."""
        state = {"sigma_bn": 0.0, "low_found": False}
        min_com = ev.evaluate(self.inner, state["sigma_bn"], objective, solvers)
        while not ev.stopped:
            sigma = _next_sigma_bn(state, min_com, ev.par)
            if sigma is None:
                break
            min_com = ev.evaluate(self.inner, state["sigma_bn"], objective, solvers)


def run_setup(setup: SheetSetup, optimizer: Optimizer, keep_records: bool = False, *, objective=None, solvers=None) -> RunResult:
    """Run the statistical engine on a sheet's parameters and channel files (see :class:`SheetSetup`) with ``optimizer``.

    With ``keep_records`` each package case's result carries a :class:`CaseRecord` (one per
    Rx-calibration pass in :attr:`CaseRecord.passes`, the reported one last and flagged final).

    Raises
    ------
    SetupError
        On a calibrating sheet, an optimizer that runs only inside :class:`Calibration` (``needs_calibration``), whose COM
        alone would be the first pass's: any search, :class:`~linkelf.engines.base.GridSearch` and
        :class:`~linkelf.engines.base.BayesianSearch` among them, and a :class:`~linkelf.engines.base.NoSearch` that states no noise;
        or a :class:`Calibration` on a sheet with nothing to calibrate.
    """
    wanted = calibrating(setup.par)
    if wanted and getattr(optimizer, "needs_calibration", False):
        raise SetupError(f"this sheet calibrates a receiver: {optimizer.name or type(optimizer).__name__} alone gives its first pass, "
                         "at no receiver noise, so wrap it in Calibration" + (", or give NoSearch the noise (sigma_bn)"
                                                                              if isinstance(optimizer, NoSearch) else ""))
    if isinstance(optimizer, Calibration) and not wanted:
        raise SetupError("this sheet calibrates no receiver")
    ev = SetupEvaluator(setup, keep_records)
    if ev.ready:
        if isinstance(optimizer, Calibration):
            optimizer.search(ev, None, objective, solvers)
        else:
            ev.evaluate(optimizer, getattr(optimizer, "sigma_bn", 0.0), objective, solvers)
    return ev.finish()
