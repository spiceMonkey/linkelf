"""The numbers of the statistical engine's equalizer search: one link, prepared once, evaluated by parts.

A search asks the same link for a figure of merit (802.3 93A.1.6) many times, and most of that work depends on
only part of a setting. :class:`Evaluator` lays the work out as scopes, narrowing a partial setting, costliest first:

- :class:`CtleScope`, one Rx FFE gain and CTLE setting: the CTLE output of every channel, the receiver noise, the
  Tx FFE's shifted pulse copies and the memo of the candidates below it;
- :class:`TxScope`, one Tx FFE setting: the Tx FFE output, the crosstalk spectrum and the sampling instant;
- :class:`OffsetScope`, one sampling offset: :meth:`~OffsetScope.observe` takes the candidate through the Rx FFE, the
  DFE, the noise budget and the figure of merit, and answers with an :class:`Observation`.

A scope does the work that depends only on its knobs, once, and decides nothing: what to try next, what to skip and
what to keep belong to the optimizer that opens the scopes. It passes the figure to beat as ``floor``, and
:meth:`~OffsetScope.observe` stops at the first bound below it. The figure and its bounds are the objective's
(:class:`~linkelf.engines.base.Objective`); the taps, the sampling instant and the clip level come from the solvers
(:class:`~linkelf.engines.base.Solvers`), each called at the stage where its inputs exist.

The scopes are a cursor, not a tree of results. The CTLE output is written into the channel records in place, so two
settings cannot be open side by side: opening a scope closes its sibling and everything below that, and using a closed
scope raises :class:`StaleScope`. Nothing is kept beyond one search, so a changed function cannot meet a stale entry.

:meth:`Evaluator.at` walks the scopes for one candidate, which is what a run with no search does. :meth:`Evaluator.evaluate` takes
points in any order, for an optimizer with none: it opens each shared scope once and answers in the order asked. A point is in the
evaluator's terms (:attr:`Evaluator.axes`); :meth:`Evaluator.points` lists those of a setting space.
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass, field
from typing import Literal, Mapping

import numpy as np

from linkelf.engines.base import Observation
from linkelf.engines.statistical import candidate as CD
from linkelf.engines.statistical import chain
from linkelf.engines.statistical import noise as SN
from linkelf.engines.statistical import report as RP
from linkelf.engines.statistical._records import fvec, is_empty, quirks, truth
from linkelf.engines.statistical.records import Rec
from linkelf.engines.statistical.solvers import CTLE, GAIN, OFFSET, SHELF, TX

__all__ = ["Evaluator", "CtleScope", "TxScope", "OffsetScope", "Observation", "SearchOutcome", "StaleScope"]


class StaleScope(RuntimeError):
    """A scope was used after a sibling of it, or of a scope above it, was opened."""


@dataclass
class SearchOutcome:
    """Result of a search: the best setting (``result``) or a failed search."""

    result: Rec
    eq_failed: bool
    candidates: int = 0  #: candidates evaluated to the figure of merit
    stats: dict = field(default_factory=dict)

    @property
    def figure(self):
        """The kept candidate's figure of merit; None for a failed search."""
        return None if self.eq_failed else float(np.real(self.result.FOM))


def _new_candidate():
    return Rec(FOM=0.0, tx_index_vector=np.zeros(0), ctle_index=np.zeros(0), g_LP_index=np.zeros(0),
               itick=np.zeros(0), g_dc=np.zeros(0), g_DC_low=np.zeros(0), H_ctf=np.zeros(0), txffe=np.zeros(0),
               cursor_i=np.zeros(0), A_s=np.zeros(0), A_p=np.zeros(0), far_cursors=np.zeros(0),
               precursors=np.zeros(0), dfetaps=np.zeros(0), tail_RSS=np.zeros(0), floating_tap_coef=np.zeros(0),
               excess_dfe_cursors=np.zeros(0), C=np.zeros(0), MMSE_results=np.zeros(0), PSD_results=np.zeros(0),
               floating_tap_locations=np.zeros(0), sigma_N=np.zeros(0), sigma_TX=np.zeros(0),
               total_noise_rms=np.zeros(0), ISI_N=np.zeros(0), h_J=np.zeros(0), sigma_ne=np.zeros(0))


def _keep_best(best, cand, sbr, chans, par, bmax, bmin):
    best.update(ffegain=par.run.ffe_gain, txffe=cand.txffe, txffe_index=cand.tx_index_vector, sbr=sbr,
                ctle=cand.ctle_index, gdc=cand.g_dc, G_high_pass=cand.g_LP_index, FOM=cand.FOM,
                cursor_i=cand.cursor_i, itick=cand.itick, sigma_N=cand.sigma_N, h_J=cand.h_J, A_s=cand.A_s,
                A_p=cand.A_p, ISI=cand.ISI_N, bmax=bmax, bmin=bmin, tail_RSS=cand.tail_RSS, dfetaps=cand.dfetaps,
                ts_fraction=float(cand.get("ts_fraction", 0.0)))     # the instant between grid samples
    if not truth(par.file.td_input):
        best.IR = CD.ffe_on_pulse(cand.txffe, par.run.cursor_index - 1, par.signal.samples_per_ui, chans[0].ctle_imp_response,
                                  circular=quirks(par).circular_ffe)
    if truth(par.dfe.floating):
        best.floating_tap_locations = cand.floating_tap_locations
        best.floating_tap_coef = cand.floating_tap_coef
    if truth(par.ffe.floating):
        best.floating_tap_locations = cand.floating_tap_locations
    if truth(par.ffe.use):
        best.RxFFE, best.PSD_results, best.MMSE_results = cand.C, cand.PSD_results, cand.MMSE_results


def _pulse_figures(result, chans, par):
    """A_p, A_f (163A-3), the 20-80 % rise time of its step and Pmax/Vf of the unequalized THRU."""
    M = par.signal.samples_per_ui
    pr = fvec(chans[0].uneq_pulse_response)
    pmax = float(np.max(pr))
    result.A_p = pmax
    its = int(np.flatnonzero(pr >= pmax)[0]) + 1
    iend = min(its + par.dfe.n_v * M - M / 2, pr.size)
    ibeg = max(its - par.report.d_p * M - M / 2, 1)
    seg = pr[int(ibeg) - 1: int(iend)]
    result.A_f = float(np.sum(seg / M))
    step = np.array(seg, copy=True)
    for ik in range(1, int(np.floor(seg.size / M)) + 1):
        shifted = np.roll(seg, int(M * ik))
        shifted[: int(ik * M)] = 0
        step = step + shifted
    i20, i80 = np.flatnonzero(step >= 0.2 * result.A_f), np.flatnonzero(step >= 0.8 * result.A_f)
    result.Tr_measured_from_step = (np.zeros(0) if i20.size == 0 or i80.size == 0
                                    else (i80[0] - i20[0]) / (par.signal.f_baud_hz * M))
    with np.errstate(divide="ignore", invalid="ignore"):
        result.Pmax_by_Vf = result.A_p / result.A_f


def _create_output(result, best, chans, par):
    M = par.signal.samples_per_ui
    sbr = fvec(best.sbr)
    n = sbr.size
    result.cur = float(par.run.cursor_index)
    result.txffe = best.txffe
    result.ctle = best.ctle
    result.best_G_high_pass = best.G_high_pass
    result.DFE_taps = best.dfetaps
    result.DFE_taps_i = best.cursor_i + np.arange(1, int(par.dfe.n_taps) + 1) * M
    if truth(par.dfe.floating):
        result.floating_tap_locations = best.floating_tap_locations
        result.floating_tap_coef = best.floating_tap_coef
    if truth(par.ffe.floating):
        result.floating_tap_locations = best.floating_tap_locations
    result.A_s = best.A_s
    result.t_s = best.cursor_i
    result.ts_fraction = float(best.get("ts_fraction", 0.0))       # report.apply_setting reads the THRU that much later
    result.itick = best.itick
    result.sigma_N = best.sigma_N
    result.h_J = best.h_J
    result.FOM = best.FOM
    if not truth(par.file.td_input):
        ir = fvec(best.IR)
        result.IR = np.r_[ir, np.zeros(max(n - ir.size, 0))]
    result.t = np.arange(n) * (par.signal.ui_s / M)
    result.sbr = best.sbr
    if truth(par.ffe.use):
        result.RxFFE = best.RxFFE
        if par.ffe.opt_method == "MMSE":
            result.PSD_results = best.PSD_results
            result.MMSE_results = best.MMSE_results
    _pulse_figures(result, chans, par)
    with np.errstate(divide="ignore", invalid="ignore"):
        result.ISI = best.ISI
        result.SNR_ISI = 20 * np.emath.log10(best.A_p / best.ISI)
    result.best_current_ffegain = best.ffegain
    result.best_bmax = np.atleast_1d(np.asarray(best.bmax))
    result.best_bmin = np.atleast_1d(np.asarray(best.bmin))
    result.tail_RSS = best.tail_RSS
    ci = int(best.cursor_i)
    pre_ui = np.arange(ci / M, 1 / M - 1e-12, -1.0)[::-1][:-1] if ci / M >= 1 / M else np.zeros(0)
    result.sampled_best_sbr_precursors_t = pre_ui * par.signal.ui_s
    result.sampled_best_sbr_postcursors_t = (np.arange(ci, n + 1, M) / M * par.signal.ui_s)[1:]
    return result


class _Cursor:
    """Holds the one open scope below it."""

    _open = None

    def _replace(self, scope):
        if self._open is not None:
            self._open._close()
        self._open = scope


class _Scope(_Cursor):
    def __init__(self, above, ev, settings):
        self.ev, self.settings, self._live = ev, settings, True
        above._replace(self)

    def _close(self):
        self._live = False
        if self._open is not None:
            self._open._close()

    def _check(self):
        if not self._live:
            raise StaleScope(f"the scope {self.settings} was closed by opening a sibling")


class OffsetScope(_Scope):
    """One sampling offset of a Tx FFE setting: a whole candidate.

    Opened by :meth:`TxScope.scope`.

    Attributes
    ----------
    fraction : float
        Where the candidate's instant lies between grid samples, in samples after the grid sample ``cursor + offset``: the solved
        instant's (:attr:`TxScope.fraction`) for an offset from it, the one given for a sample given with its fraction, else 0.
    """

    def __init__(self, tx, offset, fine=True, fraction=None):
        settings = {"offset": offset} if fraction is None else {"offset": offset, "fraction": float(fraction)}
        super().__init__(tx, tx.ev, tx.settings | settings)
        cand = self.ev.cand
        self.tx, self.offset = tx, offset
        if fraction is None:                            # the solved instant's fraction, or the grid
            fraction = tx.fraction if fine else 0.0
        self.fraction = float(fraction)
        self.fine = self.fraction != 0
        self._reached = None
        cand.itick = offset
        cand.cursor_i = tx.cursor + offset
        cand.ts_fraction = self.fraction

    @staticmethod
    def _ruled_out(objective, stage, partial, floor):
        b = objective.bound(stage, partial)
        partial.bounds[stage] = float(np.real(b))
        return b < np.real(floor)

    def observe(self, objective, solvers, *, floor=-np.inf, stages=None) -> Observation:
        """The candidate through its stages, up to the first bound below ``floor``.

        Parameters
        ----------
        objective : Objective
            The figure and its bounds. The noise budget reads its ``xtalk`` model.
        solvers : Solvers
            ``rx_ffe``, ``dfe`` and ``adc_clip``.
        floor : float, default -inf
            The figure to beat: a candidate whose upper bound is below it cannot win.
        stages : collection of str, optional
            The stages at which to ask for a bound; None: all of ``objective.stages``. A stage left out is not computed.

        Returns
        -------
        Observation
        """
        self._check()
        ev, tx = self.ev, self.tx
        ctle = tx.ctle
        cand, chans, par, ctx = ev.cand, ev.chans, ev.par, ev.ctx
        M, t_o, do_c2m = ctx.M, ctx.t_o, ev.do_c2m
        stages = objective.stages if stages is None else stages
        bounds = {}
        partial = Observation(self.settings, "partial", bounds, None, cand)
        sbr = tx.pulse_at(self.fraction)
        if solvers.rx_ffe is not None:  # one candidate at a time: a score's last bit depends on its batch
            c0 = int(cand.cursor_i) - 1  # only the samples the candidate's figures read (the full pulse when kept)
            phases = None if truth(do_c2m) else (c0, c0 - 1, c0 + 1, c0 - int(t_o), tx.peak - 1)
            sbr = solvers.rx_ffe(sbr, cand, chans, par, ctle.rx_psd, tx.xt_psd, ctle.tx_pulse, phases, ctle.memo,
                                 clip=solvers.adc_clip)
            if sbr is None:
                return Observation(self.settings, "illegal", values=cand)
        sbr = fvec(sbr)
        ci0 = int(cand.cursor_i)
        cand.A_p = sbr[tx.peak - 1]
        cand.A_s = par.signal.rlm * sbr[ci0 - 1] / (par.signal.n_levels - 1)
        far0 = ci0 - int(t_o) + M * (int(par.dfe.n_taps) + 1) - 1
        if far0 < 0:
            raise IndexError("far-cursor window starts before the pulse")
        cand.far_cursors = sbr[far0::M]
        pre_start = ci0 - M
        cand.precursors = sbr[(pre_start - 1) % M: pre_start: M] if pre_start >= 1 else sbr[:0]
        if "rx_ffe" in stages and self._ruled_out(objective, "rx_ffe", partial, floor):
            return Observation(self.settings, "bound", bounds, None, cand)
        need = ci0 + M * (int(par.dfe.n_taps) + 1)
        if sbr.size < need:
            sbr = np.r_[sbr, np.zeros(need - sbr.size)]
        bmax, bmin = solvers.dfe(sbr, cand, par, do_c2m, t_o)
        par.run.bmax, par.run.bmin = bmax, bmin
        # asked inside the budget: the ISI is known there, and the rest of it is what a stop saves
        stop = (lambda: self._ruled_out(objective, "dfe", partial, floor)) if "dfe" in stages else None
        if CD.candidate_noise(cand, sbr, ctx.settings, chans, par, xtalk=objective.xtalk, stop=stop):
            return Observation(self.settings, "bound", bounds, None, cand)
        cand.sbr = sbr
        figure = objective.value(partial)
        if figure is None:
            return Observation(self.settings, "dropped", bounds, None, cand)
        cand.FOM = figure
        self._reached = (sbr, bmax, bmin)
        return Observation(self.settings, "figure", bounds, figure, cand)

    def keep(self, best):
        """Write this candidate, which reached a figure, into the record ``best``: the full equalized pulse, the
        noise terms and the taps."""
        self._check()
        if self._reached is None:
            raise ValueError("only a candidate that reached a figure can be kept")
        ev = self.ev
        cand, chans, par = ev.cand, ev.chans, ev.par
        sbr, bmax, bmin = self._reached
        if truth(par.ffe.use) and not truth(ev.do_c2m):
            full = CD.ffe_on_pulse(cand.C, par.ffe.cmx, ev.ctx.M, self.tx.sbr_tx, circular=quirks(par).circular_ffe)
            sbr = np.r_[full, np.zeros(sbr.size - full.size)]
        _keep_best(best, cand, sbr, chans, par, bmax, bmin)


class TxScope(_Scope):
    """One Tx FFE setting of a CTLE setting: the Tx FFE output, the crosstalk spectrum and the sampling instant.

    Opened by :meth:`CtleScope.scope`.

    Attributes
    ----------
    cursor : int or None
        The 1-based sampling instant of the THRU pulse; None without a crossing, when no offset can be evaluated.
    peak : int
        The 1-based sample of the pulse's peak.
    fraction : float
        Where the instant lies between grid samples, from :attr:`cursor` (:func:`~linkelf.engines.statistical.candidate.instant_fraction`):
        a run whose instant is the root of Equation (93A-25) alone (the rule ``"mm"``) has it there, unless the run's verification
        switch ``ts_on_grid`` puts it on the grid; 0 for any other rule.
    sbr_fine : numpy.ndarray
        The THRU pulse read :attr:`fraction` samples later, so that the instant is on :attr:`cursor`
        (:func:`~linkelf.engines.statistical.candidate.fractional_advance`); the candidates at offsets from the solved instant
        read it, a candidate at a given sample the grid's, or the pulse read the sample's own fraction later (:meth:`pulse_at`).
    """

    def __init__(self, ctle, tx_ffe, instant):
        super().__init__(ctle, ctle.ev, ctle.settings | {"tx_ffe": tx_ffe})
        ev = self.ev
        cand, chans, par, ctx = ev.cand, ev.chans, ev.par, ev.ctx
        self.ctle = ctle
        ctle.prepare_noise()
        cand.tx_index_vector = ctx.grid.value_index[tx_ffe, :]
        cand.txffe = ctx.grid.taps[tx_ffe, :]
        if ctle.pulses is None:
            ctle.pulses = CD.tx_ffe_pulses(chans, par, ctx.grid.taps.shape[1], thru_pulse=ctle.tx_pulse)
        self.sbr_tx = CD.apply_tx_ffe(chans, ctle.pulses, cand.txffe, tied=ctx.tied)
        self.xt_psd = SN.xtalk_sources(par, chans) if ctx.mmse else None
        if ctx.mmse:
            ctle.memo.next_tx_ffe()
        self.cursor, self.peak = instant(self.sbr_tx, par, ctx.settings.Peak_Search_Range)
        self.fraction, self.sbr_fine = 0.0, self.sbr_tx
        self._read = {}                                 # the pulse read at a given fraction, by the fraction
        if self.cursor is not None and CD._timing_rule(par) == "mm":     # (93A-25) alone sets t_s: resolved between samples
            self.fraction = CD.instant_fraction(self.sbr_tx, self.cursor, par, on_grid=quirks(par).ts_on_grid)
            if self.fraction != 0:
                self.sbr_fine = CD.fractional_advance(self.sbr_tx, self.fraction)

    def pulse_at(self, fraction) -> np.ndarray:
        """The THRU pulse read ``fraction`` samples later: :attr:`sbr_tx` at 0, :attr:`sbr_fine` at :attr:`fraction`, and for any
        other fraction its own reading (:func:`~linkelf.engines.statistical.candidate.fractional_advance`), kept for the scope."""
        if fraction == 0:
            return self.sbr_tx
        if fraction == self.fraction:
            return self.sbr_fine
        if fraction not in self._read:
            self._read[fraction] = CD.fractional_advance(self.sbr_tx, fraction)
        return self._read[fraction]

    def scope(self, *, offset, fine=True, fraction=None) -> OffsetScope:
        """Open one sampling offset, in samples from :attr:`cursor`, closing the one open before it. ``fine``: the offset is from
        the solved instant, which may lie between grid samples (:attr:`fraction`); False for a sample given on the grid.
        ``fraction``: for a sample given with its fraction, where its instant lies between grid samples, in samples
        after ``cursor + offset``, in place of what ``fine`` says."""
        self._check()
        return OffsetScope(self, offset, fine, fraction)

    def mmse_bounds(self, offsets) -> np.ndarray:
        """Upper bounds on the MMSE figure of merit at each sampling offset of ``offsets`` (samples from :attr:`cursor`), without
        opening them: :func:`~linkelf.engines.statistical.candidate.mmse_fom_bounds` on this setting's pulse and spectra. Only for
        an Rx FFE solved by MMSE, with :attr:`cursor` found."""
        self._check()
        if not self.ev.ctx.mmse or self.cursor is None:
            raise ValueError("the bounds are those of an Rx FFE solved by MMSE, at a sampling instant found")
        ctle = self.ctle
        cursors = int(self.cursor) + np.round(np.asarray(offsets, dtype=float)).astype(int)
        return CD.mmse_fom_bounds(self.sbr_tx, cursors, self.ev.par, ctle.rx_psd, self.xt_psd, ctle.tx_pulse, memo=ctle.memo)


class CtleScope(_Scope):
    """One Rx FFE gain and CTLE setting: the work every Tx FFE setting below it shares.

    Opening it applies the CTLE to every channel. :meth:`prepare_noise` adds the noise spectra, the Tx noise pulse and
    the memo, and a first :class:`TxScope` builds the Tx FFE's shifted pulse copies. A Tx scope prepares the noise if
    nobody did; an optimizer that filters CTLE settings after the CTLE is applied calls it itself.

    Opened by :meth:`Evaluator.scope`.
    """

    def __init__(self, ev, gain, ctle, lf):
        super().__init__(ev, ev, {"gain": gain, "ctle": ctle, "lf": lf})
        cand, chans, par, ctx = ev.cand, ev.chans, ev.par, ev.ctx
        qk = quirks(par)
        par.run.ffe_gain = ctx.gffe_values[gain]
        cand.ctle_index, cand.g_dc = float(ctle), ctx.gdc_values[ctle - 1]
        cand.g_DC_low, cand.g_LP_index = ctx.lf_values[lf - 1], float(lf)
        cand.H_ctf, H_ctf2 = CD.apply_ctle(chans, par, ctle, lf, ev._main_response(ctle))
        self.pulses = self.rx_psd = self.tx_pulse = self.memo = None
        self._noise_ready = False
        cand.sigma_N = SN.rx_noise_sigma(chans, par, ctx.settings.H_sy, ctx.settings.H_r, cand.H_ctf,
                                         shape_squared=qk.eta0_shape_squared, ac_cm_noise=qk.ac_cm_noise_in_sigma_n,
                                         file_grid_only=qk.sigma_n_file_grid,      # past the file's grid
                                         ctf_beyond=lambda f: CD.ctf_response(par, ctle, lf, f))
        if truth(par.calibration.rx):
            cand.sigma_ne = SN.calibration_noise_sigma(H_ctf2, par, chans, ev.sigma_bn,
                                                       hp_without_sqrt=qk.hp_sigma_no_sqrt, hr_twice=qk.cal_noise_hr_twice)[0]
        else:
            cand.sigma_ne = 0.0

    def prepare_noise(self):
        """The Rx noise spectra, the Tx noise pulse and the memo of this CTLE setting (MMSE Rx FFE), once."""
        self._check()
        if self._noise_ready:
            return
        self._noise_ready = True
        ev = self.ev
        cand, chans, par = ev.cand, ev.chans, ev.par
        if ev.ctx.mmse:
            self.rx_psd = SN.psd_rx_sources(par, chans, cand.g_dc, cand.g_DC_low)
            self.tx_pulse = SN.tx_noise_pulse(chans, par)
            self.memo = SN.CandidateMemo()
        cand.PSD_results = self.rx_psd if ev.ctx.mmse else np.zeros(0)

    def scope(self, *, tx_ffe, instant) -> TxScope:
        """Open one Tx FFE setting (0-based row of the grid), closing the one open before it. ``instant``: the sampling
        instant solver (``Solvers.instant``), which runs here, on the Tx FFE's output."""
        self._check()
        return TxScope(self, tx_ffe, instant)


class Evaluator(_Cursor):
    """One link prepared for evaluation: shares work, makes no decision.

    A point is ``{"gain", "ctle", "lf", "tx_ffe", "offset"}``: the position on the Rx FFE gain list and on the Tx FFE table, 0-based,
    the CTLE's tables, 1-based, and the sampling offset from the solved instant. :meth:`at` also takes a block's terms: ``"rx_gain"``,
    a value of the gain list; ``"tx_taps"`` with ``"tx_cursor"``, the taps and the main one; ``"sample"``, the instant, 0-based, and
    with it ``"fraction"``, where the instant lies between grid samples, in samples after ``"sample"``.

    **A given instant.** A sample with no fraction is that grid sample, as it always was: a sampler at a whole phase samples on the
    grid, and the fraction a search finds is the solve's on one link, not a property of the sample, so reading it in would make one
    setting stand for other instants on other links. A setting that is to reproduce a search carries the search's fraction
    (:attr:`~linkelf.engines.statistical.records.EqualizerSetting.ts_fraction`, a sampler's phase between grid samples from
    :func:`~linkelf.system.reference.to_time_domain_settings`). An instant a whole number of samples from the solved one (the fraction
    the search found, :attr:`TxScope.fraction`) is that offset from it, the search's own candidate to the bit; any other is read at its
    grid sample with the THRU pulse read its fraction later. Under the verification switch (``eq-ts-grid``),
    ``ts_on_grid``, a fraction is not read: the instant is the grid sample, as before.

    Parameters
    ----------
    chans : list of Rec
        Channels with time-domain responses; the CTLE and Tx FFE outputs are written into them in place.
    par : Parameters
        The working records of the run.
    sigma_bn : float
        Calibration noise (Rx calibration).
    do_c2m : bool
        Read the figure of merit from the eye in the timing window ``T_O``.
    ctx : object
        What the search fixed before it started: the Tx FFE grid, the gain tables, the aggressors tied to the Tx FFE,
        the receiver filters and the samples per UI.
    run_par : Parameters, optional
        The run's records, beside the search's working copy: the slicer margin of a candidate is computed on them (:meth:`final_margin`).
    """

    #: the knobs of a point, in the order the scopes share work: costliest first
    axes = ("gain", "ctle", "lf", "tx_ffe", "offset")

    def __init__(self, chans, par, sigma_bn, do_c2m, ctx, run_par=None):
        self.chans, self.par, self.sigma_bn, self.do_c2m, self.ctx = chans, par, sigma_bn, do_c2m, ctx
        self.run_par = run_par  #: the run's records, which the final figures of a candidate are computed on
        self._last = None  # (settings, CTLE scope, Tx FFE scope) that evaluate left open, for the next call to go on from
        self.cand = _new_candidate()
        self._main = None  # (CTLE index, its main stage's response): the low-frequency gains share it

    def _main_response(self, ctle):
        if self._main is None or self._main[0] != ctle:
            self._main = ctle, chain.ctle_response(self.ctx.f, *chain.ctle_settings(self.par, ctle, 1)[0])
        return self._main[1]

    def scope(self, *, gain, ctle, lf) -> CtleScope:
        """Open one setting of the Rx FFE gain (0-based), CTLE gain and CTLE low-frequency gain (1-based), closing the
        scopes open before it."""
        return CtleScope(self, gain, ctle, lf)

    def _row(self, taps, cursor) -> int:
        """The row of the Tx FFE table that holds ``taps``, whose main tap is ``cursor``, 0-based."""
        grid = self.ctx.grid
        taps = np.asarray(taps, dtype=float)
        lead = int(grid.cursor_index) - 1 - int(cursor)
        if lead < 0 or lead + taps.size > grid.taps.shape[1]:
            raise ValueError(f"the Tx FFE {taps} does not fit the sheet's table of {grid.taps.shape[1]} taps")
        whole = np.zeros(grid.taps.shape[1])
        whole[lead: lead + taps.size] = taps
        rows = np.flatnonzero(np.all(grid.taps == whole, axis=1))
        if not rows.size:
            raise ValueError(f"the Tx FFE {taps} is not a setting of the sheet's table")
        return int(rows[0])

    def normal(self, point) -> dict:
        """``point`` in the evaluator's own terms; what it leaves out takes the first of a list, a Tx FFE of its main tap alone, and
        the solved instant at no offset. A sample's fraction is kept with it when it is not 0.

        Raises
        ------
        ValueError
            A gain, a CTLE setting or a Tx FFE that is not on the sheet's tables; a fraction with no sample, or of a sample or more.
        """
        ctx = self.ctx
        for name, values in (("ctle", ctx.gdc_values), ("lf", ctx.lf_values)):
            if not 1 <= int(point.get(name, 1)) <= np.size(values):
                raise ValueError(f"the CTLE setting {name} = {point[name]} is not on the sheet's table of {np.size(values)}")
        gain = int(point.get("gain", 0))
        if point.get("rx_gain") is not None:
            at = np.flatnonzero(np.asarray(ctx.gffe_values) == point["rx_gain"])
            if not at.size:
                raise ValueError(f"the Rx FFE gain {point['rx_gain']} is not on the sheet's list {ctx.gffe_values}")
            gain = int(at[0])
        if "tx_taps" in point or "tx_ffe" not in point:
            row = self._row(point.get("tx_taps", (1.0,)), point.get("tx_cursor", 0))
        else:
            row = int(point["tx_ffe"])
        out = {"gain": gain, "ctle": int(point.get("ctle", 1)), "lf": int(point.get("lf", 1)), "tx_ffe": row}
        fraction = float(point.get("fraction") or 0.0)
        if point.get("sample") is not None:
            out["sample"] = int(point["sample"])
            if not abs(fraction) < 1:
                raise ValueError(f"a sample's fraction lies between it and its neighbours, below one sample: {fraction}")
            if fraction:
                out["fraction"] = fraction
        else:
            if fraction:
                raise ValueError("a fraction is of a given sample; an offset is from the solved instant, whose fraction is the solve's")
            out["offset"] = float(point.get("offset", 0.0))
        return out

    def _instant(self, tx, p) -> dict:
        """The keywords of :meth:`TxScope.scope` for the instant of the normal point ``p`` on the open Tx scope ``tx`` (see the class
        notes: a given instant)."""
        if "offset" in p:
            return {"offset": p["offset"]}
        offset = float(p["sample"] + 1 - int(tx.cursor))
        fraction = p.get("fraction", 0.0)
        if not fraction or quirks(self.par).ts_on_grid:
            return {"offset": offset, "fine": False}
        whole = offset + (fraction - tx.fraction)          # from the solved instant: exact for fractions of INSTANT_STEP
        if whole == np.floor(whole):
            return {"offset": whole}
        return {"offset": offset, "fraction": fraction}

    def points(self, space, knobs=None, held=None) -> list[dict]:
        """Points of ``space``, in its order, in the evaluator's terms.

        Parameters
        ----------
        space : SettingSpace
            The sheet's.
        knobs : mapping, optional
            Values per knob of the space (its rows for the Tx FFE). None: every point the space permits. Given: their product, the
            knobs it leaves out at ``held``, less what the space's constraints refuse.
        held : mapping, optional
            The point the knobs left out keep, in either of the terms of :meth:`at`. None: the first of each list, and the solved
            instant at no offset.

        Returns
        -------
        list of dict

        Raises
        ------
        ValueError
            A knob the space does not sweep, or a value off its list.
        """
        names = (GAIN, CTLE, SHELF, TX, OFFSET)
        axes = [space.axis(k) for k in names]
        tables = (np.asarray(self.ctx.gffe_values, dtype=float), np.asarray(self.ctx.gdc_values, dtype=float),
                  np.asarray(self.ctx.lf_values, dtype=float))
        rows = {np.asarray(r, dtype=float).tobytes(): k for k, r in enumerate(self._padded())}

        def at_table(k, value):
            if k == 3:
                v = np.asarray(value, dtype=float)
                found = rows.get(v.tobytes()) if v.shape == next(iter(self._padded())).shape else None
                if found is None:
                    raise ValueError(f"the Tx FFE row {v} is not on the sheet's table")
                return found
            if k == 4:
                return float(value)
            at = np.flatnonzero(tables[k] == float(value))
            if not at.size:
                raise ValueError(f"{names[k]} = {value} is not on the sheet's list {tables[k]}")
            return int(at[0]) + (1 if k in (1, 2) else 0)

        def point(values):
            return {"gain": values[0], "ctle": values[1], "lf": values[2], "tx_ffe": values[3], "offset": values[4]}

        if knobs is None:
            return [point([at_table(k, axes[k].values[i]) for k, i in enumerate(at)]) for at in space.indices(relative=True)]
        unknown = set(knobs) - set(names)
        if unknown:
            raise ValueError(f"{sorted(unknown)}: not knobs of the sheet's space, which sweeps {names}")
        base = self.normal(held or {})
        start = [base["gain"], base["ctle"], base["lf"], base["tx_ffe"], base.get("offset")]
        lists = [[at_table(k, v) for v in knobs[n]] if n in knobs else [start[k]] for k, n in enumerate(names)]
        rules = [c for c in space.constraints if set(c.knobs) <= set(names[:4])]
        out = []
        for values in itertools.product(*lists):
            p = point(list(values))
            if p["offset"] is None:
                p.pop("offset")
                p["sample"] = base["sample"]
                if "fraction" in base:                  # the held instant's fraction
                    p["fraction"] = base["fraction"]
            value = {GAIN: tables[0][p["gain"]], CTLE: tables[1][p["ctle"] - 1], SHELF: tables[2][p["lf"] - 1], TX: self._padded()[p["tx_ffe"]]}
            if all(c.allows(value) for c in rules):
                out.append(p)
        return out

    def _padded(self):
        """The Tx FFE table's rows as the space lists them: every tap of the sheet."""
        grid = self.ctx.grid
        cursor, width = grid.cursor_index - 1, grid.taps.shape[1]
        return np.pad(grid.taps, ((0, 0), (grid.n_pre - cursor, grid.n_post - (width - cursor - 1))))

    def _observe(self, scope, objective, solvers, floor, stages=None):
        """One candidate of an open Tx FFE scope through its stages; with an objective of the slicer margin, through its figure of merit and
        then the final PDF of a copy of the channels."""
        fom = objective.fom if getattr(objective, "final", False) else objective
        obs = scope.observe(fom, solvers, floor=floor if fom is objective else -np.inf, stages=stages)
        if fom is objective or obs.stage != "figure":
            return obs
        best = Rec(FOM=-np.inf, cursor_i=np.zeros(0))
        scope.keep(best)
        com = self.final_margin(best)
        return Observation(obs.settings, "figure", obs.bounds, com, {"margin_db": com, "FOM": obs.figure})

    def final_margin(self, best) -> float:
        """The slicer margin of a kept candidate: :func:`~linkelf.engines.statistical.report.final_figures` on copies of the channels and of the
        run's records, so that the next candidate meets the channels as they were. Closes the open scopes."""
        if self.run_par is None:
            raise ValueError("the slicer margin needs the run's records: build the evaluator with run_par")
        fom = self.finish(best)
        self._replace(None)
        final = RP.final_figures([Rec(c) for c in self.chans], fom, self.run_par.copy(), self.sigma_bn)
        return float(np.real(final.figs.COM))

    def relax(self) -> bool:
        """Drop the eye's limit, as the second pass of a search does when nothing passed it: True when there was one to drop."""
        if not truth(self.do_c2m) or self.par.search.min_veo_test_mv == 0:
            return False
        self.par.search.min_veo_test_mv = 0.0
        return True

    def evaluate(self, points, objective, solvers, *, floor=-np.inf) -> list:
        """Every point, in any order: each shared scope is opened once, and the answers come in the order asked.

        Each candidate is solved on its own: no two candidates' Rx FFE solves share a batch, since a score's last bit depends on its
        row in one.

        **The eye's limit** (a sheet's VEO limit with a timing window) is kept: a point below it comes back at stage ``"dropped"``,
        with no figure. Whether a search drops the limit is decided over the whole set it searches, after it has seen whether any
        point passes (:meth:`relax`, as :class:`~linkelf.engines.base.GridSearch`'s second pass does when no point has a figure, and
        the reference search's), and a set of one is :meth:`at`'s, which drops it for its point. Dropping it here, a point at a time,
        would give a figure to a point of a set where another point passes the limit, which the search excludes.

        Parameters
        ----------
        points : sequence of mapping
            In either of the terms of :meth:`at`.
        objective : Objective
        solvers : linkelf.engines.base.Solvers
        floor : float, default -inf
            A candidate whose bound falls below it stops there, at stage ``"bound"``.

        Returns
        -------
        list of Observation
            Their ``values`` are copies of the candidate's records when it stopped.
        """
        norm = [self.normal(p) for p in points]
        key = [(p["gain"], p["ctle"], p["lf"], p["tx_ffe"]) for p in norm]
        out: list = [None] * len(norm)
        opened, scope, tx = self._last if self._last is not None else (None, None, None)   # what the last call left open
        for i in sorted(range(len(norm)), key=lambda i: key[i]):
            p = norm[i]
            if opened is None or opened[:3] != key[i][:3] or scope is None or not scope._live:
                scope = self.scope(gain=p["gain"], ctle=p["ctle"], lf=p["lf"])
                scope.prepare_noise()
                tx = None
            if tx is None or opened != key[i] or not tx._live:
                tx = scope.scope(tx_ffe=p["tx_ffe"], instant=solvers.instant)
            opened = key[i]
            settings = {"gain": p["gain"], "ctle": p["ctle"], "lf": p["lf"], "tx_ffe": p["tx_ffe"]}
            if tx.cursor is None:
                out[i] = Observation(settings, "illegal")
                continue
            obs = self._observe(tx.scope(**self._instant(tx, p)), objective, solvers, floor)
            out[i] = Observation(obs.settings, obs.stage, dict(obs.bounds), obs.figure, Rec(obs.values))
            self._last = (opened, scope, tx)
        return out

    def chosen(self, point, objective, solvers, evaluated) -> SearchOutcome:
        """A search's chosen point, through the scopes again and kept; ``evaluated``: what the search evaluated, which the outcome
        counts. With no point, the search failed, and the outcome says so."""
        if point is None:
            return SearchOutcome(Rec(eq_failed=True), True, evaluated)
        out = self.at(point, objective, solvers)
        out.candidates = evaluated
        return out

    def narrow(self, space, point):
        """``space`` with the knobs of ``point`` given, for a search inside a grid."""
        raise NotImplementedError("a search inside a grid point walks a whole sheet's space here; nest a grid in a grid on a link instead")

    def at(self, point, objective, solvers, space=None) -> SearchOutcome:
        """One candidate, through the scopes, and kept.

        Parameters
        ----------
        point : mapping
            In the evaluator's terms or a block's (see the class notes). What it leaves out takes the first of the list, a Tx FFE of
            its main tap alone, and the solved instant at no offset. A sample with no fraction is that grid sample; with one, the
            instant between grid samples (the class notes: a given instant).
        objective : Objective
        solvers : linkelf.engines.base.Solvers
        space : SettingSpace, optional
            The sheet's: a given instant must be one of its sampling offsets from the solved one (from its grid sample, for an
            instant that is not a whole number of samples from it).

        Returns
        -------
        SearchOutcome
            Failed when the candidate has no figure: no crossing to sample at, an Rx FFE outside its limits, or no eye.

        Raises
        ------
        ValueError
            A gain, a CTLE setting or a Tx FFE that is not on the sheet's tables, or an instant off its sampling offsets.
        """
        p = self.normal(point)
        fom = objective.fom if getattr(objective, "final", False) else objective
        best = Rec(FOM=-np.inf, cursor_i=np.zeros(0))
        ctle = self.scope(gain=p["gain"], ctle=p["ctle"], lf=p["lf"])
        ctle.prepare_noise()
        tx = ctle.scope(tx_ffe=p["tx_ffe"], instant=solvers.instant)
        if tx.cursor is not None:
            instant = self._instant(tx, p)
            offset = instant["offset"]
            allowed = None if space is None else np.asarray(space.axis(OFFSET).values, dtype=float)
            if allowed is not None and "sample" in p and offset not in allowed:
                raise ValueError(f"the sampling instant is {offset:g} samples from the solved one, and the sheet's offsets run "
                                 f"{allowed.min():g} to {allowed.max():g}")
            candidate = tx.scope(**instant)
            obs = candidate.observe(fom, solvers)
            if obs.stage == "dropped" and truth(self.do_c2m):       # the eye's limit, as the second pass of a search drops it
                self.par.search.min_veo_test_mv = 0.0
                candidate = tx.scope(**instant)
                obs = candidate.observe(fom, solvers)
            if obs.stage == "figure":
                candidate.keep(best)
        if is_empty(best.cursor_i):
            return SearchOutcome(Rec(eq_failed=True), True, 0)
        return SearchOutcome(self.finish(best), False, 1, {"par": self.par, "best": best})

    def leave_at(self, ctle, lf, tx_ffe=None):
        """Put the channels at a setting without evaluating it: its CTLE output and, with ``tx_ffe``, its Tx FFE
        output. Closes the open scopes, whose outputs are overwritten."""
        self._replace(None)
        CD.apply_ctle(self.chans, self.par, ctle, lf, self._main_response(ctle))
        if tx_ffe is not None:
            grid = self.ctx.grid
            pulses = CD.tx_ffe_pulses(self.chans, self.par, grid.taps.shape[1])
            CD.apply_tx_ffe(self.chans, pulses, grid.taps[tx_ffe, :], tied=self.ctx.tied)

    def finish(self, best) -> Rec:
        """The result record of the kept candidate ``best``."""
        return _create_output(Rec(eq_failed=False), best, self.chans, self.par)
