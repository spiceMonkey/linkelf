"""The statistical engine's solvers by name, and what a run takes from its records.

The inner layer of optimization: the sampling instant, the Rx FFE, the DFE and the ADC clip level of one candidate.
Each name below is registered in :data:`linkelf.engines.base.SOLVERS`:

======== ================================================================== ==========================
Role     Names                                                              Function
======== ================================================================== ==========================
instant  ``mm_instant``, ``mod_mm_instant``, ``peak_instant``,              ``candidate.sampling_instant``
         ``max_slope_instant``
rx_ffe   ``mmse``, ``zero_forcing``                                         ``candidate.rx_ffe``
dfe      ``clipped_cursors`` (option ``placement``)                         ``candidate.dfe``
adc_clip ``clip_rule``, ``given``                                           ``noise.clip_rule``, ``noise.given_clip``
======== ================================================================== ==========================

Each acts on the candidate's pulse response and declares ``takes="pulse"``, so a run of an engine whose runs give
no pulse refuses it (:func:`~linkelf.engines.base.check_solver_inputs`).

A solver here is a thin function over the one in :mod:`~linkelf.engines.statistical.candidate` or
:mod:`~linkelf.engines.statistical.noise`, looked up on that module when it is called. A function replaced on its module
is therefore the one a run calls, whichever solver reaches it.

:func:`from_parameters` is the one place a run's records choose the solvers and the objective's options, and
:func:`space_from_parameters` the one reader of the ranges a search walks.
"""

from __future__ import annotations

from functools import partial

import numpy as np

from linkelf.core.signal.dsp import taps as E
from linkelf.engines.base import SOLVERS, Solvers
from linkelf.engines.space import Axis, Constraint, SettingSpace
from linkelf.engines.statistical import candidate as CD
from linkelf.engines.statistical import noise as SN
from linkelf.engines.statistical._records import fvec, truth, vec
from linkelf.engines.statistical.objective import SignalToNoise

__all__ = ["from_parameters", "space_from_parameters", "GAIN", "CTLE", "SHELF", "TX", "OFFSET", "RX_BANKS", "DFE_BANKS"]

#: the swept knobs of a search, in the order it shares work, costliest first
GAIN, CTLE, SHELF, TX, OFFSET = ("rx_ffe.cursor_gain", "ctle.main.dc_gain_db", "ctle.shelf.dc_gain_db", "tx.ffe_taps",
                                 "sampler.phase_samples")
#: the floating banks' positions: settings, chosen inside the taps' solve in a reference run
RX_BANKS, DFE_BANKS = "rx_ffe.floating_banks", "dfe.floating_banks"


def _instant(sbr, par, search_1based, *, rule):
    return CD.sampling_instant(sbr, par, search_1based, rule=rule)


def _rx_ffe(sbr, cand, chans, par, rx_psd, xt_psd, tx_pulse, phases, memo, *, method, clip=None, noise_autocorr=None):
    return CD.rx_ffe(sbr, cand, chans, par, rx_psd, xt_psd, tx_pulse, phases, memo, method=method, clip=clip,
                     noise_autocorr=noise_autocorr)


def _clipped_cursors(sbr, cand, par, do_c2m, t_o, *, placement="contiguous"):
    return CD.dfe(sbr, cand, par, do_c2m, t_o, placement=placement)


def _clip_rule(r, par, chans, cursor, num_ui, M, *, signal_rms=True, memo=None):
    return SN.clip_rule(r, par, chans, cursor, num_ui, M, signal_rms=signal_rms, memo=memo)


def _given_clip(r, par, chans, cursor, num_ui, M, *, signal_rms=True, memo=None):
    return SN.given_clip(r, par, chans, cursor, num_ui, M, signal_rms=signal_rms, memo=memo)


_RULES = {"mm": "mm_instant", "mod_mm": "mod_mm_instant", "peak": "peak_instant", "max_dv": "max_slope_instant"}
for _rule, _name in _RULES.items():
    SOLVERS.register("instant", _name, partial(_instant, rule=_rule), takes="pulse")
SOLVERS.register("rx_ffe", "mmse", partial(_rx_ffe, method="MMSE"), takes="pulse")
SOLVERS.register("rx_ffe", "zero_forcing", partial(_rx_ffe, method="zero_forcing"), takes="pulse")
SOLVERS.register("dfe", "clipped_cursors", _clipped_cursors, takes="pulse")
SOLVERS.register("adc_clip", "clip_rule", _clip_rule, takes="pulse")
SOLVERS.register("adc_clip", "given", _given_clip, takes="pulse")


def from_parameters(chans, par, do_c2m):
    """The objective and the solvers of a search on a COM sheet's records.

    The only reader of ``par.run.fom_xtalk_model`` and ``par.run.dfe_bank_placement``
    (:func:`~linkelf.engines.statistical.candidate.fom_xtalk_model`,
    :func:`~linkelf.engines.statistical.candidate.dfe_bank_placement`, which keep the verification switches' precedence).

    Parameters
    ----------
    chans : list of Rec
    par : Parameters
        The search's working records.
    do_c2m : bool
        Read the figure of merit from the eye in the timing window ``T_O``.

    Returns
    -------
    objective : SignalToNoise
    solvers : linkelf.engines.base.Solvers
    """
    objective = SignalToNoise(xtalk=CD.fom_xtalk_model(par), par=par, thru=chans[0], eye=do_c2m,
                       solved=truth(par.run.rx_ffe_with_mmse))
    rx_ffe = None
    if truth(par.ffe.use):
        rx_ffe = SOLVERS.make("rx_ffe", "mmse" if str(par.ffe.opt_method).upper() == "MMSE" else "zero_forcing")
    chain = par.run.adc_chain
    clip = "given" if chain is not None and chain.source == "given" else "clip_rule"
    solvers = Solvers(instant=SOLVERS.make("instant", _RULES[CD._timing_rule(par)]), rx_ffe=rx_ffe,
                      dfe=SOLVERS.make("dfe", "clipped_cursors", placement=CD.dfe_bank_placement(par)),
                      adc_clip=SOLVERS.make("adc_clip", clip))
    return objective, solvers


def _tx_rows(grid):
    """Every tap of the sheet per Tx FFE row, those the grid leaves out as zero included, and the column names; the
    cursor's is empty: its limit is ``c(0)``, a constraint."""
    cursor, width = grid.cursor_index - 1, grid.taps.shape[1]
    rows = np.pad(grid.taps, ((0, 0), (grid.n_pre - cursor, grid.n_post - (width - cursor - 1))))
    return rows, tuple("" if k == grid.n_pre else f"c({k - grid.n_pre})" for k in range(rows.shape[1]))


def space_from_parameters(par, solvers):
    """The settings a search may try on a COM sheet's working records: the one reader of the ranges it walks.

    Swept: the Rx FFE gain, the two CTLE gains, the rows of the Tx FFE, which the FEXT transmitters follow, and the sampling
    offsets, relative to the anchor solved per row. Solved, so not listed: the anchor, the taps, the floating banks'
    positions (802.3 93A.1.6, Annex 178A) and the ADC clip level. A limit named as on the sheet applies to the gains and the
    Tx FFE taps; the sampling offsets and the Rx FFE gain cannot be cut.

    Parameters
    ----------
    par : Parameters
        The search's working records.
    solvers : linkelf.engines.base.Solvers
        Each solved axis names its solver.

    Returns
    -------
    space : linkelf.engines.space.SettingSpace
    grid : linkelf.engines.statistical.search.TxFfeGrid
        The table behind the Tx FFE rows.
    """
    from linkelf.engines.statistical import search as SR  # its rules read the sheet, and it imports this module

    ts_range = fvec(par.rx.sample_adjust)
    offsets = np.arange(ts_range[0], ts_range[1] + 0.5)
    gffe_values = vec(par.ffe.cursor_gain) if truth(par.ffe.use) else np.array([0.0])
    gdc_values, lf_values = vec(par.ctle.g_dc_db), vec(par.ctle.g_dc2_db)
    grid = SR.tx_ffe_grid(par.tx.ffe_steps)
    qual = np.atleast_2d(E.ctle_qualification(par.ctle.kind, gdc_values, lf_values, par.ctle.g_qual, par.ctle.g2_qual))
    bands = {(float(lf), float(g)): qual[j, i] != 0 for j, lf in enumerate(lf_values) for i, g in enumerate(gdc_values)}
    gdc_min, c0_min, cursor = par.ctle.gdc_min, par.tx.c0_min, grid.n_pre
    rows, columns = _tx_rows(grid)

    def named(solver):
        return getattr(solver, "name", getattr(solver, "__name__", str(solver)))

    axes = [Axis(GAIN, values=gffe_values, source="crusor_gain", fixed=True),
            Axis(CTLE, values=gdc_values, source="g_DC"),
            Axis(SHELF, values=lf_values, source="" if par.ctle.kind in ("CL93", "CL120e") else "g_DC_HP"),
            Axis(TX, values=rows, tied=("tx_fext.ffe_taps",), columns=columns),
            Axis("sampler.anchor", solved_by=named(solvers.instant), source="ts_anchor"),
            Axis(OFFSET, values=offsets, relative_to="sampler.anchor", source="sample_adjustment", fixed=True),
            Axis("dfe.taps", solved_by=named(solvers.dfe), source="bmax, bmin")]
    if solvers.rx_ffe is not None:
        axes.append(Axis("rx_ffe.taps", solved_by=named(solvers.rx_ffe),
                         source="ffe_pre_tap1_max, ffe_post_tap1_max, ffe_tapn_max"))
    if truth(par.ffe.floating):
        axes.append(Axis(RX_BANKS, solved_by=named(solvers.rx_ffe), source="N_bf, N_bg, N_bmax"))
    if truth(par.dfe.floating):
        axes.append(Axis(DFE_BANKS, solved_by=named(solvers.dfe), source="N_bf, N_bg, N_bmax"))
    if par.rx.n_qb != 0 and solvers.adc_clip is not None:
        axes.append(Axis("adc.clip_v", solved_by=named(solvers.adc_clip), source="P_qc, clip_method"))
    constraints = (Constraint("G_Qual", (CTLE, SHELF), lambda p: bands[float(p[SHELF]), float(p[CTLE])], "gqual, g2qual"),
                   Constraint("GDC_MIN", (CTLE, SHELF), lambda p: not (gdc_min != 0 and p[CTLE] + p[SHELF] > gdc_min), "GDC_MIN",
                              after_apply=True),
                   Constraint("c(0)", (TX,), lambda p: not p[TX][cursor] < c0_min, "tx_ffe_c0_min"))
    return SettingSpace(tuple(axes), constraints), grid
