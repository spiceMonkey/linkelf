"""The statistical engine's search of a sheet's equalizer settings: the candidate grid, what every candidate reuses, and
:func:`optimize`, which runs an optimizer on the current channels.

The candidate grid is Rx FFE gain x CTLE gain x CTLE low-frequency gain x Tx FFE setting x sampling offset, and the best
setting is the one with the highest figure of merit (802.3 93A.1.6). An optimizer (:class:`~linkelf.engines.base.Optimizer`)
chooses what to evaluate and keeps the best; the numbers of each candidate come from
:mod:`linkelf.engines.statistical.evaluate`, which does the work that does not depend on the sampling offset once per outer
setting.

- :class:`TxFfeGrid` and :func:`tx_ffe_grid`: the Tx FFE settings;
- :func:`search_settings`: what every candidate reuses, among it the window the pulse's peak is searched in;
- :func:`optimize`: an optimizer on the current channels, in this process or, for one that can run on a "spawn" process
  pool, there (:func:`optimize`, Notes).
"""

from __future__ import annotations

import re
from dataclasses import dataclass

import numpy as np

from linkelf.core.signal.dsp import taps as E
from linkelf.core.operators import transforms as N
from linkelf.engines.base import Optimizer
from linkelf.engines.statistical import candidate as CD
from linkelf.engines.statistical import chain
from linkelf.engines.statistical._records import fvec, truth, vec
from linkelf.engines.statistical.records import Rec
from linkelf.engines.statistical.evaluate import Evaluator, SearchOutcome
from linkelf.engines.statistical.solvers import CTLE, GAIN, SHELF, TX, from_parameters, space_from_parameters

__all__ = ["TxFfeGrid", "tx_ffe_grid", "search_settings", "optimize", "SearchOutcome", "resolve_workers",
           "MAX_AUTO_WORKERS"]


# ------------------------------------------------------------------ grid and settings

@dataclass(frozen=True)
class TxFfeGrid:
    """The transmitter FFE settings a sheet's search tries, from :func:`tx_ffe_grid`.

    Attributes
    ----------
    taps : numpy.ndarray
        Shape (n_settings, n_taps): every setting's taps, the cursor included (one minus the sum of the others' magnitudes).
    cursor_index : int
        The 1-based column of the cursor tap in ``taps``.
    swept : numpy.ndarray
        The 1-based indices of the taps with more than one value, the longest list first.
    value_index : numpy.ndarray
        Shape (n_settings, n_all_taps): per setting, the 1-based index of each tap's value in its list.
    cursor : numpy.ndarray
        The cursor tap's value of each setting.
    n_pre : int, default 0
        The sheet's precursor taps, those left out of ``taps`` included.
    n_post : int, default 0
        Its post-cursor taps, likewise.
    """

    taps: np.ndarray
    cursor_index: int
    swept: np.ndarray
    value_index: np.ndarray
    cursor: np.ndarray
    n_pre: int = 0
    n_post: int = 0


def tx_ffe_grid(steps: dict) -> TxFfeGrid:
    """The Tx FFE settings to search, from ``tx_ffe_cm<k>_values`` / ``tx_ffe_cp<k>_values``.

    Examples
    --------
    >>> g = tx_ffe_grid({"cm1": np.array([-0.1, 0.0]), "cp1": 0.0})
    >>> g.taps.tolist(), g.cursor_index, g.swept.tolist()
    ([[-0.1, 0.9], [0.0, 1.0]], 2, [1.0])
    """
    n_pre = sum(1 for k in steps if re.fullmatch(r"cm\d+", k))
    n_post = sum(1 for k in steps if re.fullmatch(r"cp\d+", k))
    pre = [steps[f"cm{i}"] for i in range(n_pre, 0, -1)]
    post = [steps[f"cp{i}"] for i in range(1, n_post + 1)]
    s = E.tx_ffe_sweep(pre, post)
    index = np.ones((s.taps.shape[0], 1)) if n_pre + n_post == 0 else s.value_index + 1.0
    return TxFfeGrid(np.atleast_2d(s.taps), int(s.cursor_column + 1), s.swept + 1.0, np.atleast_2d(index),
                     vec(s.cursor), n_pre, n_post)


def _peak_search_range(chans, par, window_ui=20):
    """1-based sample range (start, end) around the unequalized THRU pulse peak (+-``window_ui`` UI)."""
    M = int(par.signal.samples_per_ui)
    uneq, _ = CD._response_fields(par)
    if truth(par.file.td_input):
        peak = int(np.argmax(fvec(chans[0].uneq_pulse_response))) + 1
    else:
        peak = int(np.argmax(N.boxcar_pulse(chans[0].uneq_imp_response, M))) + 1
    start = max(peak - window_ui * M, 1)
    end = min(peak + window_ui * M, np.size(chans[0][uneq]))
    return start, end


def search_settings(chans, par) -> Rec:
    """Values every candidate reuses: H_r, the receiver-noise shape H_sy, the CTLE qualification
    and the peak search range."""
    f = fvec(chans[0].faxis)
    s = Rec(H_r=chain.rx_filters(par, f))
    if truth(par.noise.use_eta0_psd):
        fspike = 1e9
        s.H_sy = np.sinc(np.sqrt(2) * (f - fspike) / fspike) ** 2
    else:
        s.H_sy = np.ones(f.size)
    s.qual = E.ctle_qualification(par.ctle.kind, par.ctle.g_dc_db, par.ctle.g_dc2_db, par.ctle.g_qual, par.ctle.g2_qual)
    s.start_max_idx, s.end_max_idx = _peak_search_range(chans, par)
    s.Peak_Search_Range = np.arange(s.start_max_idx, s.end_max_idx + 1, dtype=float)
    return s


# ------------------------------------------------------------------ what a search reads

@dataclass
class _Ctx:
    """What the evaluator reads and never changes while a search runs (:func:`_prepare`)."""

    f: np.ndarray
    gffe_values: np.ndarray
    gdc_values: np.ndarray
    lf_values: np.ndarray
    grid: TxFfeGrid
    settings: Rec
    mmse: bool
    M: int
    t_o: float
    tied: tuple  #: the kinds of aggressor whose Tx FFE moves with the THRU's


def _working_parameters(par):
    """The search's working copy of the parameters."""
    par = par.copy()
    ts_range = fvec(par.rx.sample_adjust)
    if ts_range.size == 1:
        par.rx.sample_adjust = np.array([0.0, ts_range[0]])
    par.run.n_dfe_passed = par.dfe.n_taps
    if truth(par.dfe.floating):
        par.dfe.n_taps = par.dfe.n_bmax
    par.run.rx_ffe_with_mmse = 1.0 if (truth(par.ffe.use) and par.ffe.opt_method == "MMSE") else 0.0
    if par.ctle.kind in ("CL93", "CL120e"):
        par.ctle.g_dc2_db = 0.0
    if par.search.speed_up == 1:
        par.noise.bin_v = 1e-4
        par.response.truncation_threshold = 1e-3
    return par


def _prepare(chans, par, do_c2m):
    """The working records, what the evaluator reads, and the space, the objective and the solvers on them."""
    par = _working_parameters(par)
    f = fvec(chans[0].faxis)
    M = int(par.signal.samples_per_ui)
    t_o = max(0.0, np.floor((par.report.t_o_mui / 1000) * M)) if truth(do_c2m) else 0.0
    objective, solvers = from_parameters(chans, par, do_c2m)
    space, grid = space_from_parameters(par, solvers)
    par.run.cursor_index = grid.cursor_index
    settings = search_settings(chans, par)
    tied = tuple(k.split(".")[0].removeprefix("tx_").upper() for k in space.axis(TX).tied)
    ctx = _Ctx(f, space.axis(GAIN).values, space.axis(CTLE).values, space.axis(SHELF).values, grid, settings,
               truth(par.run.rx_ffe_with_mmse), M, t_o, tied)
    return par, ctx, space, objective, solvers


# ------------------------------------------------------------------ the search

#: auto worker count cap (``workers=None`` without ``LINKELF_WORKERS``)
MAX_AUTO_WORKERS = 8
#: with an automatic worker count, searches with fewer candidates than this run serially (starting
#: the pool costs more than it saves)
AUTO_MIN_CANDIDATES = 200


def resolve_workers(workers=None) -> int:
    """The worker count of the equalizer search.

    ``None`` (auto): the environment variable ``LINKELF_WORKERS`` if set, else ``os.cpu_count()`` capped
    at :data:`MAX_AUTO_WORKERS`. An int: that count (1 = serial). Always at least 1.

    Examples
    --------
    >>> resolve_workers(1), resolve_workers(3)
    (1, 3)
    """
    import os

    if workers is None:
        env = os.environ.get("LINKELF_WORKERS", "").strip()
        workers = int(env) if env else min(os.cpu_count() or 1, MAX_AUTO_WORKERS)
    workers = int(workers)
    if workers < 1:
        raise ValueError(f"workers must be at least 1, not {workers}")
    return workers


def _on_sheet(chans, par, sigma_bn, do_c2m, search: Optimizer):
    """``search`` with the evaluator, the space, the objective and the solvers of one search of the current channels, on
    working copies of the parameters. A pool worker rebuilds the same from the same inputs (``_parallel.init``)."""
    work, ctx, space, objective, solvers = _prepare(chans, par, do_c2m)
    return search, Evaluator(chans, work, sigma_bn, do_c2m, ctx, run_par=par), space, objective, solvers


def optimize(chans, par, sigma_bn, do_c2m, search: Optimizer, objective=None, solvers=None) -> SearchOutcome:
    """The setting ``search`` chooses for the current channels: by default the one with the highest figure of merit
    (802.3 93A.1.6).

    Parameters
    ----------
    chans : list of Rec
        Channels with time-domain responses (:func:`channels.to_time_domain`); the CTLE output
        fields are written in place.
    par : Parameters
        The parameters; a copy is used (the search sets its own working values). ``par.run.workers``
        (see :func:`resolve_workers`) sets how many processes may evaluate the candidates.
    sigma_bn : float
        Calibration noise (Rx calibration).
    do_c2m : bool
        Use the eye in the timing window ``T_O`` (C2M) as the figure of merit.
    search : Optimizer
        What chooses (a search has to be asked for).
    objective : Objective, optional
        Default: the sheet's figure of merit. Given, the search runs in this process.
    solvers : linkelf.engines.base.Solvers, optional
        Default: the sheet's solvers. Given, the search runs in this process.

    Returns
    -------
    SearchOutcome
        ``result`` holds the chosen setting: ``txffe``, ``ctle``, ``best_G_high_pass``, ``t_s``
        (1-based sampling instant), ``A_s``, ``DFE_taps``, ``RxFFE``, ``FOM``, ``sbr`` and the
        noise terms of that candidate.

    Notes
    -----
    With more than one worker, an optimizer that says it can run on a process pool (``parallel``) is given
    ``pool=(inputs, workers)``: ``inputs`` are this call's arguments, which reach each worker once, by a temporary file:
    pickled once into a new file of the search's own (:func:`linkelf.engines.statistical._parallel.inputs_file`), which
    each worker's initializer loads (:func:`linkelf.engines.statistical._parallel.init_from_file`). That costs a temporary
    file the size of the inputs (about 0.2 GB on the largest sheets) while the search runs; it is removed when the pool is
    done, also when the pool or a task raises. Each worker rebuilds the evaluator, the space, the objective and the
    solvers from them, the optimizer prepares what its tasks share (``prepare_worker``), and
    :func:`~linkelf.engines.statistical._parallel.run` hands each task to its ``run_task``. The optimizer gives None
    when its result must come from a search in this process, which then runs. A search given an objective or solvers
    runs in this process, as does, with an automatic worker count (``par.run.workers_auto``), a search of fewer than
    :data:`AUTO_MIN_CANDIDATES` candidates.
    """
    inputs = (chans, par, sigma_bn, do_c2m, search)
    given = objective, solvers
    search, ev, space, objective, solvers = _on_sheet(*inputs)
    workers = resolve_workers(1 if ev.par.run.workers is None else ev.par.run.workers)
    small = ev.par.run.workers_auto is not None and truth(ev.par.run.workers_auto) and space.count(relative=True) < AUTO_MIN_CANDIDATES
    if workers > 1 and search.parallel and given == (None, None) and space.count() > 1 and not small:
        out = search.search(ev, space, objective, solvers, pool=(inputs, workers))
        if out is not None:
            return out
        search, ev, space, objective, solvers = _on_sheet(*inputs)
    if given[0] is not None:
        objective = given[0].on(objective) if getattr(given[0], "final", False) and given[0].fom is None else given[0]
    return search.search(ev, space, objective, solvers if given[1] is None else given[1])
