"""What a search on the time-domain engine minimizes: :class:`Ber`, the bit error ratio a run counts, :class:`Bler`, the block
error ratio of Annex 174A that bounds it from above, and :class:`Tdecq`, a transmitter's eye closure measured by a reference receiver.

The statistical engine's objectives read a probability; :class:`Ber` reads a count, so its resolution is one error in the bits of
a run, and a run with no error says only that the ratio is below one over that count. :class:`Bler` reads the same decisions by the
PMA methods of P802.3dj D3.3 174A.9 (:func:`~linkelf.core.analysis.error_ratio.error_ratio_report`) and gives the upper bound of
the block error ratio the run supports, so a search never prefers a setting on the luck of a short run.

:class:`Tdecq` is the scoring rule of TDECQ (IEEE 802.3-2022 121.8.5, P802.3dj D3.3 180.9.6): on the captures of a reference
receiver, one per test-fiber corner and one without the test fiber, it calls the reference equalizer (a solver of the role
``reference_equalizer``, :mod:`linkelf.engines.timedomain.solvers`) and reads TDECQ, worst over the corners, TDECQ less
10 log10(C_eq), TECQ, |TDECQ - TECQ|, the outer OMA and the extinction ratio, and checks each against its limits
(:class:`Limit`), with the margin of each. Given a hit ratio, it also reads the transmitter's overshoot, undershoot and power
excursion on the same captures with no equalizer (IEEE 802.3-2022 140.7.7, 140.7.8; P802.3dj D3.3 180.9.9, 180.9.10;
:mod:`linkelf.core.analysis.optical.excursion`). It holds numbers only: :mod:`linkelf.system.tdecq` builds it from a profile.
"""

from __future__ import annotations

import math
import warnings as _warnings
from dataclasses import dataclass, field
from typing import Literal, Mapping

import numpy as np

from linkelf.core.analysis import error_ratio as E
from linkelf.core.analysis.optical import tdecq as T
from linkelf.core.analysis.optical.excursion import EyeExcursions, excursions
from linkelf.engines.base import Objective
from linkelf.engines.timedomain.solvers import ROLE, solver_options, tdecq_result

__all__ = ["Ber", "Bler", "BLER_METHODS", "decided_and_sent", "Tdecq", "TdecqReport", "Limit", "Check", "TECQ", "QUANTITIES",
           "EXCURSION_CAPTURES"]

#: the name of the capture taken without the test fiber, which gives TECQ (140.7.6, 180.9.7)
TECQ = "tecq"

#: what a :class:`TdecqReport` reads, and what a :class:`Limit` may bound
QUANTITIES = ("tdecq_db", "tdecq_less_ceq_db", "tecq_db", "tdecq_minus_tecq_db", "tdecq_or_tecq_db", "oma_outer_dbm",
              "oma_minus_tdecq_dbm", "oma_minus_tecq_dbm", "extinction_ratio_db", "average_power_dbm", "ceq",
              "overshoot_pct", "undershoot_pct", "power_excursion_dbm")

#: where :class:`Tdecq` reads the power excursion: the capture the outer OMA is read on (the TECQ capture, 140.7.8), or every
#: capture, the worst
EXCURSION_CAPTURES = ("tecq", "all")


class Ber(Objective):
    """The bit error ratio a time-domain run counts (``values["ber"]``): lower is better, and of equal ratios the first stays.

    It has no bound, so an optimizer gets no early skip from it.

    Examples
    --------
    >>> from linkelf.engines.base import Observation
    >>> b = Ber()
    >>> b.value(Observation({}, "figure", values={"ber": 1e-3})), b.better(1e-4, 1e-3), b.better(1e-3, 1e-3)
    (0.001, True, False)
    >>> b.value(Observation({}, "figure", values={})) is None
    True
    """

    name = "ber"
    needs = frozenset(("ber",))
    stages = ()

    def value(self, obs):
        """The counted ratio; None for a run that counted none (its last block makes no decision)."""
        v = obs.values.get("ber")
        return None if v is None or (isinstance(v, float) and math.isnan(v)) else float(v)

    def better(self, a, b) -> bool:
        return a < b


#: the block error ratio a :class:`Bler` gives: one lane's by P802.3dj D3.3 174A.9.6, the worst lane's; or all lanes' by 174A.9.7
BLER_METHODS = ("per_lane", "all_lanes")

#: the keywords of an error ratio allocation (:func:`linkelf.profiles.error_ratio.error_ratio_arguments`)
_ALLOCATION = ("ber_total", "ber_added", "bler_limit", "p")


def decided_and_sent(values) -> tuple[np.ndarray, np.ndarray]:
    """A time-domain run's decisions and the symbols sent, aligned, from the first UI it counted: what its error count compares.

    Parameters
    ----------
    values : mapping
        A run's ``values`` (:meth:`~linkelf.engines.timedomain.engine.TimeDomainEngine.run`): ``decisions``, ``symbols``,
        ``delay_ui`` and ``counted_from_ui``.

    Returns
    -------
    decided, sent : numpy.ndarray
        Equal length; decision n is for symbol n.

    Raises
    ------
    ValueError
        A run that made no decisions.

    Examples
    --------
    >>> v = {"decisions": (0, np.array([9, 1, 2, 3, 0])), "symbols": np.array([1, 2, 3, 0, 1]), "delay_ui": 1, "counted_from_ui": 0}
    >>> [x.tolist() for x in decided_and_sent(v)]
    [[1, 2, 3, 0], [1, 2, 3, 0]]
    """
    if "decisions" not in values:
        raise ValueError("the run made no decisions: its last block does not decide")
    dec_start, dec = values["decisions"]
    sym, delay, first = np.asarray(values["symbols"]), int(values["delay_ui"]), int(values["counted_from_ui"])
    last = min(sym.size, dec_start + np.size(dec) - delay)
    return np.asarray(dec)[first + delay - dec_start: last + delay - dec_start], sym[first:last]


class Bler(Objective):
    """The block error ratio of a time-domain run by the PMA methods of P802.3dj D3.3 Annex 174A, as its upper bound at a
    confidence: what a search minimizes for a PMD whose clause states its receiver's error ratio as a BLER (lower is better).

    The run's decisions and symbols (:func:`decided_and_sent`) make one lane's histogram of errored test symbols per test block
    (174A.9.2, 174A.9.3), and :func:`~linkelf.core.analysis.error_ratio.error_ratio_report` its BLER by 174A.9.6 with the bounds
    the run supports (:func:`~linkelf.core.analysis.error_ratio.histogram_bounds`). The objective's figure is the **upper**
    bound, so a setting that had no error by luck in a short run is not preferred to one measured longer: an error-free run of n
    test blocks gives a bound that falls with n, never below what the run proves. An observation that holds a report already
    (``values["error_ratio"]``, an :class:`~linkelf.core.analysis.error_ratio.ErrorRatioReport`, one entry per lane) is read as it
    is.

    It holds numbers only: an error ratio allocation, the keywords of
    :func:`~linkelf.profiles.error_ratio.error_ratio_arguments` (BERtotal, BERadded, the BLER limit, p and the clause's mask), which
    :func:`linkelf.system.stressed_rx.bler_objective` reads from a profile. A mapping without one is refused.

    Parameters
    ----------
    allocation : mapping
        ``ber_total``, ``ber_added``, ``bler_limit``, ``p``, and optionally ``mask`` (Hmax(1) to Hmax(K)).
    method : {"per_lane", "all_lanes"}, default "per_lane"
        174A.9.6, the worst lane's BLER; or 174A.9.7, every lane's together (a report of all p lanes only).
    confidence : float, default 0.99

    Examples
    --------
    >>> from linkelf.engines.base import Observation
    >>> b = Bler({"ber_total": 2.921e-4, "ber_added": 6.4e-5, "bler_limit": 1.45e-11, "p": 1})
    >>> tx = np.zeros(4 * 2720 * 3, dtype=int); rx = tx.copy(); rx[::25] = 1           # every fifth test symbol errored
    >>> v = {"decisions": (0, rx), "symbols": tx, "delay_ui": 0, "counted_from_ui": 0}
    >>> up = b.value(Observation({}, "figure", values=v))
    >>> rep = b.report(v)
    >>> up == rep.lanes[0].bler_bounds[1] and up >= rep.lanes[0].bler, rep.verdicts["per_lane"]
    (True, 'fail')
    """

    name = "bler"
    needs = frozenset(("decisions", "symbols", "delay_ui"))
    stages = ()

    def __init__(self, allocation, *, method: str = "per_lane", confidence: float = 0.99):
        a = dict(allocation) if isinstance(allocation, Mapping) else None
        missing = [k for k in _ALLOCATION if a is None or a.get(k) is None]
        if missing:
            raise ValueError(f"a block error ratio needs an error ratio allocation ({', '.join(_ALLOCATION)}; "
                             f"linkelf.profiles.error_ratio.error_ratio_arguments), which this lacks: {missing}")
        if method not in BLER_METHODS:
            raise ValueError(f"method is one of {BLER_METHODS}, not {method!r}")
        if not 0.5 < float(confidence) < 1.0:
            raise ValueError("confidence is in (0.5, 1)")
        E.ber_max(a["ber_total"], a["ber_added"])                      # checks the two
        if not 0.0 < float(a["bler_limit"]) < 1.0:
            raise ValueError(f"bler_limit is a ratio in (0, 1), not {a['bler_limit']!r}")
        self.allocation = {"ber_total": float(a["ber_total"]), "ber_added": float(a["ber_added"]), "bler_limit": float(a["bler_limit"]),
                           "p": int(a["p"]), "mask": None if a.get("mask") is None else tuple(float(x) for x in a["mask"])}
        E.hmax(1e-4, p=self.allocation["p"])                           # p divides 544
        self.method, self.confidence = method, float(confidence)

    def report(self, values) -> E.ErrorRatioReport:
        """The run's error ratio report (``values["error_ratio"]`` when it holds one), one lane: its decisions."""
        rep = values.get("error_ratio")
        if isinstance(rep, E.ErrorRatioReport):
            return rep
        decided, sent = decided_and_sent(values)
        return E.error_ratio_report([decided], [sent], confidence=self.confidence, **self.allocation)

    def value(self, obs):
        """The upper bound of the BLER: the worst lane's by 174A.9.6, or all lanes' by 174A.9.7; None for a run that made no
        decisions or holds no whole set of test blocks, and with ``"all_lanes"`` for a report of fewer than p lanes."""
        v = obs.values
        if not isinstance(v.get("error_ratio"), E.ErrorRatioReport):
            if "decisions" not in v:
                return None
            per_set = E.INTERLEAVE * E.TEST_SYMBOL_PAM4 * (E.CODEWORD_SYMBOLS // self.allocation["p"])
            if decided_and_sent(v)[0].size < per_set:
                return None
        rep = self.report(v)
        if self.method == "all_lanes":
            return None if rep.bler_all_lanes_bounds is None else float(rep.bler_all_lanes_bounds[1])
        return float(max(lane.bler_bounds[1] for lane in rep.lanes))

    def better(self, a, b) -> bool:
        return a < b


@dataclass(frozen=True)
class Limit:
    """One limit of a compliance check: a quantity of a :class:`TdecqReport` at most, or at least, a level.

    Attributes
    ----------
    quantity : str
        One of :data:`QUANTITIES`.
    bound : {"max", "min"}
    value : float
        The level, or with ``plus`` its constant part.
    plus : str, optional
        A quantity added to ``value``: an OMA minimum that grows with TDECQ is ``Limit("oma_outer_dbm", "min", -1.5,
        plus="tdecq_db", when=("tdecq_db", 1.4, 3.4))``.
    when : (str, float or None, float or None), optional
        The row applies while that quantity is at least the first number and below the second (None: open). A limit
        split by the extinction ratio is two rows.
    source : str
        Where it comes from (document, clause, table).

    Examples
    --------
    >>> lim = Limit("oma_outer_dbm", "min", -1.5, plus="tdecq_db", when=("tdecq_db", 1.4, 3.4))
    >>> q = {"tdecq_db": 2.0, "oma_outer_dbm": 1.0}
    >>> lim.applies(q), lim.level(q)
    (True, 0.5)
    """

    quantity: str
    bound: Literal["max", "min"]
    value: float
    plus: str | None = None
    when: tuple | None = None
    source: str = ""

    def __post_init__(self):
        if self.bound not in ("max", "min"):
            raise ValueError(f"a limit's bound is 'max' or 'min', not {self.bound!r}")
        for q in (self.quantity, self.plus, None if self.when is None else self.when[0]):
            if q is not None and q not in QUANTITIES:
                raise ValueError(f"{q!r} is not a quantity a TDECQ report reads: {QUANTITIES}")
        if self.when is not None and len(self.when) != 3:
            raise ValueError("when is (quantity, low, high), an end None for open")

    def applies(self, quantities: Mapping[str, float]) -> bool:
        """Whether the row's condition holds for these quantities (always, without one)."""
        if self.when is None:
            return True
        q, lo, hi = self.when
        x = quantities[q]
        return (lo is None or x >= lo) and (hi is None or x < hi)

    def level(self, quantities: Mapping[str, float]) -> float:
        """The level at these quantities."""
        return float(self.value + (quantities[self.plus] if self.plus else 0.0))


@dataclass(frozen=True)
class Check:
    """A limit applied: the measured value against its level, and the margin (positive: inside the limit).

    ``proven`` is False when the outcome rests on a reference-equalizer search that did not converge and could go the other
    way: such a search's best point is real taps, so its TDECQ is at or above the least, which proves a pass of
    "TDECQ at most" but not a fail (:meth:`Tdecq.check`).
    """

    quantity: str
    bound: str
    limit: float
    measured: float
    margin: float
    passed: bool
    source: str = ""
    proven: bool = True


@dataclass(frozen=True)
class TdecqReport:
    """What :meth:`Tdecq.measure` found.

    Attributes
    ----------
    results : mapping of str to TdecqResult
        Per capture: each test-fiber corner, and :data:`TECQ` for the one without the test fiber.
    searches : mapping of str to TdecqSearch
        ``min_tdecq``'s search per capture (its convergence, evaluations, start); empty for the other solvers.
    quantities : mapping of str to float
        :data:`QUANTITIES`: TDECQ the largest over the corners, TDECQ less 10 log10(C_eq) the largest over them, TECQ, |TDECQ -
        TECQ|, the outer OMA, the extinction ratio and the average power of the capture they are read on; with a hit ratio, the
        overshoot and undershoot the largest over every capture and the power excursion of its capture or captures (NaN for
        what was not measured).
    worst : str
        The corner of the largest TDECQ.
    checks : tuple of Check
        Every limit that applied.
    solver : tuple
        ``(role, name, options)``, the options with the defaults the solver took (:func:`~linkelf.engines.timedomain.solvers.solver_options`).
    warnings : tuple of str
        The solver's, a search that did not converge among them.
    excursions : mapping of str to EyeExcursions
        With a hit ratio: per capture (the scored ones and the one the outer OMA is read on), its Pmax, Pmin, P3, P0, overshoot,
        undershoot and power excursion (:func:`~linkelf.core.analysis.optical.excursion.excursions`); empty without.
    """

    results: Mapping[str, T.TdecqResult]
    searches: Mapping[str, T.TdecqSearch]
    quantities: Mapping[str, float]
    worst: str
    checks: tuple = ()
    solver: tuple = ()
    warnings: tuple = ()
    excursions: Mapping[str, EyeExcursions] = field(default_factory=dict)

    @property
    def passed(self) -> bool:
        """Whether every check passed (True with none). What the numbers prove is :attr:`verdict`."""
        return all(c.passed for c in self.checks)

    @property
    def verdict(self) -> str:
        """``"fail"`` when a check fails for certain, else ``"not proven"`` when a check's outcome rests on a search that did not
        converge (:attr:`Check.proven`), else ``"pass"`` (with no checks too)."""
        if any(not c.passed and c.proven for c in self.checks):
            return "fail"
        return "not proven" if any(not c.proven for c in self.checks) else "pass"

    @property
    def tdecq_db(self) -> float:
        return float(self.quantities["tdecq_db"])

    def table(self) -> list[tuple]:
        """One row per check: (quantity, measured, bound, limit, margin, passed)."""
        return [(c.quantity, c.measured, c.bound, c.limit, c.margin, c.passed) for c in self.checks]


#: the name of the capture the outer OMA is read on in :attr:`TdecqReport.excursions`, when it is not one of the scored captures
_POWER = "power"


def _dbm(w) -> float:
    return float(10 * np.log10(w * 1e3)) if w > 0 else -np.inf


def _bias(searches, corners, worst) -> dict:
    """Which quantities rest on a search that did not converge, and which way they can be off.

    An unfinished search's TDECQ is at or above the least (its best point is real taps): 1, overstated. TDECQ over the corners is
    exact while the worst corner's search converged, the others' true values being at most theirs; C_eq and TDECQ less
    10 log10(C_eq) can be off either way (None), and so can |TDECQ - TECQ|.
    """
    unfinished = lambda k: k in searches and not searches[k].converged  # noqa: E731
    b = {}
    if any(unfinished(k) for k in corners):
        b["tdecq_less_ceq_db"] = None
        if unfinished(worst):
            b.update(tdecq_db=1, ceq=None)
    if TECQ not in corners and unfinished(TECQ):
        b["tecq_db"] = 1
    td, te = b.get("tdecq_db", 0), b.get("tecq_db", 0)
    if td or te:
        b["tdecq_minus_tecq_db"] = None
        b["tdecq_or_tecq_db"] = 1
    if td:
        b["oma_minus_tdecq_dbm"] = -1
    if te:
        b["oma_minus_tecq_dbm"] = -1
    return b


def _proven(lim: Limit, passed: bool, bias: Mapping[str, int | None]) -> bool:
    """Whether a check's outcome stands whatever the true value of each biased quantity it reads (:meth:`Tdecq.check`)."""
    if lim.when is not None and bias.get(lim.when[0], 0) != 0:
        return False                                            # the row itself may be another
    m, p = bias.get(lim.quantity, 0), bias.get(lim.plus, 0) if lim.plus else 0
    if m is None or p is None:
        return False
    signs = {s for s in (m, -p) if s != 0}
    if not signs:
        return True
    if len(signs) > 1:
        return False
    d = signs.pop()        # measured less level: 1, at least its true value; -1, at most
    # "max" passes when measured - level <= 0: an overstated difference proves a pass, an understated one a fail; "min" the reverse
    return ((lim.bound == "max") == (d == 1)) == passed


class Tdecq(Objective):
    """TDECQ as an objective: the scoring rule of a reference receiver, on its captures (lower is better).

    Parameters
    ----------
    method : TdecqMethod
        The measurement's numbers (:class:`~linkelf.core.analysis.optical.tdecq.TdecqMethod`), of the family the solver
        takes.
    solver : Solver
        The reference equalizer: ``SOLVERS.make("reference_equalizer", name, **options)``. A solver that declares another input
        than a capture is refused, as is ``min_tdecq`` with the MMSE family and ``mmse_phase_scan`` with the histogram family.
    limits : sequence of Limit, optional
        The checks of :meth:`measure`.
    watts_per_unit : float, default 1
        The captures' unit in W (a photodetector of 1 A/W gives A that are W), for the OMA and power in dBm.
    hit_ratio : float, optional
        Read overshoot, undershoot and the power excursion at this hit ratio (1e-2: IEEE 802.3-2022 140.7.7; 1e-4: P802.3dj D3.3
        180.9.9, 180.9.10); None (the default) reads none of them.
    excursion_capture : {"tecq", "all"}, default "tecq"
        Where the power excursion is read: the capture the outer OMA is read on (the TECQ capture, as 140.7.8 says), or every
        capture, the worst. Overshoot and undershoot are read on every capture, the TDECQ ones and the TECQ one (140.7.7), the
        largest of each kept.

    Examples
    --------
    >>> from linkelf.core.signal.dsp.taps import MainTapRule
    >>> from linkelf.core.signal.sources.symbols import prbs13q
    >>> from linkelf.engines.base import SOLVERS, Observation
    >>> s = prbs13q()
    >>> c = T.capture(np.repeat(1e-3 * (0.25 + s / 3.0), 16), 16, s, offset=8)
    >>> m = T.TdecqMethod("histogram", 26.5625e9, 13.28125e9, 4.8e-4, MainTapRule(5, (0, 1, 2), 0.8), 0.01)
    >>> obj = Tdecq(m, SOLVERS.make("reference_equalizer", "given", taps=[0.0, 1.0, 0.0, 0.0, 0.0]),
    ...             limits=[Limit("tdecq_db", "max", 3.4)])
    >>> rep = obj.measure({"max": c})
    >>> abs(rep.tdecq_db) < 1e-3, rep.passed, round(rep.quantities["oma_outer_dbm"], 3)
    (True, True, 0.0)
    >>> abs(obj.value(Observation({}, "figure", values={"captures": {"max": c}}))) < 1e-3
    True
    """

    name = "tdecq"
    needs = frozenset(("captures",))
    stages = ()

    def __init__(self, method: T.TdecqMethod, solver, *, limits=(), watts_per_unit: float = 1.0, hit_ratio: float | None = None,
                 excursion_capture: str = "tecq"):
        takes = getattr(solver, "takes", None)
        if takes is not None and takes != "capture":
            raise ValueError(f"the reference equalizer acts on a capture; {getattr(solver, 'name', solver)!r} takes a {takes}")
        name = getattr(solver, "name", "")
        if name == "min_tdecq" and method.family != "histogram":
            raise ValueError("min_tdecq searches the histogram family's taps; this method is of the MMSE family: use mmse_phase_scan")
        if name == "mmse_phase_scan" and method.family != "mmse":
            raise ValueError("mmse_phase_scan solves the MMSE family's taps; this method is of the histogram family: use min_tdecq")
        if not watts_per_unit > 0:
            raise ValueError("watts_per_unit must be more than 0")
        if hit_ratio is not None and not 0.0 < float(hit_ratio) < 0.5:
            raise ValueError(f"the hit ratio is in (0, 0.5), not {hit_ratio!r}")
        if excursion_capture not in EXCURSION_CAPTURES:
            raise ValueError(f"excursion_capture is one of {EXCURSION_CAPTURES}, not {excursion_capture!r}")
        self.method, self.solver, self.limits = method, solver, tuple(limits)
        self.watts_per_unit = float(watts_per_unit)
        self.hit_ratio = None if hit_ratio is None else float(hit_ratio)
        self.excursion_capture = excursion_capture
        self.record = (ROLE, name, solver_options(solver) if name else ())

    def _solve(self, c):
        with _warnings.catch_warnings(record=True) as caught:
            _warnings.simplefilter("always", T.TdecqNotConvergedWarning)
            out = self.solver(c, self.method)
        said = tuple(str(w.message) for w in caught if issubclass(w.category, T.TdecqNotConvergedWarning))
        return out, said

    def measure(self, captures: Mapping[str, T.CapturedWaveform], *, power=None) -> TdecqReport:
        """TDECQ of each capture through the reference equalizer, the quantities, and the checks.

        Parameters
        ----------
        captures : mapping of str to CapturedWaveform
            One per test-fiber corner (any names), and :data:`TECQ` for the capture without the test fiber when TECQ is wanted.
        power : CapturedWaveform or str, optional
            What the outer OMA, the extinction ratio and the average power are read on (121.8.4, 121.8.6: the transmitter's
            output): a capture that is not scored, or the name of one of ``captures``. Default: :data:`TECQ` when it is there,
            else the first.

        Returns
        -------
        TdecqReport
        """
        if not captures:
            raise ValueError("give at least one capture")
        results, searches, said = {}, {}, []
        for name, c in captures.items():
            out, w = self._solve(c)
            results[name] = tdecq_result(out)
            if isinstance(out, T.TdecqSearch):
                searches[name] = out
            said += [f"{name}: {m}" for m in w]
        corners = [k for k in results if k != TECQ] or [TECQ]
        worst = max(corners, key=lambda k: results[k].tdecq_db)
        q = {k: np.nan for k in QUANTITIES}
        q["tdecq_db"] = results[worst].tdecq_db
        q["tdecq_less_ceq_db"] = max(results[k].tdecq_less_ceq_db for k in corners)
        q["ceq"] = results[worst].ceq
        if TECQ in results and corners != [TECQ]:
            q["tecq_db"] = results[TECQ].tdecq_db
            q["tdecq_minus_tecq_db"] = abs(q["tdecq_db"] - q["tecq_db"])
        at = None
        if power is None or isinstance(power, str):
            at = power or (TECQ if TECQ in captures else next(iter(captures)))
            if at not in captures:
                raise ValueError(f"no capture {at!r} to read the OMA on: the captures are {sorted(captures)}")
            power = captures[at]
        else:
            at = next((name for name, c in captures.items() if c is power), None)
        p3, p0 = T.outer_levels(power)
        k = self.watts_per_unit
        q["oma_outer_dbm"] = _dbm((p3 - p0) * k)
        q["extinction_ratio_db"] = float(10 * np.log10(p3 / p0)) if p0 > 0 and p3 > 0 else np.inf
        q["average_power_dbm"] = _dbm(float(np.mean(power.waveform)) * k)
        q["oma_minus_tdecq_dbm"] = q["oma_outer_dbm"] - q["tdecq_db"]
        q["oma_minus_tecq_dbm"] = q["oma_outer_dbm"] - q["tecq_db"]
        q["tdecq_or_tecq_db"] = max(q["tdecq_db"], q["tecq_db"]) if np.isfinite(q["tecq_db"]) else np.nan
        ex = self._excursions(captures, power, at)
        if ex:
            q["overshoot_pct"] = max(e.overshoot_pct for e in ex.values())
            q["undershoot_pct"] = max(e.undershoot_pct for e in ex.values())
            reads = ex.values() if self.excursion_capture == "all" else [ex[at if at is not None else _POWER]]
            q["power_excursion_dbm"] = _dbm(max(e.power_excursion for e in reads) * k)
        bias = _bias(searches, corners, worst)
        return TdecqReport(results, searches, q, worst, self.check(q, bias=bias), self.record, tuple(said), ex)

    def _excursions(self, captures, power, at) -> dict:
        """Each capture's excursions with no equalizer, the power capture among them (named :data:`_POWER` when it is not one of
        the captures); empty without a hit ratio."""
        if self.hit_ratio is None:
            return {}
        caps = dict(captures)
        if at is None:
            caps[_POWER] = power
        return {name: excursions(c, self.hit_ratio) for name, c in caps.items()}

    def check(self, quantities: Mapping[str, float], *, bias: Mapping[str, int | None] | None = None) -> tuple:
        """The checks of the limits on ``quantities``: one per row that applies, and one failing check per quantity a row reads
        and the report did not measure (a TECQ limit with no capture without the test fiber, say).

        Parameters
        ----------
        quantities : mapping of str to float
        bias : mapping of str to {1, -1, None}, optional
            For a quantity read off a search that did not converge: 1 when it can only be overstated (TDECQ: the best point
            found is at or above the least), -1 when only understated (OMA less TDECQ), None when either. A check whose
            outcome such a bias could reverse is not proven: with TDECQ overstated, a pass of "at most" stands and a fail
            does not; a row chosen by such a quantity (``when``) and a quantity of unknown bias prove nothing either way.
            Default: every quantity exact.

        Examples
        --------
        >>> from linkelf.core.signal.dsp.taps import MainTapRule
        >>> from linkelf.engines.base import SOLVERS
        >>> m = T.TdecqMethod("histogram", 26.5625e9, 13.28125e9, 4.8e-4, MainTapRule(5, (0, 1, 2), 0.8), 0.01)
        >>> obj = Tdecq(m, SOLVERS.make("reference_equalizer", "given", taps=[0.0, 1.0, 0.0, 0.0, 0.0]),
        ...             limits=[Limit("tdecq_db", "max", 3.4)])
        >>> [(c.passed, c.proven) for c in obj.check({"tdecq_db": 3.0}, bias={"tdecq_db": 1})]
        [(True, True)]
        >>> [(c.passed, c.proven) for c in obj.check({"tdecq_db": 3.6}, bias={"tdecq_db": 1})]
        [(False, False)]
        """
        bias = {} if bias is None else dict(bias)
        checks, missing = [], set()
        for lim in self.limits:
            reads = [lim.quantity] + ([lim.plus] if lim.plus else []) + ([lim.when[0]] if lim.when else [])
            absent = [x for x in reads if np.isnan(quantities.get(x, np.nan))]
            if absent:
                key = (lim.quantity, lim.bound, absent[0])
                if key not in missing:
                    missing.add(key)
                    checks.append(Check(lim.quantity, lim.bound, np.nan, float(quantities.get(lim.quantity, np.nan)), np.nan, False,
                                        f"{lim.source} (not measured: {absent[0]})"))
                continue
            if not lim.applies(quantities):
                continue
            level, measured = lim.level(quantities), float(quantities[lim.quantity])
            margin = level - measured if lim.bound == "max" else measured - level
            passed = bool(margin >= 0)
            checks.append(Check(lim.quantity, lim.bound, level, measured, float(margin), passed, lim.source,
                                _proven(lim, passed, bias)))
        return tuple(checks)

    def value(self, obs):
        """TDECQ in dB, the worst over the corners: from the report a run made (``values["tdecq"]``), or measured on its captures
        (``values["captures"]``); None for a run with neither."""
        rep = obs.values.get("tdecq")
        if isinstance(rep, TdecqReport):
            return rep.tdecq_db
        caps = obs.values.get("captures")
        if not caps:
            return None
        v = self.measure(caps).tdecq_db
        return v if np.isfinite(v) else None

    def better(self, a, b) -> bool:
        return a < b


