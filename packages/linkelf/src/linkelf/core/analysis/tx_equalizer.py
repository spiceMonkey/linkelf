"""The transmit equalizer's checks on measured coefficient states: initial conditions and presets, step size, coefficient range.

The electrical clauses judge the five-tap transmit equalizer c(-3) to c(1) by its normalized coefficients, the ones a test set
measures from the linear fit pulse against the pulse at preset 1 (802.3ck-2022 162.9.4.1.1, P802.3dj D3.3 179.9.4.2.1;
:func:`~linkelf.core.analysis.tx_characterization.tx_equalizer_coefficients`), not the device's register values. Every function
here takes such measured coefficients:

- **Initial conditions and presets** (:func:`initial_condition_check`): 802.3ck-2022 162.9.4.1.3 with Table 162-12 (OUT_OF_SYNC,
  and preset 1 to preset 5 by ic_req, each coefficient within +-0.0125 of its value), P802.3dj D3.3 179.9.4.2.3 with Table
  179-8 (INITIALIZE and PRESET 1 to PRESET 6, within +-0.025). Preset 1 is the reference of the normalized coefficients, so its
  row (and Table 162-12's OUT_OF_SYNC row, the same values) carries no tolerance: measured against itself it is exact, and
  nothing is judged unless the caller gives a tolerance for it (``reference_tolerance``, LinkElf's option, not the clauses').
- **Step size** (:func:`step_check`): 162.9.4.1.4 and 179.9.4.2.4: the change of the selected coefficient for an increment is from
  0.005 to 0.025, for a decrement from -0.025 to -0.005 (both ends included), and every other coefficient changes by less than
  0.005; the change is the value measured after the request (status updated) less the value measured before it (coef_req hold).
  A request answered "at limit" changes nothing and is not a step.
- **Coefficient range** (:func:`range_check`, :func:`coefficient_sum_check`): 162.9.4.1.5 and 179.9.4.2.5: five limit states,
  each with some coefficients set to zero and others driven to their minimum or maximum by enough requests, in which one
  coefficient must reach a bound (c(1) at most -0.2, c(0) at most 0.5, c(-1) at most -0.34, c(-2) at least 0.12, c(-3) at most
  -0.06); 179.9.4.2.5 also bounds the sum of the coefficients' magnitudes by 1.
- **A sequence of states** (:func:`judge_states`): the states measured before and after each request, each labelled with the
  request that led to it; the checks above where they apply.

**A measurement allowance** (LinkElf's option, not the clauses'): the step-size, coefficient-range and sum checks
take ``measurement_allowance``, default 0, the text as written. With an allowance a, a check passes when its margin is at least -a
(for the other coefficients' strict bound, when the largest change is below others_max + a); the margin is reported as measured,
unchanged, and the allowance beside it. A coefficient set exactly on a bound (Table 179-8's presets 4 and 5 sum to exactly 1, the
bound of 179.9.4.2.5) is measured through the linear fit within a few 1e-5 of it, so the strict check decides on the
measurement's noise. The initial conditions take no allowance: their tolerance is the table's (``reference_tolerance`` is the
separate option for the rows with none). A negative or non-finite allowance is refused.

What is not modelled: the request protocol of the training function (the coefficient update state diagram of Clause 136 or Annex
178B, ic_req, coef_sel, the status replies). A state carries its request and status as the caller gives them, and the
measurement only judges the coefficients measured in each state; a limit state is the one the caller labels with its range
condition (the device's extreme after enough requests).
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

__all__ = ["TAPS", "STEP_MIN", "STEP_MAX", "OTHERS_MAX", "InitialCondition", "RangeCondition", "EqualizerRules", "CoefficientState",
           "InitialConditionCheck", "StepCheck", "RangeCheck", "SumCheck", "EqualizerVerdict", "tap_labels",
           "initial_condition_check", "step_check", "range_check", "coefficient_sum_check", "judge_states"]

#: the five taps c(-3) to c(1) of Clauses 162, 163, 178 and 179 (Figure 162-3)
TAPS = (-3, 1)
#: the least and largest change of the selected coefficient for one request (162.9.4.1.4, 179.9.4.2.4)
STEP_MIN, STEP_MAX = 0.005, 0.025
#: every other coefficient changes by less than this (162.9.4.1.4, 179.9.4.2.4)
OTHERS_MAX = 0.005


def tap_labels(taps=TAPS) -> tuple:
    """The labels c(i) of the taps from ``taps[0]`` to ``taps[1]``.

    Examples
    --------
    >>> tap_labels()
    ('c(-3)', 'c(-2)', 'c(-1)', 'c(0)', 'c(1)')
    """
    lo, hi = (int(t) for t in taps)
    if lo > hi:
        raise ValueError(f"taps are (first, last) with first <= last, not {taps}")
    return tuple(f"c({i})" for i in range(lo, hi + 1))


def _coefs(c, taps, what="coefficients"):
    v = np.asarray(c, dtype=float).ravel()
    n = len(tap_labels(taps))
    if v.size != n or not np.all(np.isfinite(v)):
        raise ValueError(f"the {what} are {n} finite numbers, c({taps[0]}) to c({taps[1]}); not {np.asarray(c).ravel().tolist()}")
    return v


def _index(tap, taps):
    t, lo, hi = int(tap), int(taps[0]), int(taps[1])
    if not lo <= t <= hi:
        raise ValueError(f"no tap c({tap}): the equalizer has c({lo}) to c({hi})")
    return t - lo


def _allowance(a) -> float:
    """The measurement allowance: a finite number at least 0."""
    try:
        x = float(a)
    except (TypeError, ValueError):
        raise ValueError(f"a measurement allowance is a finite number at least 0, not {a!r}") from None
    if not (np.isfinite(x) and x >= 0):
        raise ValueError(f"a measurement allowance is a finite number at least 0, not {a!r}")
    return x


class InitialCondition(NamedTuple):
    """One row of Table 162-12 or Table 179-8: ``name`` (e.g. "preset 2", "OUT_OF_SYNC", "INITIALIZE"), ``nominal`` c(-3) to
    c(1), and ``tolerance``, the +- each coefficient may differ by (None: no tolerance, the reference of the normalized
    coefficients)."""

    name: str
    nominal: tuple
    tolerance: float | None


class RangeCondition(NamedTuple):
    """One limit state of 162.9.4.1.5 or 179.9.4.2.5: with the taps ``zero`` set to zero, those ``at_minimum`` and
    ``at_maximum`` driven to their extremes, c(``target``) is at most (``bound`` "max") or at least ("min") ``value``.
    ``label`` names it (default: the target's c(i))."""

    target: int
    bound: str
    value: float
    zero: tuple = ()
    at_minimum: tuple = ()
    at_maximum: tuple = ()
    label: str = ""

    @property
    def name(self) -> str:
        return self.label or f"c({self.target})"


class EqualizerRules(NamedTuple):
    """A clause's numbers for the checks: ``taps`` (first, last); ``initial_conditions`` (InitialCondition rows); ``step_min``,
    ``step_max``, ``others_max``; ``ranges`` (RangeCondition rows); ``sum_max``, the bound on sum |c(i)| (None: none)."""

    taps: tuple = TAPS
    initial_conditions: tuple = ()
    step_min: float = STEP_MIN
    step_max: float = STEP_MAX
    others_max: float = OTHERS_MAX
    ranges: tuple = ()
    sum_max: float | None = None


class CoefficientState(NamedTuple):
    """The normalized coefficients measured in one state and what led to it.

    ``coefficients``: c(-3) to c(1) as measured; ``request``: an initial condition's name (a row of the rules), ``"increment"``,
    ``"decrement"``, ``"hold"`` or any other label; ``tap``: the selected coefficient (coef_sel) of an increment or decrement;
    ``status``: the device's reply, ``"updated"`` or ``"at_limit"`` (a request at the limit is no step); ``condition``: the
    range condition this state is the limit state of (its name, e.g. ``"c(1)"``), or None; ``label``.
    """

    coefficients: np.ndarray
    request: str = "hold"
    tap: int | None = None
    status: str = "updated"
    condition: str | None = None
    label: str = ""


class InitialConditionCheck(NamedTuple):
    """An initial condition judged: ``name``, ``measured``, ``nominal``, ``deviation`` (measured less nominal), ``tolerance``,
    ``margin`` (tolerance less the largest |deviation|; None without a tolerance) and ``passed`` (None without a tolerance)."""

    name: str
    measured: np.ndarray
    nominal: np.ndarray
    deviation: np.ndarray
    tolerance: float | None
    margin: float | None
    passed: bool | None


class StepCheck(NamedTuple):
    """One request's step judged: ``tap`` and ``direction``; ``change``, the selected coefficient's change; ``bounds`` (low,
    high) it must lie in; ``others``, every coefficient's change with the selected one's set to 0; ``others_max``;
    ``margin``, the smaller of the selected change's distance inside its bounds and others_max less the largest other change
    (as measured, whatever the allowance); ``passed_selected``, ``passed_others``, ``passed``; ``label``; ``allowance``, the
    measurement allowance it was judged with (0: the text as written)."""

    tap: int
    direction: str
    change: float
    bounds: tuple
    others: np.ndarray
    others_max: float
    margin: float
    passed_selected: bool
    passed_others: bool
    passed: bool
    label: str = ""
    allowance: float = 0.0


class RangeCheck(NamedTuple):
    """A limit state judged: ``condition``; ``measured``, c(target) in that state; ``margin`` (positive inside the bound, as
    measured); ``passed``; ``zero_values``, the measured values of the taps the condition sets to zero (reported, not judged);
    ``label``; ``allowance``, the measurement allowance it was judged with (0: the text as written)."""

    condition: RangeCondition
    measured: float
    margin: float
    passed: bool
    zero_values: dict
    label: str = ""
    allowance: float = 0.0


class SumCheck(NamedTuple):
    """sum |c(i)| of a state against its bound (179.9.4.2.5): ``total``, ``limit``, ``margin`` (as measured), ``passed``,
    ``label``; ``allowance``, the measurement allowance it was judged with (0: the text as written)."""

    total: float
    limit: float
    margin: float
    passed: bool
    label: str = ""
    allowance: float = 0.0


class EqualizerVerdict(NamedTuple):
    """What :func:`judge_states` finds: ``initial_conditions``, ``steps``, ``ranges``, ``sums`` (the checks, in the order of the
    states); ``missing``: the rules' initial conditions and range conditions no state shows; ``passed``: every judged check
    passes (None with none judged)."""

    initial_conditions: tuple
    steps: tuple
    ranges: tuple
    sums: tuple
    missing: tuple

    @property
    def passed(self) -> bool | None:
        flags = [c.passed for c in self.initial_conditions if c.passed is not None]
        flags += [c.passed for group in (self.steps, self.ranges, self.sums) for c in group]
        return None if not flags else all(flags)


def initial_condition_check(measured, condition: InitialCondition, *, taps=TAPS, reference_tolerance=None) -> InitialConditionCheck:
    """An initial condition's measured coefficients against its row (162.9.4.1.3, Table 162-12; 179.9.4.2.3, Table 179-8).

    Every coefficient within +-``tolerance`` of its value, both ends included. A row with no tolerance (preset 1, and Table
    162-12's OUT_OF_SYNC with the same values) is the reference of the normalized coefficients: reported, and judged only with
    ``reference_tolerance`` (LinkElf's option; the clauses give none).

    Parameters
    ----------
    measured : array_like
        c(-3) to c(1) as measured (:func:`~linkelf.core.analysis.tx_characterization.tx_equalizer_coefficients`).
    condition : InitialCondition
    taps : (int, int), default (-3, 1)
    reference_tolerance : float, optional

    Examples
    --------
    >>> row = InitialCondition("preset 3", (0, 0, -0.075, 0.75, 0), 0.0125)
    >>> c = initial_condition_check([0.002, -0.004, -0.08, 0.761, 0.0], row)
    >>> c.passed, round(c.margin, 6)
    (True, 0.0015)
    >>> initial_condition_check([0, 0, -0.06, 0.75, 0], row).passed                 # 0.015 off
    False
    """
    m = _coefs(measured, taps, "measured coefficients")
    nom = _coefs(condition.nominal, taps, f"{condition.name}'s values")
    dev = m - nom
    tol = condition.tolerance if condition.tolerance is not None else reference_tolerance
    if tol is None:
        return InitialConditionCheck(condition.name, m, nom, dev, None, None, None)
    tol = float(tol)
    if not tol >= 0:
        raise ValueError(f"a tolerance is at least 0, not {tol}")
    margin = float(tol - np.max(np.abs(dev)))
    return InitialConditionCheck(condition.name, m, nom, dev, tol, margin, bool(margin >= -1e-12))


def step_check(before, after, tap, direction, *, taps=TAPS, step_min=STEP_MIN, step_max=STEP_MAX, others_max=OTHERS_MAX,
               label="", measurement_allowance=0.0) -> StepCheck:
    """One increment or decrement request judged on the coefficients measured before and after it (162.9.4.1.4, 179.9.4.2.4).

    The selected coefficient's change, after less before, lies in [``step_min``, ``step_max``] for an increment and in
    [-``step_max``, -``step_min``] for a decrement; every other coefficient's |change| is below ``others_max``.

    Parameters
    ----------
    before, after : array_like
        c(-3) to c(1) measured before the request (coef_req hold) and after it (status updated).
    tap : int
        coef_sel.
    direction : {"increment", "decrement"}
    taps, step_min, step_max, others_max, label
        The clause's numbers (0.005, 0.025, 0.005).
    measurement_allowance : float, default 0
        LinkElf's option, not the clauses' (0: the text as written): the selected change passes when its distance
        inside its bounds is at least -``measurement_allowance``, the others when the largest change is below
        ``others_max + measurement_allowance``. The margin stays as measured.

    Raises
    ------
    ValueError
        Coefficients that are not five finite numbers; a direction other than increment or decrement; bounds out of order; a tap
        the equalizer does not have; a negative or non-finite allowance.

    Examples
    --------
    >>> s = step_check([0, 0, -0.1, 0.8, 0], [0, 0, -0.1, 0.8, -0.0125], 1, "decrement")
    >>> s.passed, s.change, round(s.margin, 6)
    (True, -0.0125, 0.005)
    >>> step_check([0, 0, 0, 1, 0], [0, 0, 0, 1, 0.004], 1, "increment").passed     # below 0.005
    False
    >>> s = step_check([0, 0, 0, 1, 0], [0, 0, 0, 1, 0.004], 1, "increment", measurement_allowance=0.002)
    >>> s.passed, round(s.margin, 6), s.allowance                                    # the margin as measured
    (True, -0.001, 0.002)
    """
    b = _coefs(before, taps, "coefficients before the request")
    a = _coefs(after, taps, "coefficients after the request")
    if direction not in ("increment", "decrement"):
        raise ValueError(f"a step is an 'increment' or a 'decrement', not {direction!r}")
    allow = _allowance(measurement_allowance)
    lo_s, hi_s, oth = float(step_min), float(step_max), float(others_max)
    if not 0 <= lo_s <= hi_s or not oth > 0:
        raise ValueError(f"the step bounds are 0 <= step_min <= step_max and others_max > 0; not {lo_s}, {hi_s}, {oth}")
    i = _index(tap, taps)
    d = a - b
    change = float(d[i])
    lo, hi = (lo_s, hi_s) if direction == "increment" else (-hi_s, -lo_s)
    others = d.copy()
    others[i] = 0.0
    worst = float(np.max(np.abs(others)))
    in_sel = min(change - lo, hi - change)
    ok_sel = bool(in_sel >= -1e-12 - allow)
    ok_oth = bool(worst < oth + allow)
    return StepCheck(int(tap), direction, change, (lo, hi), others, oth, float(min(in_sel, oth - worst)), ok_sel, ok_oth,
                     ok_sel and ok_oth, label, allow)


def range_check(measured, condition: RangeCondition, *, taps=TAPS, label="", measurement_allowance=0.0) -> RangeCheck:
    """A limit state's measured coefficients against its range condition (162.9.4.1.5, 179.9.4.2.5).

    c(target) at most (``bound`` "max") or at least ("min") the condition's value, both inclusive. The taps the condition sets to
    zero are reported as measured; whether the state is the device's extreme (enough requests sent) is the caller's to say.
    ``measurement_allowance`` (LinkElf's option, not the clauses'; default 0, the text as written): the check
    passes when its margin is at least -``measurement_allowance``; the margin stays as measured. A negative or non-finite
    allowance is refused.

    Examples
    --------
    >>> c1 = RangeCondition(1, "max", -0.2, zero=(-3, -2, -1), at_minimum=(0, 1))
    >>> r = range_check([0, 0, 0, 0.55, -0.25], c1)
    >>> r.passed, round(r.margin, 6), r.zero_values
    (True, 0.05, {'c(-3)': 0.0, 'c(-2)': 0.0, 'c(-1)': 0.0})
    >>> range_check([0, 0, 0, 0.6, -0.15], c1).passed                              # the range stops short of -0.2
    False
    >>> range_check([0, 0, 0, 0.6, -0.19995], c1, measurement_allowance=1e-4).passed  # 5e-5 short, within 1e-4
    True
    """
    allow = _allowance(measurement_allowance)
    m = _coefs(measured, taps, "measured coefficients")
    if condition.bound not in ("max", "min"):
        raise ValueError(f"a range condition's bound is 'max' or 'min', not {condition.bound!r}")
    for t in (condition.target, *condition.zero, *condition.at_minimum, *condition.at_maximum):
        _index(t, taps)
    x = float(m[_index(condition.target, taps)])
    margin = (float(condition.value) - x) if condition.bound == "max" else (x - float(condition.value))
    zeros = {f"c({t})": float(m[_index(t, taps)]) for t in condition.zero}
    return RangeCheck(condition, x, float(margin), bool(margin >= -1e-12 - allow), zeros, label, allow)


def coefficient_sum_check(measured, limit=1.0, *, label="", measurement_allowance=0.0) -> SumCheck:
    """sum |c(i)| of a state against its bound (P802.3dj D3.3 179.9.4.2.5: at most 1).

    ``measurement_allowance`` (LinkElf's option, not the clauses'; default 0, the text as written): the check passes
    when its margin is at least -``measurement_allowance``; the margin stays as measured. A negative or non-finite allowance is
    refused.

    Examples
    --------
    >>> s = coefficient_sum_check([-0.025, 0.075, -0.25, 0.65, 0.0])
    >>> s.passed, round(s.total, 6), round(s.margin, 6)
    (True, 1.0, 0.0)
    >>> coefficient_sum_check([-0.025, 0.075, -0.25, 0.65005, 0.0]).passed           # Table 179-8's preset 5, measured 5e-5 over
    False
    >>> s = coefficient_sum_check([-0.025, 0.075, -0.25, 0.65005, 0.0], measurement_allowance=1e-4)
    >>> s.passed, round(s.margin, 9), s.allowance
    (True, -5e-05, 0.0001)
    """
    allow = _allowance(measurement_allowance)
    v = np.asarray(measured, dtype=float).ravel()
    if v.size == 0 or not np.all(np.isfinite(v)):
        raise ValueError("the measured coefficients are finite numbers")
    total = float(np.sum(np.abs(v)))
    margin = float(limit) - total
    return SumCheck(total, float(limit), margin, bool(margin >= -1e-12 - allow), label, allow)


def judge_states(states, rules: EqualizerRules, *, reference_tolerance=None, measurement_allowance=0.0) -> EqualizerVerdict:
    """Every check that applies to a sequence of measured states.

    For each state, in order: a state whose request names one of the rules' initial conditions is checked against it
    (:func:`initial_condition_check`); an ``"increment"`` or ``"decrement"`` with status ``"updated"`` is a step from the state
    before it (:func:`step_check`; the first state cannot be one); a state with a ``condition`` is that range condition's limit
    state (:func:`range_check`); with ``rules.sum_max``, every state's sum |c(i)| (:func:`coefficient_sum_check`).

    Parameters
    ----------
    states : sequence of CoefficientState
    rules : EqualizerRules
    reference_tolerance : float, optional
        As :func:`initial_condition_check`.
    measurement_allowance : float, default 0
        Given to the step, range and sum checks (LinkElf's option, not the clauses'; 0: the text as written),
        never to the initial conditions, whose tolerance is the table's.

    Returns
    -------
    EqualizerVerdict

    Raises
    ------
    ValueError
        No states; an increment or decrement without its tap, or as the first state; a status other than ``"updated"`` or
        ``"at_limit"``; a condition the rules do not have; a negative or non-finite allowance.

    Examples
    --------
    >>> rules = EqualizerRules(initial_conditions=(InitialCondition("preset 1", (0, 0, 0, 1, 0), None),),
    ...                        ranges=(RangeCondition(0, "max", 0.5, zero=(-3, -2, -1, 1), at_minimum=(0,)),))
    >>> s = [CoefficientState(np.array([0, 0, 0, 1.0, 0]), "preset 1"),
    ...      CoefficientState(np.array([0, 0, 0, 0.98, 0]), "decrement", tap=0),
    ...      CoefficientState(np.array([0, 0, 0, 0.45, 0]), "decrement", tap=0, status="at_limit", condition="c(0)")]
    >>> v = judge_states(s, rules)
    >>> v.passed, [round(c.change, 6) for c in v.steps], [c.measured for c in v.ranges], v.missing
    (True, [-0.02], [0.45], ())
    """
    seq = list(states)
    if not seq:
        raise ValueError("give at least one state")
    allow = _allowance(measurement_allowance)
    taps = tuple(int(t) for t in rules.taps)
    ic = {c.name.lower(): c for c in rules.initial_conditions}
    rc = {c.name.lower(): c for c in rules.ranges}
    inits, steps, ranges, sums = [], [], [], []
    seen_ic, seen_rc = set(), set()
    for n, s in enumerate(seq):
        if s.status not in ("updated", "at_limit"):
            raise ValueError(f"state {n}: a status is 'updated' or 'at_limit', not {s.status!r}")
        label = s.label or f"state {n}"
        req = str(s.request).lower()
        if req in ic:
            inits.append(initial_condition_check(s.coefficients, ic[req], taps=taps, reference_tolerance=reference_tolerance))
            seen_ic.add(req)
        elif req in ("increment", "decrement"):
            if s.tap is None:
                raise ValueError(f"state {n}: an {req} names its tap (coef_sel)")
            if n == 0:
                raise ValueError("the first state has no state before it: an increment or decrement cannot be first")
            if s.status == "updated":
                steps.append(step_check(seq[n - 1].coefficients, s.coefficients, s.tap, req, taps=taps, step_min=rules.step_min,
                                        step_max=rules.step_max, others_max=rules.others_max, label=label,
                                        measurement_allowance=allow))
        if s.condition is not None:
            key = str(s.condition).lower()
            if key not in rc:
                raise ValueError(f"state {n}: no range condition {s.condition!r}; the rules have {sorted(c.name for c in rules.ranges)}")
            ranges.append(range_check(s.coefficients, rc[key], taps=taps, label=label, measurement_allowance=allow))
            seen_rc.add(key)
        if rules.sum_max is not None:
            sums.append(coefficient_sum_check(s.coefficients, rules.sum_max, label=label, measurement_allowance=allow))
    missing = tuple(c.name for c in rules.initial_conditions if c.name.lower() not in seen_ic)
    missing += tuple(c.name for c in rules.ranges if c.name.lower() not in seen_rc)
    return EqualizerVerdict(tuple(inits), tuple(steps), tuple(ranges), tuple(sums), missing)
