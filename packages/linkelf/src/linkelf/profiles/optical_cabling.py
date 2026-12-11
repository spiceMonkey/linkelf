"""Optical cabling profiles: the fiber optic cabling (channel) of IEEE 802.3's single-mode PAM4 PMDs and their illustrative link power
budgets, as data.

One profile per transmit-table column (``profiles/data/optical_cabling.json``), named as the TDECQ profile of the same column
(:mod:`linkelf.profiles.tdecq`), so a TDECQ profile reaches its cabling by name (:func:`optical_cabling_profile` takes either):

=================================== ======== ============ ============ ================================= ===========================
name                                coverage distance     loss (max)   reflectances                      budget (dB)
=================================== ======== ============ ============ ================================= ===========================
``802.3-2022-121-200GBASE-DR4``     full     500 m        3 dB         Table 121-15, each at most        6.3
``802.3-2022-122-200GBASE-FR4``     full     2 km         4 dB         Table 122-19, each at most        7.4 or 7.5 by ER
``802.3-2022-122-400GBASE-FR8``     full     2 km         4 dB         Table 122-19, each at most        7.2 or 7.3 by ER
``802.3-2022-122-200GBASE-LR4``     full     10 km        6.3 dB       Table 122-19, each at most        10 or 10.1 by ER
``802.3-2022-122-400GBASE-LR8``     full     10 km        6.3 dB       Table 122-19, each at most        9.9 or 10 by ER
``802.3-2022-122-200GBASE-ER4``     full     30 or 40 km  18 dB        Table 122-19, each at most        21.7
``802.3-2022-122-400GBASE-ER8``     full     30 or 40 km  18 dB        Table 122-19, each at most        21.9
``802.3-2022-124-400GBASE-DR4``     budget   500 m        (not held)   (not held)                        6.5
``802.3-2022-140-100GBASE-DR``      budget   500 m        (not held)   (not held)                        6.5 or 6.8 by ER
``802.3-2022-140-100GBASE-FR1``     budget   2 km         (not held)   (not held)                        7.8
``802.3-2022-140-100GBASE-LR1``     budget   10 km        (not held)   (not held)                        10.6
``802.3-2022-151-400GBASE-FR4``     budget   2 km         (not held)   (not held)                        7.8
``802.3-2022-151-400GBASE-LR4-6``   budget   6 km         (not held)   (not held)                        10.5
``P802.3dj-D3.3-180-DR1``           full     500 m        Table 180-12 loss by counts                    6.7
``P802.3dj-D3.3-180-DR2-DR4-DR8``   full     500 m        Table 180-12 loss by counts                    6.7
``P802.3dj-D3.3-181-FR4-500``       full     500 m        Table 181-10 loss by counts                    7.5
``P802.3dj-D3.3-182-DR1-2``         full     2 km         Table 182-12 loss by counts                    7.7
``P802.3dj-D3.3-182-DR2-DR4-DR8-2`` full     2 km         Table 182-12 loss by counts                    7.7
``P802.3dj-D3.3-183-FR4``           full     2 km         Table 183-11 loss by counts                    7.9
``P802.3dj-D3.3-183-LR4``           full     10 km        Table 183-12 loss by counts                    11.3
=================================== ======== ============ ============ ================================= ===========================

``coverage`` is ``"full"`` where LinkElf covers the clause's cabling sections (IEEE Std 802.3-2022 121.10 and 121.11, 122.10 and
122.11; P802.3dj D3.3 180.8 to 183.8), and ``"budget"`` where it covers only the operating range and the illustrative budget
(Clauses 124, 140 and 151: each profile's ``missing`` lists the subclauses it does not cover). P802.3dj D3.3 is an unapproved
draft: its profiles have status ``"draft"``.

A profile's parameters (:class:`~linkelf.profiles.base.Parameter`) carry their value, unit and source:

- ``operating_range_m``: the PMD's required operating range (Tables 121-5, 122-8, 124-5, 140-5, 151-6, 180-6, 181-4, 182-6, 183-5);
- ``cabling``: the fiber optic cabling (channel) table, one column, or two for the 40 km PMDs of Clause 122 (30 km, and 40 km for
  engineered links): the operating distance, the channel insertion loss's maximum (None where the reflectance table sets it, in the
  drafts) and minimum, the positive dispersion's maximum and the negative dispersion's minimum over the column's wavelength range,
  DGD_max and the optical return loss's minimum (:func:`cabling_columns`, :class:`CablingColumn`); ``dispersion_basis`` says how
  the clause set the dispersion limits: ``"worst_case"`` (the 2022 clauses, whose limits are close to the cable table's worst case
  at the column's distance) or ``"statistical"`` (the drafts, by the statistical link design method of ITU-T G.652 Appendix I);
- ``fiber``: the optical fiber and cable table, the fiber types the clause names and how (``"satisfy"``: cables of these types meet
  the requirements; ``"recommended"``: the drafts recommend them, and any cable meeting the table is allowed), the cabled
  attenuation's maximum, the zero-dispersion wavelength's range and the dispersion slope's maximum (:func:`fiber_spec`);
- ``connections``: the connection and splice allocation of x.11.2.1 or x.8.2 (:func:`connection_allocation`);
- ``reflectance``: the discrete reflectances' rule (:func:`reflectance_rule`, :class:`ReflectanceRule`): ``"max_per_count"``, the
  largest value of each discrete reflectance by the number above -55 dB, the lower of two values for a number between two of the
  table's (IEEE Std 802.3-2022 Tables 121-15 and 122-19), or ``"insertion_loss_by_counts"``, the largest channel insertion loss by
  the numbers of discrete reflectances above -55 dB and at most -45 dB and above -45 dB and at most -35 dB (P802.3dj D3.3 Tables
  180-12, 181-10, 182-12, 183-11, 183-12);
- ``budget``: the illustrative link power budget (:func:`illustrative_budget`, :class:`BudgetColumn`), informative: the clauses
  mark it illustrative and its penalties as budget figures, not requirements, never tested;
- ``group_index``, ``reflection_phase_rad``, ``reflection_point``: LinkElf's choices where the clauses leave a step open, each
  saying so;
- ``coverage``, ``missing``, ``notes``, ``tdecq_profile``, ``document``, ``clause``, ``pmds``, ``status``, ``standard``.

:mod:`linkelf.system.optical_channel` checks a channel description against a profile, builds it from optical blocks and computes a
link's power budget.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from importlib import resources
import json

from linkelf.profiles.base import Parameter, Profile, ProfileConflict

__all__ = ["COVERAGE", "REFLECTANCE_FORMS", "DISPERSION_BASES", "OpticalCablingEntry", "CablingColumn", "FiberSpec", "ConnectionAllocation",
           "ReflectanceRule", "BudgetValue", "BudgetColumn", "optical_cabling_catalog", "optical_cabling_profile", "cabling_columns",
           "cabling_column", "fiber_spec", "connection_allocation", "reflectance_rule", "illustrative_budget", "budget_sums"]

#: how much of a clause's cabling text LinkElf covers: everything, or the operating range and the illustrative budget only
COVERAGE = ("full", "budget")
#: the forms of the discrete reflectances' rule
REFLECTANCE_FORMS = ("max_per_count", "insertion_loss_by_counts")
#: how a clause set its dispersion limits
DISPERSION_BASES = ("worst_case", "statistical")


@dataclass(frozen=True)
class OpticalCablingEntry:
    """One profile of the catalog."""

    name: str
    title: str
    document: str
    clause: str
    pmds: tuple[str, ...]
    status: str            #: "published" or "draft"
    coverage: str          #: one of COVERAGE


@dataclass(frozen=True)
class CablingColumn:
    """One column of a clause's fiber optic cabling (channel) table (:func:`cabling_columns`).

    Attributes
    ----------
    profile, label : str
    operating_distance_max_m : float
    insertion_loss_max_db : float or None
        None: the reflectance table sets it (:meth:`ReflectanceRule.max_insertion_loss_db`).
    insertion_loss_min_db : float
    dispersion_max_ps_per_nm, dispersion_min_ps_per_nm : float
        The positive dispersion's maximum and the negative dispersion's minimum over ``wavelength_range_nm``.
    dgd_max_ps : float
    orl_min_db : float
    wavelength_range_nm : (float, float)
        Both ends included.
    engineered : bool
        The column of an engineered link (Clause 122's 40 km).
    dispersion_basis : str
        One of :data:`DISPERSION_BASES`.
    notes : tuple of str
    source : str
    status : str
    """

    profile: str
    label: str
    operating_distance_max_m: float
    insertion_loss_max_db: float | None
    insertion_loss_min_db: float
    dispersion_max_ps_per_nm: float
    dispersion_min_ps_per_nm: float
    dgd_max_ps: float
    orl_min_db: float
    wavelength_range_nm: tuple
    engineered: bool
    dispersion_basis: str
    notes: tuple
    source: str
    status: str


@dataclass(frozen=True)
class FiberSpec:
    """A clause's optical fiber and cable table (:func:`fiber_spec`).

    ``types`` the fiber types the clause names, in ``types_reference``'s naming; ``types_rule`` ``"satisfy"`` (cables of those types
    meet the requirements) or ``"recommended"``; ``attenuation_max_db_per_km`` the cabled fiber's largest attenuation (for Clause 122
    the larger of the table's two, ``attenuation_notes`` giving both); ``zero_dispersion_wavelength_nm`` the range of lambda_0, both
    ends included; ``dispersion_slope_max_ps_per_nm2_km`` S_0's maximum."""

    types: tuple
    types_reference: str
    types_rule: str
    nominal_wavelength_nm: float
    attenuation_max_db_per_km: float
    attenuation_notes: tuple
    zero_dispersion_wavelength_nm: tuple
    dispersion_slope_max_ps_per_nm2_km: float
    source: str


@dataclass(frozen=True)
class ConnectionAllocation:
    """A clause's connection and splice allocation (:func:`connection_allocation`): ``allocation_db`` the total for connections and
    splices (the 2022 clauses), or ``fiber_allocation_db`` the fiber cable's share of the maximum channel insertion loss, the rest
    for connections and splices (the drafts); ``example`` the clause's example. Not a requirement: the clauses allow other
    connections while the channel table is met."""

    allocation_db: float | None
    fiber_allocation_db: float | None
    example: str | None
    source: str


@dataclass(frozen=True)
class ReflectanceRule:
    """A clause's rule for the discrete reflectances in the channel (:func:`reflectance_rule`).

    Attributes
    ----------
    form : str
        One of :data:`REFLECTANCE_FORMS`.
    threshold_db : float
        Reflectances at or below it are not counted (-55 dB).
    rows : tuple
        ``"max_per_count"``: ``((count, max_db), ...)`` by increasing count. ``"insertion_loss_by_counts"``: ``((low, high,
        (il_max_db, ...)), ...)``, a row for the counts ``low`` to ``high`` (both included) of the second bin, its entries by the
        count of the first bin (``columns``), None where the combination gives no supported maximum.
    bins_db : tuple of (float, float)
        ``"insertion_loss_by_counts"``: each bin above its first number and at most its second.
    columns : tuple of int
    source : str
    """

    form: str
    threshold_db: float
    rows: tuple
    bins_db: tuple = ()
    columns: tuple = ()
    source: str = ""

    def counts(self, reflectances_db) -> tuple[int, ...]:
        """The counts the rule reads: ``(n,)``, the reflectances above the threshold, for ``"max_per_count"``; ``(n_first,
        n_second, n_above)`` for ``"insertion_loss_by_counts"``, ``n_above`` those above the last bin (none in the table).

        Examples
        --------
        >>> reflectance_rule("P802.3dj-D3.3-180-DR1").counts([-60.0, -50.0, -45.0, -40.0, -30.0])
        (2, 1, 1)
        """
        r = [float(x) for x in reflectances_db]
        if self.form == "max_per_count":
            return (sum(x > self.threshold_db for x in r),)
        (lo1, hi1), (lo2, hi2) = self.bins_db
        return (sum(lo1 < x <= hi1 for x in r), sum(lo2 < x <= hi2 for x in r), sum(x > hi2 for x in r))

    def max_reflectance_db(self, count: int) -> float | None:
        """``"max_per_count"``: the largest value of each discrete reflectance for ``count`` reflectances above the threshold; for a
        count between two of the table's, the lower of their two values. None for a count above the table's last, which the table
        gives no value for.

        Examples
        --------
        >>> rule = reflectance_rule("802.3-2022-121-200GBASE-DR4")
        >>> [rule.max_reflectance_db(n) for n in (1, 2, 3, 4, 5, 10, 11)]
        [-37.0, -42.0, -45.0, -45.0, -47.0, -49.0, None]
        """
        if self.form != "max_per_count":
            raise ProfileConflict(f"a rule of the form {self.form!r} sets the channel's insertion loss, not each reflectance")
        n = int(count)
        if n < 1:
            raise ValueError("the table starts at one reflectance above the threshold")
        for k, (c, v) in enumerate(self.rows):
            if n == c:
                return float(v)
            if n < c:
                return float(min(v, self.rows[k - 1][1])) if k else float(v)
        return None

    def max_insertion_loss_db(self, n_first: int, n_second: int, n_above: int = 0) -> float | None:
        """``"insertion_loss_by_counts"``: the largest channel insertion loss for ``n_first`` reflectances in the first bin and
        ``n_second`` in the second; None where the table gives no supported maximum (an empty cell, a count beyond the table, or any
        reflectance above the last bin).

        Examples
        --------
        >>> rule = reflectance_rule("P802.3dj-D3.3-180-DR1")
        >>> rule.max_insertion_loss_db(0, 0), rule.max_insertion_loss_db(6, 0), rule.max_insertion_loss_db(8, 4), rule.max_insertion_loss_db(9, 0)
        (3.0, 2.9, None, None)
        """
        if self.form != "insertion_loss_by_counts":
            raise ProfileConflict(f"a rule of the form {self.form!r} sets each reflectance, not the channel's insertion loss")
        n1, n2 = int(n_first), int(n_second)
        if n_above or n1 not in self.columns:
            return None
        for lo, hi, row in self.rows:
            if lo <= n2 <= hi:
                v = row[self.columns.index(n1)]
                return None if v is None else float(v)
        return None


@dataclass(frozen=True)
class BudgetValue:
    """A budget row's value and the extinction ratios it holds for: from ``er_low_db`` (included) to ``er_high_db`` (excluded),
    None for open."""

    value: float
    er_low_db: float | None = None
    er_high_db: float | None = None

    def holds(self, extinction_ratio_db: float | None) -> bool:
        """Whether the row holds at this extinction ratio (a row with no condition holds at any, None included)."""
        if self.er_low_db is None and self.er_high_db is None:
            return True
        if extinction_ratio_db is None:
            return False
        x = float(extinction_ratio_db)
        return (self.er_low_db is None or x >= self.er_low_db) and (self.er_high_db is None or x < self.er_high_db)


@dataclass(frozen=True)
class BudgetColumn:
    """One column of a clause's illustrative link power budget (:func:`illustrative_budget`). Informative: the clauses mark it
    illustrative and its penalties as figures for budget calculations, not requirements, never tested.

    Attributes
    ----------
    profile, label : str
    power_budget_db : tuple of BudgetValue
        By extinction ratio where the table splits it.
    operating_distance_m : float
    channel_insertion_loss_db : float or None
        None where the table refers to a table LinkElf does not cover (100GBASE-DR).
    max_discrete_reflectance : float or str
        A value in dB, or the table's reference to its subclause.
    max_discrete_reflectance_count : int or None
        The number of reflectances above -55 dB the value is for, where the table says.
    penalties_db : tuple of BudgetValue or None
        None where the table gives it as the power budget less a loss LinkElf does not cover (100GBASE-DR).
    additional_insertion_loss_db : float or None
        None where the table has no such row (Clause 183).
    loss_basis : mapping or None
        The footnote's basis of the channel insertion loss: ``attenuation_db_per_km``, ``at_nm``, ``allocation_from``.
    penalty_parts_db : mapping or None
        The MPI and DGD allocations the drafts' footnote says the penalty allocation holds.
    reduced_loss_rule : mapping or None
        The drafts' rule for a channel of less insertion loss: the penalty allocation is the power budget less the loss.
    informative : bool
    source, status : str
    """

    profile: str
    label: str
    power_budget_db: tuple
    operating_distance_m: float
    channel_insertion_loss_db: float | None
    max_discrete_reflectance: object
    max_discrete_reflectance_count: int | None
    penalties_db: tuple | None
    additional_insertion_loss_db: float | None
    loss_basis: object
    penalty_parts_db: object
    reduced_loss_rule: object
    informative: bool
    source: str
    status: str

    def power_budget(self, extinction_ratio_db: float | None = None) -> float:
        """The power budget at an extinction ratio (needed where the table splits it).

        Raises
        ------
        ValueError
            No row holds (no extinction ratio given where one is needed, or one the table leaves empty).
        """
        return _pick(self.power_budget_db, extinction_ratio_db, f"{self.profile} ({self.label}): the power budget")

    def penalties(self, extinction_ratio_db: float | None = None) -> float:
        """The allocation for penalties at an extinction ratio (as :meth:`power_budget`)."""
        if self.penalties_db is None:
            raise ValueError(f"{self.profile} ({self.label}): the table gives the penalties as the power budget less a channel "
                             f"insertion loss LinkElf does not cover ({self.reduced_loss_rule})")
        return _pick(self.penalties_db, extinction_ratio_db, f"{self.profile} ({self.label}): the allocation for penalties")


def _pick(values, er, what) -> float:
    held = [v.value for v in values if v.holds(er)]
    if len(held) != 1:
        ranges = [(v.er_low_db, v.er_high_db) for v in values]
        raise ValueError(f"{what} depends on the extinction ratio, by {ranges} (low included, high excluded): "
                         + ("give extinction_ratio_db" if er is None else f"no value at {er:g} dB"))
    return float(held[0])


@lru_cache(maxsize=1)
def _data() -> dict:
    text = resources.files("linkelf.profiles").joinpath("data", "optical_cabling.json").read_text(encoding="utf-8")
    return json.loads(text)


def _freeze(v):
    """A JSON value as a profile holds it: lists as tuples, so a profile's values do not change under it."""
    if isinstance(v, list):
        return tuple(_freeze(x) for x in v)
    if isinstance(v, dict):
        return {k: _freeze(x) for k, x in v.items()}
    return v


def optical_cabling_catalog() -> dict[str, OpticalCablingEntry]:
    """Every optical cabling profile, by name (the TDECQ profile's of the same column).

    Examples
    --------
    >>> c = optical_cabling_catalog()
    >>> len(c), c["802.3-2022-121-200GBASE-DR4"].coverage, c["802.3-2022-140-100GBASE-DR"].coverage, c["P802.3dj-D3.3-183-LR4"].status
    (20, 'full', 'budget', 'draft')
    """
    return {p["name"]: OpticalCablingEntry(p["name"], p["title"], p["document"], p["clause"], tuple(p["pmds"]), p["status"], p["coverage"])
            for p in _data()["profiles"]}


def optical_cabling_profile(name) -> Profile:
    """The optical cabling profile of a transmit-table column: a standard profile whose parameters carry the clause's values and
    their sources.

    Parameters
    ----------
    name : str or Profile
        A name of :func:`optical_cabling_catalog`, which is the TDECQ profile's of the same column, or a TDECQ profile
        (:mod:`linkelf.profiles.tdecq`), whose name gives it (a design profile applied over a TDECQ profile keeps its first part).

    Returns
    -------
    Profile
        kind ``"standard"``.

    Raises
    ------
    KeyError
        An unknown name, listing the known ones.

    Examples
    --------
    >>> p = optical_cabling_profile("802.3-2022-121-200GBASE-DR4")
    >>> p.value("operating_range_m"), p.value("cabling")[0]["orl_min_db"], p.parameters["reflectance"].source[:44]
    ((2, 500), 37, 'IEEE Std 802.3-2022 121.11.2.2, Table 121-15')
    >>> from linkelf.profiles.tdecq import tdecq_profile
    >>> optical_cabling_profile(tdecq_profile("P802.3dj-D3.3-180-DR1")).value("tdecq_profile")
    'P802.3dj-D3.3-180-DR1'
    """
    if isinstance(name, Profile):
        name = name.name.split("+")[0]
    d = _data()
    entries = {p["name"]: p for p in d["profiles"]}
    if name not in entries:
        raise KeyError(f"no optical cabling profile {name!r}; the catalog has {sorted(entries)}")
    e = entries[name]
    params: dict[str, Parameter] = {}
    for group in (d["choices"], e["values"]):
        for k, v in group.items():
            params[k] = Parameter(k, _freeze(v["value"]), v.get("unit", ""), v["source"])
    where = f"{e['document']} Clause {e['clause']}"
    for k in ("document", "clause", "status", "coverage"):
        params[k] = Parameter(k, e[k], "", where)
    params["pmds"] = Parameter("pmds", tuple(e["pmds"]), "", where)
    params["tdecq_profile"] = Parameter("tdecq_profile", e["name"], "", f"{where}: the TDECQ profile of the same column")
    params["standard"] = Parameter("standard", where + (" (unapproved draft)" if e["status"] == "draft" else ""), "", where)
    params["missing"] = Parameter("missing", tuple(e["missing"]), "", "the subclauses LinkElf does not cover")
    params["notes"] = Parameter("notes", tuple(e["notes"]), "", "LinkElf's reading of the clause text")
    return Profile(name, "standard", params)


def _profile(profile) -> Profile:
    p = optical_cabling_profile(profile) if isinstance(profile, str) else profile
    if not isinstance(p, Profile):
        raise ProfileConflict("give an optical cabling profile (linkelf.profiles.optical_cabling), a TDECQ profile or a name")
    if "budget" not in p.parameters:
        p = optical_cabling_profile(p)
    return p


def _full(p: Profile, what: str) -> None:
    if p.value("coverage") != "full":
        raise ProfileConflict(f"{p.name}: the clause's {what} is not covered by LinkElf (missing: {'; '.join(p.value('missing'))}); "
                              f"this profile holds the operating range and the illustrative budget only")


def cabling_columns(profile) -> tuple[CablingColumn, ...]:
    """A profile's fiber optic cabling (channel) table, by column (one, or 30 km and 40 km for Clause 122's ER PMDs).

    Raises
    ------
    ProfileConflict
        A profile whose clause's cabling table LinkElf does not cover.

    Examples
    --------
    >>> [(c.label, c.dispersion_min_ps_per_nm, c.engineered) for c in cabling_columns("802.3-2022-122-200GBASE-ER4")]
    [('30 km', -85.0, False), ('40 km', -114.0, True)]
    """
    p = _profile(profile)
    _full(p, "fiber optic cabling table")
    src = p.parameters["cabling"].source
    out = []
    for c in p.value("cabling"):
        il_max = c["insertion_loss_max_db"]
        out.append(CablingColumn(p.name, c["label"], float(c["operating_distance_max_m"]), None if il_max is None else float(il_max),
                                 float(c["insertion_loss_min_db"]), float(c["dispersion_max_ps_per_nm"]),
                                 float(c["dispersion_min_ps_per_nm"]), float(c["dgd_max_ps"]), float(c["orl_min_db"]),
                                 tuple(float(x) for x in c["wavelength_range_nm"]), bool(c["engineered"]), c["dispersion_basis"],
                                 tuple(c["notes"]), src, p.value("status")))
    return tuple(out)


def cabling_column(profile, length_m: float | None = None, column: str | None = None) -> CablingColumn:
    """The column a channel is judged against: ``column`` by its label, or else the shortest column whose operating distance holds
    ``length_m`` (the longest when none does, so the operating distance's check fails there), or the first.

    Raises
    ------
    ValueError
        A label the table does not have.

    Examples
    --------
    >>> [cabling_column("802.3-2022-122-400GBASE-ER8", x).label for x in (25e3, 30e3, 35e3, 45e3)]
    ['30 km', '30 km', '40 km', '40 km']
    """
    cols = cabling_columns(profile)
    if column is not None:
        named = [c for c in cols if c.label == column]
        if not named:
            raise ValueError(f"{cols[0].profile}: no cabling column {column!r}; it has {[c.label for c in cols]}")
        return named[0]
    if length_m is None:
        return cols[0]
    fits = [c for c in cols if float(length_m) <= c.operating_distance_max_m]
    return min(fits, key=lambda c: c.operating_distance_max_m) if fits else max(cols, key=lambda c: c.operating_distance_max_m)


def fiber_spec(profile) -> FiberSpec:
    """A profile's optical fiber and cable table.

    Examples
    --------
    >>> f = fiber_spec("P802.3dj-D3.3-180-DR1")
    >>> f.types, f.types_rule, f.zero_dispersion_wavelength_nm, f.dispersion_slope_max_ps_per_nm2_km
    (('G.652.D', 'G.657.A1', 'G.657.A2'), 'recommended', (1300.0, 1324.0), 0.092)
    """
    p = _profile(profile)
    _full(p, "optical fiber and cable table")
    f = p.value("fiber")
    return FiberSpec(tuple(f["types"]), f["types_reference"], f["types_rule"], float(f["nominal_wavelength_nm"]),
                     float(f["attenuation_max_db_per_km"]), tuple(f["attenuation_notes"]),
                     tuple(float(x) for x in f["zero_dispersion_wavelength_nm"]), float(f["dispersion_slope_max_ps_per_nm2_km"]),
                     p.parameters["fiber"].source)


def connection_allocation(profile) -> ConnectionAllocation:
    """A profile's connection and splice allocation.

    Examples
    --------
    >>> connection_allocation("802.3-2022-121-200GBASE-DR4").allocation_db, connection_allocation("P802.3dj-D3.3-183-LR4").fiber_allocation_db
    (2.75, 5.0)
    """
    p = _profile(profile)
    _full(p, "connection and splice allocation")
    c = p.value("connections")
    num = (lambda x: None if x is None else float(x))
    return ConnectionAllocation(num(c["allocation_db"]), num(c["fiber_allocation_db"]), c["example"], p.parameters["connections"].source)


def reflectance_rule(profile) -> ReflectanceRule:
    """A profile's rule for the discrete reflectances.

    Examples
    --------
    >>> r = reflectance_rule("P802.3dj-D3.3-183-FR4")
    >>> r.form, r.rows[0][:2], r.max_insertion_loss_db(4, 2), r.max_insertion_loss_db(3, 7)
    ('insertion_loss_by_counts', (0, 3), 4.0, None)
    """
    p = _profile(profile)
    _full(p, "discrete reflectance rule")
    r = p.value("reflectance")
    src = p.parameters["reflectance"].source
    if r["form"] == "max_per_count":
        rows = tuple((int(c), float(v)) for c, v in r["rows"])
        if r.get("between") != "lower" or [c for c, _ in rows] != sorted(c for c, _ in rows):
            raise ProfileConflict(f"{p.name}: a reflectance table by count is by increasing count, the lower value between two")
        return ReflectanceRule("max_per_count", float(r["threshold_db"]), rows, source=src)
    if r["form"] == "insertion_loss_by_counts":
        cols = tuple(int(c) for c in r["columns"])
        rows = tuple((int(x["counts"][0]), int(x["counts"][1]), tuple(None if v is None else float(v) for v in x["il_max_db"]))
                     for x in r["rows"])
        if any(len(row) != len(cols) for _, _, row in rows):
            raise ProfileConflict(f"{p.name}: each row of the reflectance table has one entry per column")
        bins = tuple((float(lo), float(hi)) for lo, hi in r["bins_db"])
        return ReflectanceRule("insertion_loss_by_counts", bins[0][0], rows, bins, cols, src)
    raise ProfileConflict(f"{p.name}: a reflectance rule's form is one of {REFLECTANCE_FORMS}, not {r['form']!r}")


def _values(rows) -> tuple:
    out = []
    for r in rows:
        lo, hi = r.get("extinction_ratio_db", (None, None))
        out.append(BudgetValue(float(r["value"]), None if lo is None else float(lo), None if hi is None else float(hi)))
    return tuple(out)


def illustrative_budget(profile, column: str | None = None) -> BudgetColumn | tuple[BudgetColumn, ...]:
    """A profile's illustrative link power budget: the column ``column`` by its label, or every column (a tuple) when None.

    Informative: the clauses mark the budget illustrative and its penalties as budget figures, not requirements.

    Examples
    --------
    >>> b = illustrative_budget("802.3-2022-122-200GBASE-FR4", "2 km")
    >>> b.power_budget(5.0), b.power_budget(4.0), b.penalties(5.0), b.informative
    (7.4, 7.5, 3.4, True)
    >>> [(c.label, c.channel_insertion_loss_db, c.additional_insertion_loss_db) for c in illustrative_budget("802.3-2022-122-400GBASE-ER8")]
    [('30 km', 15.0, 3.0), ('40 km', 18.0, 0.0)]
    """
    p = _profile(profile)
    par = p.parameters["budget"]
    num = (lambda x: None if x is None else float(x))
    cols = []
    for c in par.value:
        cols.append(BudgetColumn(p.name, c["label"], _values(c["power_budget_db"]), float(c["operating_distance_m"]),
                                 num(c["channel_insertion_loss_db"]), c["max_discrete_reflectance"],
                                 c.get("max_discrete_reflectance_count"), None if c["penalties_db"] is None else _values(c["penalties_db"]),
                                 num(c["additional_insertion_loss_db"]), c["loss_basis"], c["penalty_parts_db"], c["reduced_loss_rule"],
                                 True, par.source, p.value("status")))
    if column is None:
        return tuple(cols)
    named = [c for c in cols if c.label == column]
    if not named:
        raise ValueError(f"{p.name}: no budget column {column!r}; it has {[c.label for c in cols]}")
    return named[0]


def budget_sums(budget: BudgetColumn) -> list[dict]:
    """The illustrative budget recomputed from its rows: per power budget row, the channel insertion loss, the allocation for
    penalties at the same extinction ratios and the additional insertion loss allowed, their sum and its difference from the power
    budget (the drafts' footnotes state it: the penalty allocation is the power budget less the channel insertion loss).

    A column whose loss or penalties the table gives only by reference to a table LinkElf does not cover (100GBASE-DR) has no sum: its
    row says so.

    Examples
    --------
    >>> [(r["power_budget_db"], r["sum_db"], r["difference_db"]) for r in budget_sums(illustrative_budget("802.3-2022-151-400GBASE-LR4-6", "6 km"))]
    [(10.5, 10.5, 0.0)]
    """
    out = []
    for pb in budget.power_budget_db:
        er = pb.er_low_db if pb.er_low_db is not None else (None if pb.er_high_db is None else pb.er_high_db - 1.0)
        row = {"extinction_ratio_db": (pb.er_low_db, pb.er_high_db), "power_budget_db": pb.value,
               "channel_insertion_loss_db": budget.channel_insertion_loss_db,
               "additional_insertion_loss_db": budget.additional_insertion_loss_db}
        if budget.channel_insertion_loss_db is None or budget.penalties_db is None:
            row.update(penalties_db=None, sum_db=None, difference_db=None,
                       note=f"the table gives the loss and the penalties by reference ({budget.reduced_loss_rule}): no sum")
        else:
            pen = budget.penalties(er)
            total = budget.channel_insertion_loss_db + pen + (budget.additional_insertion_loss_db or 0.0)
            row.update(penalties_db=pen, sum_db=round(total, 9), difference_db=round(total - pb.value, 9), note="")
        out.append(row)
    return out
