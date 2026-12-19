"""The fiber optic cabling (channel) of a single-mode PAM4 PMD: a channel description, its check against the clause, the channel
built from optical blocks, and the link power budget.

A builder of the system catalog, on the numbers of :mod:`linkelf.profiles.optical_cabling` (IEEE Std 802.3-2022
121.10 and 121.11, 122.10 and 122.11; P802.3dj D3.3 180.8 to 183.8, a draft).

**The description** (:class:`OpticalChannel`) lists the channel's elements in order from the transmitter's MDI to the receiver's:
:class:`FiberSection` (a fiber type the clause names, or None for a cable that meets the clause's fiber and cable table; a length;
and, where stated, its cabled attenuation, its zero-dispersion wavelength lambda_0 (a value or a range) and slope S_0, and its group
index), :class:`Connection` and :class:`Splice` (a loss and, where it reflects, a reflectance) and :class:`DiscreteReflectance` (a
reflection with no loss of its own); with the lane wavelength or a part of the clause's range to judge it at (default: the clause's
whole range) and, where known, its largest differential group delay.

A value a section does not state is any the clause's cable table allows, and each check takes the worst case of it for that check:
the table's largest attenuation for the largest insertion loss, no fiber loss for the smallest insertion loss and for the return
loss, and lambda_0 at either end of the table's range with the table's largest slope for the dispersion. A pass is then proven for
every cable the table allows; a fail that rests on such a value is reported as not proven (``Check.proven``), the cable's own values
being able to reverse it (a verdict of ``"not proven"``).

**The check** (:func:`run_cabling_check`) judges the description against one column of the clause's cabling table
(:func:`~linkelf.profiles.optical_cabling.cabling_column`: by its label, or the shortest whose operating distance holds the
channel), each requirement a :class:`~linkelf.engines.timedomain.objective.Check` (the value, its limit, the margin, positive inside):

- the operating distance: the fiber sections' total length, at most the column's;
- the insertion loss over the wavelengths judged (the range's ends and every attenuation point a section gives between them): the
  fibers' attenuation times their length plus every connection's and splice's loss, the largest at most the column's maximum and
  the smallest at least its minimum. In the drafts the maximum is the reflectance table's for the channel's counts (P802.3dj D3.3
  Tables 180-12, 181-10, 182-12, 183-11, 183-12; an empty cell or a count beyond the table: no supported maximum, a fail);
- the positive dispersion's maximum and the negative dispersion's minimum: each section's D(lambda) = (S_0 / 4)(lambda - lambda_0^4 /
  lambda^3) (:func:`~linkelf.core.signal.optical.fiber.smf_dispersion_ps_per_nm_km`) times its length, summed, at each wavelength
  judged, so at both ends of the range;
- DGD, where the description gives its largest DGD;
- the optical return loss, the smaller of the two ends': the discrete reflectances add as powers, each reduced by the loss of the
  round trip between it and that end (a connection's reflection and its loss are at the same point, LinkElf's choice);
- each discrete reflectance above -55 dB at most the value of the clause's table for their number, the lower of two values between
  two numbers (IEEE Std 802.3-2022 Tables 121-15 and 122-19; a number beyond the table: no value, a fail);
- each fiber section's stated cable values against the clause's fiber and cable table (the largest attenuation, lambda_0's range,
  S_0's largest).

A description the clause does not cover is refused (ValueError): a wavelength outside the clause's range, a fiber type it does not
name, a clause whose cabling text LinkElf does not cover (Clauses 124, 140 and 151).

**The channel as blocks** (:func:`channel_blocks`, :func:`attach_channel`): each fiber section a
:class:`~linkelf.blocks.optical.SingleModeFiber` at the lane wavelength (its attenuation as the largest insertion loss takes it, its
lambda_0 at the corner asked: ``"max"`` the range's low end, the largest dispersion; ``"min"`` its high end), each connection and
splice an :class:`~linkelf.blocks.optical.OpticalAttenuator`, and the discrete reflectances one
:class:`~linkelf.blocks.optical.Reflections` block at the channel's end with a :class:`~linkelf.blocks.optical.ReflectionPair` for
every two of them: the fiber between them as its spacing, the loss of the round trip between them taken into the second reflectance,
and no loss of the signal of its own (``through_loss=False``: each point's loss is its connection's). So a run takes the channel the
check judged: its loss and dispersion at the lane wavelength are the check's. Not modelled: the copy's own dispersion over its extra
round trip, copies of copies, distributed (Rayleigh) backscatter, the DGD (:class:`~linkelf.blocks.optical.SingleModeFiber`'s ``dgd_ps`` adds it).

**The link power budget** (:func:`run_link_budget`): a transmitter's OMA_outer (by default at its limit, the least the transmit table
allows at the TDECQ given, by default the table's largest), less the channel's insertion loss (the description's largest, a value
given, or the illustrative budget's), against the clause's receiver (:mod:`linkelf.profiles.stressed_rx`: the stressed receiver
sensitivity, or the receiver sensitivity at an eye closure), reported as a margin. Informative, as the clauses' illustrative budgets
are: a margin is not a requirement of the clauses.
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass, field
from typing import Mapping

import numpy as np

from linkelf.blocks.link import Link, LinkError
from linkelf.blocks.optical import OpticalAttenuator, ReflectionPair, Reflections, SingleModeFiber
from linkelf.core.signal.optical.fiber import smf_dispersion_ps_per_nm_km
from linkelf.engines.timedomain.objective import Check
from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.profiles.optical_cabling import (CablingColumn, FiberSpec, cabling_column, cabling_columns, fiber_spec, illustrative_budget,
                                              optical_cabling_profile, reflectance_rule)
from linkelf.profiles.stressed_rx import sensitivity_limit, stressed_rx_catalog, stressed_rx_profile
from linkelf.system.tdecq import _wavelength, tdecq_limits

__all__ = ["CORNERS", "RECEIVERS", "FiberSection", "Connection", "Splice", "DiscreteReflectance", "OpticalChannel", "CablingCheck",
           "LinkBudget", "insertion_loss_db", "channel_dispersion_ps_per_nm", "return_loss_db", "run_cabling_check", "channel_blocks",
           "attach_channel", "transmitter_oma_limit_dbm", "run_link_budget"]

#: the dispersion corners a fiber section with a range of lambda_0 is built at
CORNERS = ("max", "min")
#: the receiver levels a link budget is judged against
RECEIVERS = ("stressed", "sensitivity")


# ------------------------------------------------------------------ the description

def _points(att):
    """An attenuation as given: a number, or ((wavelength_nm, dB/km), ...) by increasing wavelength."""
    if att is None:
        return None
    if isinstance(att, (int, float)):
        a = float(att)
        if not a >= 0:
            raise ValueError(f"an attenuation is 0 dB/km or more, not {att!r}")
        return a
    pts = tuple((float(w), float(a)) for w, a in att)
    if not pts or any(a < 0 for _, a in pts) or any(b[0] <= a[0] for a, b in zip(pts, pts[1:])):
        raise ValueError("an attenuation table is ((wavelength_nm, dB/km), ...) by increasing wavelength, each 0 dB/km or more")
    return pts


@dataclass(frozen=True)
class FiberSection:
    """A section of fiber optic cable.

    Parameters
    ----------
    length_m : float
    fiber_type : str, optional
        A type the clause names (``fiber_spec(profile).types``: IEC 60793-2-50 B1.1, B1.3, B6_a in IEEE Std 802.3-2022; ITU-T G.652.D,
        G.657.A1, G.657.A2 in P802.3dj D3.3); None: a cable that meets the clause's fiber and cable table.
    attenuation_db_per_km : float or sequence of (float, float), optional
        The cabled fiber's attenuation, or a table of (wavelength in nm, dB/km) by increasing wavelength, read linearly between its
        points and covering every wavelength judged. None: any the clause's table allows (the module's notes).
    zero_dispersion_wavelength_nm : float or (float, float), optional
        lambda_0, or a range it lies in. None: the clause's range.
    zero_dispersion_slope_ps_per_nm2_km : float, optional
        S_0. None: the clause's largest.
    group_index : float, optional
        For the round trip between reflections; None: LinkElf's choice (the profile's ``group_index``).
    name : str, default ""
        Its block's name in a built link (after the prefix); default ``fiber<k>``, k its place in the channel.

    Examples
    --------
    >>> FiberSection(500.0, "B1.1", zero_dispersion_wavelength_nm=(1300.0, 1324.0)).zero_dispersion_wavelength_nm
    (1300.0, 1324.0)
    """

    length_m: float
    fiber_type: str | None = None
    attenuation_db_per_km: object = None
    zero_dispersion_wavelength_nm: object = None
    zero_dispersion_slope_ps_per_nm2_km: float | None = None
    group_index: float | None = None
    name: str = ""

    def __post_init__(self):
        if not float(self.length_m) >= 0:
            raise ValueError(f"a fiber section's length is 0 m or more, not {self.length_m!r}")
        object.__setattr__(self, "length_m", float(self.length_m))
        object.__setattr__(self, "attenuation_db_per_km", _points(self.attenuation_db_per_km))
        lam0 = self.zero_dispersion_wavelength_nm
        if lam0 is not None:
            lo, hi = (float(lam0), float(lam0)) if isinstance(lam0, (int, float)) else (float(lam0[0]), float(lam0[1]))
            if not 0 < lo <= hi:
                raise ValueError(f"lambda_0 is a wavelength in nm or a range (low, high), not {lam0!r}")
            object.__setattr__(self, "zero_dispersion_wavelength_nm", lo if lo == hi and isinstance(lam0, (int, float)) else (lo, hi))
        s0 = self.zero_dispersion_slope_ps_per_nm2_km
        if s0 is not None and not float(s0) > 0:
            raise ValueError(f"S_0 is more than 0 ps/(nm^2 km), not {s0!r}")
        if self.group_index is not None and not float(self.group_index) > 0:
            raise ValueError(f"a group index is more than 0, not {self.group_index!r}")


@dataclass(frozen=True)
class Connection:
    """A connection (a mated pair of connectors): its insertion loss and, where it reflects, its reflectance (dB, below 0).

    Examples
    --------
    >>> Connection(0.5, -45.0).reflectance_db
    -45.0
    """

    loss_db: float
    reflectance_db: float | None = None
    name: str = ""

    def __post_init__(self):
        if not float(self.loss_db) >= 0:
            raise ValueError(f"a loss is 0 dB or more, not {self.loss_db!r}")
        object.__setattr__(self, "loss_db", float(self.loss_db))
        if self.reflectance_db is not None:
            if not float(self.reflectance_db) < 0:
                raise ValueError(f"a reflectance is below 0 dB, not {self.reflectance_db!r}")
            object.__setattr__(self, "reflectance_db", float(self.reflectance_db))


@dataclass(frozen=True)
class Splice(Connection):
    """A splice: its insertion loss and, where it reflects, its reflectance (as :class:`Connection`)."""


@dataclass(frozen=True)
class DiscreteReflectance:
    """A discrete reflectance with no loss of its own (dB, below 0)."""

    reflectance_db: float
    name: str = ""

    def __post_init__(self):
        if not float(self.reflectance_db) < 0:
            raise ValueError(f"a reflectance is below 0 dB, not {self.reflectance_db!r}")
        object.__setattr__(self, "reflectance_db", float(self.reflectance_db))


_KINDS = {FiberSection: "fiber", Splice: "splice", Connection: "connection", DiscreteReflectance: "reflection"}


@dataclass(frozen=True)
class OpticalChannel:
    """A fiber optic cabling (channel) description: its elements in order from the transmitter's MDI to the receiver's.

    Parameters
    ----------
    elements : sequence of FiberSection, Connection, Splice, DiscreteReflectance
    wavelength_nm : float or (float, float), optional
        The lane wavelength, or the part of the clause's range, to judge the channel at; None: the clause's whole range.
    dgd_max_ps : float, optional
        The channel's largest differential group delay, where known.
    name : str, default "channel"

    Examples
    --------
    >>> ch = OpticalChannel((Connection(0.5, -45.0), FiberSection(500.0), Splice(0.1), FiberSection(250.0), Connection(0.5, -50.0)))
    >>> ch.length_m, ch.connection_loss_db, [n for n, _ in ch.reflectances_db]
    (750.0, 1.1, ['connection0', 'connection4'])
    """

    elements: tuple
    wavelength_nm: object = None
    dgd_max_ps: float | None = None
    name: str = "channel"

    def __post_init__(self):
        elements = tuple(self.elements)
        if not elements:
            raise ValueError("a channel has at least one element")
        for e in elements:
            if type(e) not in _KINDS:
                raise ValueError(f"a channel's elements are FiberSection, Connection, Splice or DiscreteReflectance, not {type(e).__name__}")
        object.__setattr__(self, "elements", elements)
        names = self.element_names
        if len(set(names)) != len(names):
            raise ValueError(f"the elements' names repeat: {names}")
        w = self.wavelength_nm
        if w is not None:
            ends = (float(w), float(w)) if isinstance(w, (int, float)) else (float(w[0]), float(w[1]))
            if not 0 < ends[0] <= ends[1]:
                raise ValueError(f"a wavelength is a value in nm or a range (low, high), not {w!r}")
            object.__setattr__(self, "wavelength_nm", ends[0] if isinstance(w, (int, float)) else ends)
        if self.dgd_max_ps is not None and not float(self.dgd_max_ps) >= 0:
            raise ValueError(f"a DGD is 0 ps or more, not {self.dgd_max_ps!r}")

    @property
    def element_names(self) -> tuple[str, ...]:
        """Each element's name: its own, or its kind and its place (``fiber1``, ``connection0``, ...)."""
        return tuple(e.name or f"{_KINDS[type(e)]}{k}" for k, e in enumerate(self.elements))

    @property
    def fibers(self) -> tuple[FiberSection, ...]:
        return tuple(e for e in self.elements if isinstance(e, FiberSection))

    @property
    def length_m(self) -> float:
        """The fiber sections' total length."""
        return float(sum(f.length_m for f in self.fibers))

    @property
    def connection_loss_db(self) -> float:
        """Every connection's and splice's loss, summed."""
        return float(sum(e.loss_db for e in self.elements if isinstance(e, Connection)))

    @property
    def reflectances_db(self) -> tuple:
        """``(name, reflectance_db)`` of every element that reflects, in order."""
        return tuple((n, e.reflectance_db) for n, e in zip(self.element_names, self.elements)
                     if not isinstance(e, FiberSection) and e.reflectance_db is not None)


# ------------------------------------------------------------------ resolved against a clause

def _cabling(profile) -> Profile:
    if isinstance(profile, Profile):
        return profile if "budget" in profile.parameters and "group_index" in profile.parameters else optical_cabling_profile(profile)
    return optical_cabling_profile(profile)


def _attenuation(att, wavelength_nm: float, what: str) -> float:
    if isinstance(att, float):
        return att
    w = [x for x, _ in att]
    if not w[0] <= wavelength_nm <= w[-1]:
        raise ValueError(f"{what}: its attenuation table covers {w[0]:g} to {w[-1]:g} nm, not {wavelength_nm:g} nm")
    return float(np.interp(wavelength_nm, w, [a for _, a in att]))


def _check_type(f: FiberSection, spec: FiberSpec, name: str, profile: str) -> None:
    if f.fiber_type is not None and f.fiber_type not in spec.types:
        raise ValueError(f"{name}: {profile}'s clause names the fiber types {spec.types} ({spec.types_reference}, "
                         f"{'recommended' if spec.types_rule == 'recommended' else 'which meet its requirements'}), not "
                         f"{f.fiber_type!r}; give fiber_type=None for a cable that meets its fiber and cable table ({spec.source})")


def _lambda0(f: FiberSection, spec: FiberSpec) -> tuple[float, float]:
    lam0 = f.zero_dispersion_wavelength_nm
    if lam0 is None:
        return spec.zero_dispersion_wavelength_nm
    return (lam0, lam0) if isinstance(lam0, float) else lam0


def _slope(f: FiberSection, spec: FiberSpec) -> float:
    return spec.dispersion_slope_max_ps_per_nm2_km if f.zero_dispersion_slope_ps_per_nm2_km is None else float(f.zero_dispersion_slope_ps_per_nm2_km)


def _range(p: Profile) -> tuple[float, float]:
    ranges = {c.wavelength_range_nm for c in cabling_columns(p)}
    if len(ranges) != 1:
        raise ProfileConflict(f"{p.name}: its cabling columns hold different wavelength ranges {sorted(ranges)}")
    return ranges.pop()


def _judged(channel: OpticalChannel, wavelength_nm, rng: tuple[float, float], p: Profile) -> tuple[float, ...]:
    """The wavelengths a check reads: the ends of the part of the range judged, and every attenuation point between them."""
    w = channel.wavelength_nm if wavelength_nm is None else wavelength_nm
    lo, hi = rng
    if w is None:
        a, b = lo, hi
    else:
        a, b = (float(w), float(w)) if isinstance(w, (int, float)) else (float(w[0]), float(w[1]))
    if not lo <= a <= b <= hi:
        raise ValueError(f"{p.name}: its cabling holds over {lo:g} nm to {hi:g} nm "
                         f"({cabling_columns(p)[0].source}); {a:g} to {b:g} nm is outside it")
    pts = {a, b}
    for f in channel.fibers:
        if isinstance(f.attenuation_db_per_km, tuple):
            pts.update(x for x, _ in f.attenuation_db_per_km if a < x < b)
    return tuple(sorted(pts))


def _losses(channel: OpticalChannel, spec: FiberSpec, wavelength_nm: float, case: str) -> list[float]:
    """Each element's loss at a wavelength: a fiber's at its stated attenuation, or for one that states none, the table's largest
    (``case="high"``) or none (``"low"``); a connection's or splice's own; 0 for a lone reflection."""
    out = []
    for n, e in zip(channel.element_names, channel.elements):
        if isinstance(e, FiberSection):
            if e.attenuation_db_per_km is None:
                a = spec.attenuation_max_db_per_km if case == "high" else 0.0
            else:
                a = _attenuation(e.attenuation_db_per_km, wavelength_nm, n)
            out.append(a * e.length_m / 1e3)
        elif isinstance(e, Connection):
            out.append(e.loss_db)
        else:
            out.append(0.0)
    return out


def insertion_loss_db(channel: OpticalChannel, profile, wavelength_nm: float, *, case: str = "high") -> float:
    """The channel's insertion loss at a wavelength: the fibers' attenuation times their length plus every connection's and splice's
    loss.

    Parameters
    ----------
    channel : OpticalChannel
    profile : Profile or str
        An optical cabling profile, a TDECQ profile or a name: its fiber and cable table fills what a section does not state.
    wavelength_nm : float
    case : {"high", "low"}, default "high"
        For a section that states no attenuation: the table's largest, or none.

    Examples
    --------
    >>> ch = OpticalChannel((Connection(0.5), FiberSection(500.0), Connection(0.75), FiberSection(1000.0, attenuation_db_per_km=0.4)))
    >>> insertion_loss_db(ch, "802.3-2022-122-200GBASE-FR4", 1311.0), insertion_loss_db(ch, "802.3-2022-122-200GBASE-FR4", 1311.0, case="low")
    (1.9, 1.65)
    """
    if case not in ("high", "low"):
        raise ValueError(f"case is 'high' or 'low', not {case!r}")
    p = _cabling(profile)
    spec = fiber_spec(p)
    fibers = [x for x, e in zip(_losses(channel, spec, float(wavelength_nm), case), channel.elements) if isinstance(e, FiberSection)]
    return round(float(sum(fibers)) + channel.connection_loss_db, 12)


def channel_dispersion_ps_per_nm(channel: OpticalChannel, profile, wavelength_nm: float) -> tuple[float, float]:
    """The channel's least and greatest total dispersion at a wavelength, ps/nm: each section's D(lambda) of
    :func:`~linkelf.core.signal.optical.fiber.smf_dispersion_ps_per_nm_km` times its length, with lambda_0 at either end of its range
    (D falls as lambda_0 rises) and S_0 as stated or the table's largest.

    Examples
    --------
    >>> lo, hi = channel_dispersion_ps_per_nm(OpticalChannel((FiberSection(500.0),)), "802.3-2022-121-200GBASE-DR4", 1317.5)
    >>> round(lo, 4), round(hi, 4)
    (-0.3045, 0.7977)
    """
    p = _cabling(profile)
    spec = fiber_spec(p)
    lam = float(wavelength_nm) * 1e-9
    lo = hi = 0.0
    for n, f in zip(channel.element_names, channel.elements):
        if not isinstance(f, FiberSection):
            continue
        _check_type(f, spec, n, p.name)
        a, b = _lambda0(f, spec)
        s0, km = _slope(f, spec), f.length_m / 1e3
        hi += km * float(smf_dispersion_ps_per_nm_km(lam, a * 1e-9, s0))
        lo += km * float(smf_dispersion_ps_per_nm_km(lam, b * 1e-9, s0))
    return lo, hi


def return_loss_db(channel: OpticalChannel, profile, wavelength_nm: float) -> dict:
    """The channel's optical return loss from each end, dB: the discrete reflectances add as powers, each reduced by the round trip's
    loss between it and that end, a reflecting element's own loss not counted (its reflection and its loss at the same point); a
    section that states no attenuation counts no fiber loss (the worst case). inf with no reflectance.

    Returns
    -------
    dict
        ``{"near": dB, "far": dB}``, near the transmitter's end (the first element's side).

    Examples
    --------
    >>> ch = OpticalChannel((Connection(0.5, -40.0), FiberSection(500.0, attenuation_db_per_km=0.4), Connection(0.5, -40.0)))
    >>> {k: round(v, 4) for k, v in return_loss_db(ch, "802.3-2022-121-200GBASE-DR4", 1311.0).items()}
    {'near': 37.6335, 'far': 37.6335}
    """
    p = _cabling(profile)
    spec = fiber_spec(p)
    loss = _losses(channel, spec, float(wavelength_nm), "low")
    refl = [(k, e.reflectance_db) for k, e in enumerate(channel.elements)
            if not isinstance(e, FiberSection) and e.reflectance_db is not None]
    out = {}
    for end in ("near", "far"):
        total = 0.0
        for k, r in refl:
            between = sum(loss[:k]) if end == "near" else sum(loss[k + 1:])
            total += 10.0 ** (r / 10.0) * 10.0 ** (-2.0 * between / 10.0)
        out[end] = math.inf if total == 0.0 else float(-10.0 * math.log10(total))
    return out


# ------------------------------------------------------------------ the check

def _check(quantity: str, bound: str, limit, measured: float, source: str, proven: bool = True) -> Check:
    """A limit applied, a value at the limit inside it; no limit (None): the combination is not supported, a fail."""
    if limit is None:
        return Check(quantity, bound, math.nan, float(measured), math.nan, False, source, proven)
    margin = float(limit) - float(measured) if bound == "max" else float(measured) - float(limit)
    margin = round(margin, 12)
    return Check(quantity, bound, float(limit), float(measured), margin, bool(margin >= 0), source, proven)


@dataclass(frozen=True)
class CablingCheck:
    """What :func:`run_cabling_check` finds.

    Attributes
    ----------
    profile : str
    column : CablingColumn
        The column judged against.
    channel : OpticalChannel
    wavelengths_nm : tuple of float
        The wavelengths read.
    checks : tuple of Check
        Every requirement applied; ``proven`` False for a fail that rests on a value the description does not state.
    insertion_loss_db : mapping of float to float
        The largest insertion loss at each wavelength (a section that states no attenuation at the table's largest): the loss a built
        link has.
    insertion_loss_low_db : mapping of float to float
        The smallest (such a section with no loss).
    dispersion_ps_per_nm : mapping of float to (float, float)
        The least and greatest total dispersion at each wavelength.
    return_loss_db : mapping of str to float
        ``"near"`` and ``"far"``, each the smallest over the wavelengths.
    reflectance_counts : tuple of int
        The counts the reflectance rule reads (:meth:`~linkelf.profiles.optical_cabling.ReflectanceRule.counts`).
    defaulted : tuple of str
        What took the clause's table in place of a stated value.
    notes : tuple of str
    status : str
        ``"published"`` or ``"draft"``.
    """

    profile: str
    column: CablingColumn
    channel: OpticalChannel
    wavelengths_nm: tuple
    checks: tuple
    insertion_loss_db: Mapping
    insertion_loss_low_db: Mapping
    dispersion_ps_per_nm: Mapping
    return_loss_db: Mapping
    reflectance_counts: tuple
    defaulted: tuple = ()
    notes: tuple = ()
    status: str = "published"

    @property
    def verdict(self) -> str:
        """``"pass"`` when every check passes, ``"fail"`` when one fails proven, else ``"not proven"``."""
        failed = [c for c in self.checks if not c.passed]
        if not failed:
            return "pass"
        return "fail" if any(c.proven for c in failed) else "not proven"

    def by_quantity(self, quantity: str) -> tuple:
        """The checks of one quantity."""
        return tuple(c for c in self.checks if c.quantity == quantity)

    def table(self) -> list[tuple]:
        """One row per check: (quantity, measured, bound, limit, margin, passed, proven)."""
        return [(c.quantity, c.measured, c.bound, c.limit, c.margin, c.passed, c.proven) for c in self.checks]


def run_cabling_check(profile, channel: OpticalChannel, *, column: str | None = None, wavelength_nm=None) -> CablingCheck:
    """A channel description judged against a clause's fiber optic cabling (channel) requirements (the module's notes).

    Parameters
    ----------
    profile : Profile or str
        An optical cabling profile (:mod:`linkelf.profiles.optical_cabling`), a TDECQ profile, or a name of either.
    channel : OpticalChannel
    column : str, optional
        The cabling column by its label (Clause 122's ER PMDs: ``"30 km"`` or ``"40 km"``); default the shortest whose operating
        distance holds the channel.
    wavelength_nm : float or (float, float), optional
        In place of the channel's own.

    Returns
    -------
    CablingCheck

    Raises
    ------
    ValueError
        A wavelength outside the clause's range, a fiber type it does not name, an attenuation table that does not cover a
        wavelength judged, an unknown column.
    ProfileConflict
        A clause whose cabling text LinkElf does not cover (Clauses 124, 140, 151).

    Examples
    --------
    >>> ch = OpticalChannel((Connection(0.5, -45.0), FiberSection(500.0), Connection(0.5, -45.0)))
    >>> r = run_cabling_check("802.3-2022-121-200GBASE-DR4", ch)
    >>> r.verdict, [(c.quantity, c.passed) for c in r.checks][:3]
    ('pass', [('operating_distance_m', True), ('insertion_loss_max_db', True), ('insertion_loss_min_db', True)])
    """
    p = _cabling(profile)
    col = cabling_column(p, channel.length_m, column)
    spec, rule = fiber_spec(p), reflectance_rule(p)
    names = channel.element_names
    for n, e in zip(names, channel.elements):
        if isinstance(e, FiberSection):
            _check_type(e, spec, n, p.name)
    grid = _judged(channel, wavelength_nm, col.wavelength_range_nm, p)
    il_high = {w: insertion_loss_db(channel, p, w) for w in grid}
    il_low = {w: insertion_loss_db(channel, p, w, case="low") for w in grid}
    disp = {w: channel_dispersion_ps_per_nm(channel, p, w) for w in grid}
    orl_by = [return_loss_db(channel, p, w) for w in grid]
    orl = {end: min(x[end] for x in orl_by) for end in ("near", "far")}
    fibers = channel.fibers
    att_stated = all(f.attenuation_db_per_km is not None for f in fibers)
    disp_stated = all(f.zero_dispersion_wavelength_nm is not None and f.zero_dispersion_slope_ps_per_nm2_km is not None for f in fibers)
    defaulted = []
    if not att_stated:
        defaulted.append(f"attenuation: the table's largest, {spec.attenuation_max_db_per_km:g} dB/km, for the largest insertion loss; "
                         "none for the smallest and for the return loss")
    if not disp_stated:
        defaulted.append(f"dispersion: lambda_0 over {spec.zero_dispersion_wavelength_nm} nm and S_0 at most "
                         f"{spec.dispersion_slope_max_ps_per_nm2_km:g} ps/(nm^2 km) where not stated")
    where = f"{col.source}; column {col.label}"
    checks = [_check("operating_distance_m", "max", col.operating_distance_max_m, channel.length_m, where)]

    values = [r for _, r in channel.reflectances_db]
    counts = rule.counts(values)
    w_hi = max(grid, key=lambda w: il_high[w])
    w_lo = min(grid, key=lambda w: il_low[w])
    if col.insertion_loss_max_db is not None:
        il_limit, il_where = col.insertion_loss_max_db, f"{where}; at {w_hi:g} nm"
    else:
        il_limit = rule.max_insertion_loss_db(*counts)
        il_where = (f"{rule.source}; {counts[0]} reflectances above {rule.bins_db[0][0]:g} dB and at most {rule.bins_db[0][1]:g} dB, "
                    f"{counts[1]} above {rule.bins_db[1][0]:g} dB and at most {rule.bins_db[1][1]:g} dB, {counts[2]} above "
                    f"{rule.bins_db[1][1]:g} dB" + ("" if il_limit is not None else ": no supported maximum") + f"; at {w_hi:g} nm")
    il_max = _check("insertion_loss_max_db", "max", il_limit, il_high[w_hi], il_where)
    il_min = _check("insertion_loss_min_db", "min", col.insertion_loss_min_db, il_low[w_lo], f"{where}; at {w_lo:g} nm")
    checks += [dataclasses.replace(il_max, proven=il_max.passed or att_stated or il_limit is None),
               dataclasses.replace(il_min, proven=il_min.passed or att_stated)]
    w_dmax = max(grid, key=lambda w: disp[w][1])
    w_dmin = min(grid, key=lambda w: disp[w][0])
    pos = _check("dispersion_max_ps_per_nm", "max", col.dispersion_max_ps_per_nm, disp[w_dmax][1], f"{where}; at {w_dmax:g} nm")
    neg = _check("dispersion_min_ps_per_nm", "min", col.dispersion_min_ps_per_nm, disp[w_dmin][0], f"{where}; at {w_dmin:g} nm")
    checks += [dataclasses.replace(c, proven=c.passed or disp_stated) for c in (pos, neg)]
    notes = list(col.notes)
    if channel.dgd_max_ps is not None:
        checks.append(_check("dgd_max_ps", "max", col.dgd_max_ps, channel.dgd_max_ps, where))
    else:
        notes.append("DGD not judged: the description gives no largest DGD")
    end = min(orl, key=lambda k: orl[k])
    rl = _check("optical_return_loss_db", "min", col.orl_min_db, orl[end], f"{where}; from the {end} end")
    checks.append(dataclasses.replace(rl, proven=rl.passed or att_stated))
    if rule.form == "max_per_count" and counts[0]:
        limit = rule.max_reflectance_db(counts[0])
        why = "" if limit is not None else f": the table gives no value for {counts[0]}"
        for n, r in channel.reflectances_db:
            if r > rule.threshold_db:
                checks.append(_check("discrete_reflectance_db", "max", limit, r,
                                     f"{rule.source}; {n}, one of {counts[0]} above {rule.threshold_db:g} dB{why}"))
    checks += _cable_checks(channel, spec, grid)
    if col.dispersion_basis == "statistical" and not disp_stated:
        notes.append("the clause's dispersion limits come from a statistical link design method (ITU-T G.652 Appendix I, not "
                     "covered by LinkElf); the cable table's worst case can exceed them where the method passes: state each section's lambda_0 "
                     "and S_0 to judge the cable itself")
    if col.engineered:
        notes.append(f"column {col.label}: an engineered link")
    return CablingCheck(p.name, col, channel, grid, tuple(checks), il_high, il_low, disp, orl, counts, tuple(defaulted), tuple(notes),
                        p.value("status"))


def _cable_checks(channel: OpticalChannel, spec: FiberSpec, grid) -> list:
    """Each section's stated cable values against the fiber and cable table."""
    out = []
    for n, f in zip(channel.element_names, channel.elements):
        if not isinstance(f, FiberSection):
            continue
        if f.attenuation_db_per_km is not None:
            a = max(_attenuation(f.attenuation_db_per_km, w, n) for w in grid)
            out.append(_check("cable_attenuation_db_per_km", "max", spec.attenuation_max_db_per_km, a, f"{spec.source}; {n}"))
        if f.zero_dispersion_wavelength_nm is not None:
            lo, hi = _lambda0(f, spec)
            out.append(_check("zero_dispersion_wavelength_nm", "min", spec.zero_dispersion_wavelength_nm[0], lo, f"{spec.source}; {n}"))
            out.append(_check("zero_dispersion_wavelength_nm", "max", spec.zero_dispersion_wavelength_nm[1], hi, f"{spec.source}; {n}"))
        if f.zero_dispersion_slope_ps_per_nm2_km is not None:
            out.append(_check("dispersion_slope_ps_per_nm2_km", "max", spec.dispersion_slope_max_ps_per_nm2_km,
                              float(f.zero_dispersion_slope_ps_per_nm2_km), f"{spec.source}; {n}"))
    return out


# ------------------------------------------------------------------ the channel as blocks

def channel_blocks(channel: OpticalChannel, profile, timebase, wavelength_nm: float, *, corner: str = "max", prefix: str = "ch",
                   reflections: bool = True, phase_rad=None) -> tuple:
    """The channel as the link's optical blocks, in order (the module's notes).

    Parameters
    ----------
    channel : OpticalChannel
    profile : Profile or str
        Its fiber and cable table fills what a section does not state; the wavelength must be in its range.
    timebase : TimeBase
    wavelength_nm : float
        The lane wavelength.
    corner : {"max", "min"}, default "max"
        For a section whose lambda_0 is a range (or not stated): the range's low end (the greatest dispersion) or its high end.
    prefix : str, default "ch"
        Each block is named ``<prefix>_<element name>``; the reflections ``<prefix>_mpi``.
    reflections : bool, default True
        Whether to add the reflections' block (with two reflectances or more). Its buffer holds the longest round trip: about 5 us of
        field per 500 m of fiber.
    phase_rad : float or "carrier" or "random", optional
        Each copy's phase (:class:`~linkelf.blocks.optical.ReflectionPair`); default the profile's ``reflection_phase_rad``.

    Returns
    -------
    tuple of Block

    Raises
    ------
    ValueError
        A wavelength outside the clause's range, a fiber type it does not name, an unknown corner.

    Examples
    --------
    >>> from linkelf.core.types import TimeBase
    >>> ch = OpticalChannel((Connection(0.5, -40.0), FiberSection(500.0), Connection(0.5, -40.0)))
    >>> blocks = channel_blocks(ch, "802.3-2022-121-200GBASE-DR4", TimeBase(ui_s=1 / 26.5625e9, samples_per_ui=8), 1311.0)
    >>> [b.name for b in blocks], blocks[1].attenuation_db_per_km, blocks[3].pairs[0].reflectance2_db
    (['ch_connection0', 'ch_fiber1', 'ch_connection2', 'ch_mpi'], 0.5, -40.5)
    """
    if corner not in CORNERS:
        raise ValueError(f"corner is one of {CORNERS}, not {corner!r}")
    p = _cabling(profile)
    spec = fiber_spec(p)
    lam = float(wavelength_nm)
    _judged(channel, lam, _range(p), p)
    loss = _losses(channel, spec, lam, "high")
    n_g = float(p.value("group_index"))
    blocks = []
    for n, e in zip(channel.element_names, channel.elements):
        name = f"{prefix}_{n}"
        if isinstance(e, FiberSection):
            _check_type(e, spec, n, p.name)
            a, b = _lambda0(e, spec)
            att = spec.attenuation_max_db_per_km if e.attenuation_db_per_km is None else _attenuation(e.attenuation_db_per_km, lam, n)
            blocks.append(SingleModeFiber(name, timebase, length_m=e.length_m, attenuation_db_per_km=att,
                                          zero_dispersion_wavelength_nm=a if corner == "max" else b,
                                          zero_dispersion_slope_ps_per_nm2_km=_slope(e, spec), wavelength_nm=lam))
        elif isinstance(e, Connection):
            blocks.append(OpticalAttenuator(name, e.loss_db))
    points = [(k, e.reflectance_db) for k, e in enumerate(channel.elements)
              if not isinstance(e, FiberSection) and e.reflectance_db is not None]
    if reflections and len(points) >= 2:
        phase = p.value("reflection_phase_rad") if phase_rad is None else phase_rad
        pairs = []
        for i, (ki, ri) in enumerate(points):
            for kj, rj in points[i + 1:]:
                between = channel.elements[ki + 1:kj]
                fib = [f for f in between if isinstance(f, FiberSection)]
                d = sum(f.length_m for f in fib)
                ng = (sum(f.length_m * (n_g if f.group_index is None else float(f.group_index)) for f in fib) / d) if d > 0 else n_g
                pairs.append(ReflectionPair(ri, rj - 2.0 * sum(loss[ki + 1:kj]), d, group_index=ng, phase_rad=phase))
        blocks.append(Reflections(f"{prefix}_mpi", timebase, tuple(pairs), through_loss=False))
    return tuple(blocks)


def attach_channel(tx: Link, channel: OpticalChannel, profile, *, wavelength_nm: float | None = None, corner: str = "max",
                   prefix: str = "ch", reflections: bool = True, phase_rad=None) -> Link:
    """A transmitter's link with the channel's blocks after its last block (:func:`channel_blocks`): a new link, the transmitter's
    paths kept.

    Parameters
    ----------
    tx : Link
        Its through path ends in an optical field.
    channel, profile, corner, prefix, reflections, phase_rad
        As :func:`channel_blocks`.
    wavelength_nm : float, optional
        Default the transmitter's one source of light's.

    Raises
    ------
    LinkError
        A transmitter whose last block gives no field, that has no one wavelength, or that holds a block of a channel block's name.
    """
    last = tx.blocks[tx.through[-1]]
    if last.output_domain != "field":
        raise LinkError(f"the transmitter's last block {tx.through[-1]!r} gives {last.output_domain}: a fiber channel takes an optical field")
    tb = next(b.timebase for b in tx.blocks.values() if getattr(b, "timebase", None) is not None)
    lam = _wavelength(tx) if wavelength_nm is None else float(wavelength_nm)
    blocks = channel_blocks(channel, profile, tb, lam, corner=corner, prefix=prefix, reflections=reflections, phase_rad=phase_rad)
    taken = {b.name for b in blocks} & set(tx.blocks)
    if taken:
        raise LinkError(f"the transmitter holds blocks named as the channel's: {sorted(taken)}; give another prefix")
    return dataclasses.replace(tx, blocks={**tx.blocks, **{b.name: b for b in blocks}}, through=tuple(tx.through) + tuple(b.name for b in blocks),
                               aggressors=list(tx.aggressors), routes=list(tx.routes))


# ------------------------------------------------------------------ the link power budget

def transmitter_oma_limit_dbm(profile, tdecq_db: float | None = None, *, extinction_ratio_db: float | None = None) -> tuple[float, str]:
    """The least OMA_outer a transmit table allows at a TDECQ: the largest of its OMA_outer minimum rows that hold there and of its
    'OMA_outer minus TDECQ' minimum plus the TDECQ.

    Parameters
    ----------
    profile : Profile or str
        A TDECQ profile (:mod:`linkelf.profiles.tdecq`) or its name.
    tdecq_db : float, optional
        Default the table's largest TDECQ. For the drafts' rows in max(TECQ, TDECQ), TECQ is taken at most the TDECQ.
    extinction_ratio_db : float, optional
        Needed where a row depends on it (Clause 122, 100GBASE-DR).

    Returns
    -------
    (float, str)
        dBm, and the rows that set it.

    Examples
    --------
    >>> transmitter_oma_limit_dbm("802.3-2022-121-200GBASE-DR4")
    (-1.2, 'TDECQ 3.2 dB: OMA_outer minus TDECQ at least -4.4 dBm (IEEE Std 802.3-2022 121.7.1, Table 121-6)')
    >>> transmitter_oma_limit_dbm("P802.3dj-D3.3-180-DR1", 0.5)[0]
    -0.1
    """
    limits = tdecq_limits(profile)
    if tdecq_db is None:
        tdecq_db = min(x.value for x in limits if x.quantity == "tdecq_db" and x.bound == "max")
    x = float(tdecq_db)
    q = {"tdecq_db": x, "tdecq_or_tecq_db": x, "extinction_ratio_db": extinction_ratio_db}
    levels = []
    for lim in limits:
        if lim.bound != "min" or lim.quantity not in ("oma_outer_dbm", "oma_minus_tdecq_dbm"):
            continue
        if lim.when is not None and q.get(lim.when[0]) is None:
            raise ValueError(f"the OMA_outer limit depends on {lim.when[0]} ({lim.source}): give extinction_ratio_db")
        if not lim.applies(q):
            continue
        level = lim.level(q) + (x if lim.quantity == "oma_minus_tdecq_dbm" else 0.0)
        what = ("OMA_outer minus TDECQ at least " if lim.quantity == "oma_minus_tdecq_dbm" else "OMA_outer at least ")
        levels.append((round(level, 12), f"{what}{lim.level(q):g} dBm ({lim.source})"))
    if not levels:
        raise ValueError(f"the transmit table holds no OMA_outer minimum at TDECQ {x:g} dB")
    best = max(levels, key=lambda t: t[0])
    return best[0], f"TDECQ {x:g} dB: {best[1]}"


@dataclass(frozen=True)
class LinkBudget:
    """What :func:`run_link_budget` finds: the received OMA_outer against the receiver's level, as a margin. Informative.

    Attributes
    ----------
    profile : str
    oma_dbm : float
        The transmitter's OMA_outer.
    tdecq_db : float
    channel_insertion_loss_db : float
    received_oma_dbm : float
        ``oma_dbm - channel_insertion_loss_db``.
    receiver : str
        ``"stressed"``, ``"sensitivity"`` or ``"given"``.
    receiver_oma_dbm : float
    margin_db : float
        ``received_oma_dbm - receiver_oma_dbm``.
    illustrative_other_penalties_db : float or None
        The illustrative budget's allocation for penalties less the transmit table's largest TDECQ, plus its additional insertion
        loss allowed: what the budget sets aside beyond the eye closure (the drafts' MPI and DGD); None where the table gives none.
    sources : mapping of str to str
        ``"oma"``, ``"channel"``, ``"receiver"`` and ``"budget"``.
    informative : bool
        True: the clauses give the link power budget as illustrative, and a margin is not a requirement.
    notes : tuple of str
    """

    profile: str
    oma_dbm: float
    tdecq_db: float
    channel_insertion_loss_db: float
    received_oma_dbm: float
    receiver: str
    receiver_oma_dbm: float
    margin_db: float
    illustrative_other_penalties_db: float | None
    sources: Mapping = field(default_factory=dict)
    informative: bool = True
    notes: tuple = ()


def run_link_budget(profile, channel: OpticalChannel | None = None, *, channel_insertion_loss_db: float | None = None,
                    oma_dbm: float | None = None, tdecq_db: float | None = None, extinction_ratio_db: float | None = None,
                    receiver: str = "stressed", ecq_db: float | None = None, receiver_oma_dbm: float | None = None,
                    column: str | None = None) -> LinkBudget:
    """A link's power budget for a transmitter and a channel against the clause's receiver, as a margin (informative).

    Parameters
    ----------
    profile : str or Profile
        A TDECQ profile or its name (the same name gives the optical cabling profile and the stressed receiver profile).
    channel : OpticalChannel, optional
        Its largest insertion loss over the wavelengths judged (:func:`run_cabling_check`). Or give ``channel_insertion_loss_db``;
        with neither, the illustrative budget's channel insertion loss.
    channel_insertion_loss_db : float, optional
    oma_dbm : float, optional
        The transmitter's OMA_outer; default its limit (:func:`transmitter_oma_limit_dbm`) at ``tdecq_db``.
    tdecq_db : float, optional
        Default the transmit table's largest.
    extinction_ratio_db : float, optional
        Where the transmit table or the budget depends on it.
    receiver : {"stressed", "sensitivity"}, default "stressed"
        The stressed receiver sensitivity (``srs_oma_max_dbm``), or the receiver sensitivity at ``ecq_db`` (default the TDECQ;
        :func:`~linkelf.profiles.stressed_rx.sensitivity_limit`). Ignored with ``receiver_oma_dbm``.
    ecq_db : float, optional
    receiver_oma_dbm : float, optional
        A receiver level given (Clause 122 has no stressed receiver profile).
    column : str, optional
        The cabling and budget column (Clause 122's ER PMDs).

    Returns
    -------
    LinkBudget

    Raises
    ------
    ValueError
        Both a channel and a loss; a receiver not of :data:`RECEIVERS`; no receiver profile and no level given; a value a row needs
        missing.

    Examples
    --------
    >>> b = run_link_budget("P802.3dj-D3.3-180-DR1")
    >>> b.oma_dbm, b.channel_insertion_loss_db, b.receiver_oma_dbm, round(b.margin_db, 9), b.illustrative_other_penalties_db
    (2.4, 3.0, -0.9, 0.3, 0.3)
    """
    if channel is not None and channel_insertion_loss_db is not None:
        raise ValueError("give a channel or its insertion loss, not both")
    if receiver not in RECEIVERS:
        raise ValueError(f"receiver is one of {RECEIVERS}, not {receiver!r}")
    name = profile.name.split("+")[0] if isinstance(profile, Profile) else str(profile)
    cab = optical_cabling_profile(name)
    chk = None if channel is None else run_cabling_check(cab, channel, column=column)
    label = column if column is not None else (None if chk is None else chk.column.label)
    budget = illustrative_budget(cab)[0] if label is None else illustrative_budget(cab, label)
    sources, notes = {}, []
    limits = tdecq_limits(name)
    tdecq_max = min(x.value for x in limits if x.quantity == "tdecq_db" and x.bound == "max")
    x = tdecq_max if tdecq_db is None else float(tdecq_db)
    if oma_dbm is None:
        oma, sources["oma"] = transmitter_oma_limit_dbm(name, x, extinction_ratio_db=extinction_ratio_db)
    else:
        oma, sources["oma"] = float(oma_dbm), "given"
    if chk is not None:
        il = max(chk.insertion_loss_db.values())
        sources["channel"] = f"the channel's largest insertion loss over {chk.wavelengths_nm[0]:g} to {chk.wavelengths_nm[-1]:g} nm"
        if chk.defaulted:
            notes.append("the channel's loss takes the cable table's largest attenuation where a section states none")
    elif channel_insertion_loss_db is not None:
        il, sources["channel"] = float(channel_insertion_loss_db), "given"
    else:
        if budget.channel_insertion_loss_db is None:
            raise ValueError(f"{name}: the illustrative budget gives no channel insertion loss ({budget.reduced_loss_rule}): give a "
                             "channel or channel_insertion_loss_db")
        il, sources["channel"] = budget.channel_insertion_loss_db, f"the illustrative budget's ({budget.source})"
    if receiver_oma_dbm is not None:
        rx, kind, sources["receiver"] = float(receiver_oma_dbm), "given", "given"
    else:
        if name not in stressed_rx_catalog():
            raise ValueError(f"{name}: no stressed receiver profile (linkelf.profiles.stressed_rx) holds its receive table: give "
                             "receiver_oma_dbm")
        rxp = stressed_rx_profile(name)
        if receiver == "stressed":
            rx = float(rxp.value("srs_oma_max_dbm"))
            sources["receiver"] = (f"the stressed receiver sensitivity, at SECQ {rxp.value('secq_db'):g} dB "
                                   f"({rxp.parameters['srs_oma_max_dbm'].source})")
        else:
            e = x if ecq_db is None else float(ecq_db)
            rx = sensitivity_limit(rxp, e)
            sources["receiver"] = f"the receiver sensitivity at an eye closure of {e:g} dB ({rxp.parameters['rx_sensitivity_oma_max'].source})"
        kind = receiver
    received = oma - il
    other = None
    if budget.penalties_db is not None:
        try:
            other = round(budget.penalties(extinction_ratio_db) - tdecq_max + (budget.additional_insertion_loss_db or 0.0), 12)
        except ValueError:
            notes.append("the illustrative budget depends on the extinction ratio: give extinction_ratio_db for its allocation")
    sources["budget"] = budget.source
    notes.append("informative: the clauses give the link power budget as illustrative; a margin is not a requirement")
    return LinkBudget(name, round(oma, 12), x, round(il, 12), round(received, 12), kind, round(rx, 12), round(received - rx, 12), other,
                      sources, True, tuple(notes))
