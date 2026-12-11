"""Electrical port and channel limits: each electrical PMD clause's signaling rate ranges, effective return loss (ERL) parameters
and limits, and insertion-loss limits, as data.

One profile per clause (``profiles/data/electrical_limits.json``):

================================ ========================================= ===================== ============================== =========
name                             interfaces                                document              ERL                            status
================================ ========================================= ===================== ============================== =========
``802.3ck-2022-162-CR``          100GBASE-CR1, 200GBASE-CR2, 400GBASE-CR4  IEEE Std 802.3ck-2022 TP2, TP3, cable TP1 and TP4    published
``802.3ck-2022-163-KR``          100GBASE-KR1, 200GBASE-KR2, 400GBASE-KR4  IEEE Std 802.3ck-2022 channel TP0 and TP5            published
``P802.3dj-D3.3-178-KR``         200GBASE-KR1 to 1.6TBASE-KR8              IEEE P802.3dj D3.3    channel TP0 and TP5            draft
``P802.3dj-D3.3-179-CR``         200GBASE-CR1 to 1.6TBASE-CR8              IEEE P802.3dj D3.3    TP2, TP3, cable TP1 and TP4    draft
``802.3ck-2022-120F-C2C``        100GAUI-1, 200GAUI-2, 400GAUI-4 C2C (and  IEEE Std 802.3ck-2022 channel TP0 and TP5            published
                                 800GAUI-8, 1.6TAUI-16 C2C by the draft)
``P802.3dj-D3.3-176C-C2C``       200GAUI-1, 400GAUI-2, 800GAUI-4,          IEEE P802.3dj D3.3    channel TP0 and TP5            draft
                                 1.6TAUI-8 C2C
``P802.3dj-D3.3-176D-C2M``       -host: 200GAUI-1 to 1.6TAUI-8 C2M,        IEEE P802.3dj D3.3    host TP1a, TP4a;               draft
                                 the host; -module: the module                                   module TP4, TP1
``802.3ck-2022-120G-C2M-host``   100GAUI-1, 200GAUI-2, 400GAUI-4 C2M       IEEE Std 802.3ck-2022 output TP1a, input TP4a        published
                                 (the host)
``802.3ck-2022-120G-C2M-module`` 100GAUI-1, 200GAUI-2, 400GAUI-4 C2M       IEEE Std 802.3ck-2022 output TP4, input TP1          published
                                 (the module)
================================ ========================================= ===================== ============================== =========

A profile's parameters (:class:`~linkelf.profiles.base.Parameter`) carry their value, unit and source:

- ``reference_impedance_ohm``: the differential reference impedance of the clause's specifications (100 ohm in 802.3ck-2022,
  92.5 ohm in the draft);
- ``signaling_rate``: per side (``"transmitter"``, ``"receiver"``) the nominal rate and its tolerance in ppm, with the condition
  the clause attaches (:func:`signaling_rate_range`); where the range depends on the interface (Annex 120F's receiver: +-100 ppm
  for 100GAUI-1 to 400GAUI-4, +-50 ppm for the draft's 800GAUI-8 and 1.6TAUI-16), the side lists the interfaces of its own range
  (``default_interfaces``) and each other one's (``interfaces``), and the range is asked for by interface
  (:func:`signaling_rate_ranges` gives every one);
- ``erl``: per device (``"transmitter"`` at TP2, ``"receiver"`` at TP3, ``"channel"`` at TP0 and TP5, ``"cable_assembly"`` at
  TP1 and TP4) the clause's ERL table (T_r, beta_x, rho_x, N, N_bx, tw, and M where it gives one), the values the clause takes
  from its COM table (f_b, f_r, L, M, DER_0), the test fixture delay rule of T_fx, the limit, and for a channel or cable
  assembly the COM above which the clause waives the limit (:func:`erl_spec`, :class:`ErlSpec`; :func:`erl_limit`); where DER_0 is
  a choice of the COM table (Annex 120F's target detector error ratio, ``der0`` by option and ``der0_choice``), the spec is asked
  for with that choice;
- ``insertion_loss``: the channel's or cable assembly's insertion-loss limits, each row normative (a requirement) or not (a
  recommendation) (:func:`insertion_loss_limits`, :class:`LossLimit`); a profile may also recommend the loss of further paths
  (:func:`insertion_loss_devices`): Clause 162's, by its informative Annex 162A, the host's from TP0 to TP2 or TP3 to TP5
  with the test fixture (Equation (162A-3), ``"host"``) and the channel's from TP0 to TP5 at 26.56 GHz (Table 162A-1's ILdd_Chmax,
  28.5 dB, ``"channel"``); a path's limits are asked for by its device, the profile's own the default;
- ``insertion_loss_budget`` (Clause 162): Table 162A-1, the informative insertion loss budget at 26.56 GHz, with the
  relations of Equations (162A-4) and (162A-5) that tie its values (:func:`insertion_loss_budget`, :class:`LossBudget`);
- ``test_fixture`` (Clauses 163 and 178): the transmitter test fixture's limits, from TP0 to TP0v (802.3ck-2022 163.9.2.1;
  P802.3dj D3.3 178.9.2.2): its insertion loss at one frequency within a range, the magnitude of its insertion loss deviation over a
  band (Annex 93A.4), and its ERL at TP0v (Annex 93A.5, Tables 163-6 and 178-7) (:func:`fixture_spec`, :class:`FixtureSpec`,
  :class:`DeviationLimit`). Clause 162's are the test fixtures of 802.3ck-2022 Annex 162B, specified mated
  (162B.4): the TP2 or TP3 test fixture (162B.2) mated with the cable assembly test fixture (162B.3), their insertion loss between
  the curves of Equations (162B-3) and (162B-4) from 0.01 GHz to 50 GHz, FOM_ILD (93A.4) at most 0.15 dB over 0.05 GHz to 40 GHz,
  and their ERL (93A.5 with Table 162B-1) at least 10.3 dB; each fixture's reference insertion loss (Equations (162B-1), (162B-2) and
  (162B-5), :class:`ReferenceLoss`), a reference with no limit; which fixture each measurement uses (162B.1); and the rows not
  judged: the common-mode conversion and return losses (Equations (162B-6) to (162B-8)) and the integrated
  crosstalk noise (162B.4.6, whose methods, 110B.1.3.6 and Equations (92-44) to (92-48), are not covered by LinkElf). The draft's
  Clause 179 and Annex 176D take the test fixtures of P802.3dj D3.3 Annex 179B, specified mated (179B.4) as
  162B's are: the mated fixtures' insertion loss between Equations (179B-3) and (179B-4) from 0.01 GHz to 67 GHz, FOM_ILD at most
  0.15 dB over 0.05 GHz to 67 GHz (f_b 106.25 GHz, T_t 5 ps, f_r 0.55 f_b), and their ERL (93A.5 with Table 179B-1, 92.5 ohm)
  computed twice: at least 10.3 dB with T_fx 0.15 ns and at least 9 dB with T_fx 0 (:attr:`FixtureSpec.further_erl`); each
  fixture's reference insertion loss (Equations (179B-1), (179B-2), (179B-5)) with no limit; which fixture each measurement uses
  (179B.1, Table 179-6, 176D.6.2: the HCB is 179B.2's fixture, the MCB 179B.3's); and the rows not judged: the modal return losses
  and ERL, SCMR_CH and the common-mode conversion (179B.4.2.2, 179B.4.2.3, 179B.4.3) and the integrated
  crosstalk noise (179B.4.4, whose method, Equations (92-44) to (92-48), is not covered by LinkElf);
- ``document``, ``clause``, ``interfaces``, ``status``, ``standard``.

The KR clauses' transmitter and receiver are judged by their difference ERL through a test fixture (Annex 163A,
:mod:`linkelf.profiles.tx_characterization`), so their profiles here hold the channel's ERL and the test fixture's limits.

P802.3dj D3.3 is an unapproved draft: its profiles have status ``"draft"``. :mod:`linkelf.system.electrical_checks` runs the
checks: :func:`~linkelf.system.electrical_checks.run_erl_check`,
:func:`~linkelf.system.electrical_checks.run_insertion_loss_check` and
:func:`~linkelf.system.electrical_checks.check_signaling_rate`.

The chip-to-module annex, P802.3dj D3.3 Annex 176D, has one profile per C2M component, the host and the module, each
with its output's and input's ERL (176D.8.3.1, Tables 176D-7 and 176D-8: N of 1600 UI for the host, 800 UI for the module; T_fx twice
the test fixture's delay), its signaling rates (176D.8.1) and the reference insertion loss budget of 176D.7.1 (Figure 176D-6), which
is informative (``normative`` false): the channel between the two components is not specified (176D.7). The compliance boards of
176D.6.2 are Annex 179B's: each component's profile holds Annex 179B's ``test_fixture``, with the boards its own
measurements use (the host's the HCB, the module's the MCB).

The chip-to-chip annexes follow their KR clause: Annex 120F of 802.3ck-2022 and Annex 176C of P802.3dj D3.3, each with its
channel's ERL and recommended insertion loss and the test fixture of the test points it takes (163.9.2.1 by 120F.2; 178.9.2.2 by
176C.6.1).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import lru_cache
from importlib import resources
import json
import math
from typing import Mapping

import numpy as np

from linkelf.core.analysis.loss_fits import LossSegment, loss_limit_db
from linkelf.core.analysis.tdr import ErlSettings
from linkelf.profiles.base import Parameter, Profile, ProfileConflict

__all__ = ["ERL_DEVICES", "RATE_SIDES", "LOSS_KINDS", "T_FX_RULES", "ElectricalLimitsEntry", "ErlSpec", "RateRange", "LossLimit",
           "electrical_limits_catalog", "electrical_limits_profile", "erl_devices", "erl_spec", "erl_limit", "signaling_rate_range",
           "signaling_rate_ranges", "insertion_loss_devices", "insertion_loss_limits", "DEVIATION_READINGS", "DeviationLimit",
           "FixtureSpec", "fixture_spec", "REFERENCE_BOARDS", "ReferenceLoss", "fixture_reference", "LossBudget", "insertion_loss_budget"]

#: the devices whose ERL a clause can judge
ERL_DEVICES = ("transmitter", "receiver", "channel", "cable_assembly")
#: the sides of a signaling rate range
RATE_SIDES = ("transmitter", "receiver")
#: the kinds of insertion-loss limit
LOSS_KINDS = ("at_frequency", "curve", "fitted_at_frequency")
#: how a clause sets T_fx: its table's value, twice the test fixture's delay (less a constant), or given by the caller
T_FX_RULES = ("table", "fixture", "given")


@dataclass(frozen=True)
class ElectricalLimitsEntry:
    """One profile of the catalog."""

    name: str
    title: str
    document: str
    clause: str
    interfaces: tuple[str, ...]
    status: str                            #: "published" or "draft"


@dataclass(frozen=True)
class ErlSpec:
    """A clause's ERL of one device (:func:`erl_spec`): the numbers of Annex 93A.5 and the verdict's.

    Attributes
    ----------
    profile : str
        The profile's name (or a caller's label for a spec made by hand).
    device : str
        One of :data:`ERL_DEVICES`.
    subclause : str
    test_points : tuple of str
        Where the ERL is judged: one for a transmitter or receiver, both ends for a channel or cable assembly (port 1 of its
        S-parameters the first, port 2 the second).
    settings : ErlSettings
        Table 93A-4's values from the clause, the single-ended reference ``z_t_ohm`` half the clause's differential one; its
        ``t_fx_s`` is the table's T_fx for the rule ``"table"`` and 0 otherwise (a check sets it per end).
    t_fx_rule : str
        One of :data:`T_FX_RULES`.
    t_fx_less_s : float
        For ``"fixture"``: T_fx is twice the test fixture's delay less this.
    limit_db : float
        The least ERL allowed.
    com_exemption_db : float or None
        A channel or cable assembly whose COM is greater than this need not meet ``limit_db``; None: no waiver.
    sources : mapping of str to str
        ``table``, ``com_table``, ``t_fx``, ``limit`` and, with a waiver, ``exemption``.
    status : str
        ``"published"``, ``"draft"`` or ``"custom"``.
    """

    profile: str
    device: str
    subclause: str
    test_points: tuple
    settings: ErlSettings
    t_fx_rule: str
    t_fx_less_s: float
    limit_db: float
    com_exemption_db: float | None = None
    sources: Mapping[str, str] = field(default_factory=dict)
    status: str = "custom"

    def __post_init__(self):
        if self.t_fx_rule not in T_FX_RULES:
            raise ProfileConflict(f"T_fx's rule is one of {T_FX_RULES}, not {self.t_fx_rule!r}")
        if len(self.test_points) not in (1, 2):
            raise ProfileConflict(f"an ERL is judged at one test point or at both ends, not at {self.test_points}")


@dataclass(frozen=True)
class RateRange:
    """A clause's signaling rate range for one side (:func:`signaling_rate_range`): ``nominal_hz`` +- ``tolerance_ppm``, with its
    ``source`` and the ``condition`` the clause attaches; ``interface``, the interface it is for where the range depends on one
    (empty otherwise)."""

    profile: str
    side: str
    nominal_hz: float
    tolerance_ppm: float
    source: str
    condition: str = ""
    status: str = "published"
    interface: str = ""


@dataclass(frozen=True)
class LossLimit:
    """One insertion-loss limit of a clause (:func:`insertion_loss_limits`).

    Attributes
    ----------
    name : str
    kind : str
        ``"at_frequency"``: the measured loss at ``f_hz``; ``"curve"``: the loss at every measured frequency in the range of
        ``segments`` against them; ``"fitted_at_frequency"``: Annex 93A.3's fitted loss at ``f_hz``, fitted over ``fit``.
    bound : {"max", "min"}
    normative : bool
        True for a requirement, False for a recommendation.
    source : str
    path : str
        The clause's test points ("TP1 to TP4", "TP0d to TP5d").
    device : str
        ``"channel"`` or ``"cable_assembly"``; ``"host"`` for the host from TP0 to TP2 or TP3 to TP5 (802.3ck-2022 Annex 162A).
    f_hz : float or None
    value_db : float or mapping of str to float or None
        The limit; a mapping by cable assembly class where it depends on one.
    segments : tuple of LossSegment
    fit : tuple of float or None
        (f_min_hz, f_max_hz, max_step_hz) of Annex 93A.3.
    """

    name: str
    kind: str
    bound: str
    normative: bool
    source: str
    path: str
    device: str
    f_hz: float | None = None
    value_db: object = None
    segments: tuple = ()
    fit: tuple | None = None

    def __post_init__(self):
        if self.kind not in LOSS_KINDS:
            raise ProfileConflict(f"an insertion-loss limit's kind is one of {LOSS_KINDS}, not {self.kind!r}")
        if self.bound not in ("max", "min"):
            raise ProfileConflict(f"an insertion-loss limit's bound is 'max' or 'min', not {self.bound!r}")

    @property
    def classes(self) -> tuple:
        """The cable assembly classes the limit depends on (none: one value)."""
        return tuple(self.value_db) if isinstance(self.value_db, Mapping) else ()

    def limit_for(self, cable_class=None) -> float:
        """The limit in dB, for ``cable_class`` where it depends on one.

        Raises
        ------
        ProfileConflict
            A limit that depends on the class and none given, or a class it does not have.
        """
        if not self.classes:
            return float(self.value_db)
        if cable_class is None:
            raise ProfileConflict(f"{self.name} depends on the cable assembly class: give cable_class, one of {list(self.classes)}")
        if cable_class not in self.value_db:
            raise ProfileConflict(f"{self.name}: no cable assembly class {cable_class!r}; the clause has {list(self.classes)}")
        return float(self.value_db[cable_class])


@lru_cache(maxsize=1)
def _data() -> dict:
    text = resources.files("linkelf.profiles").joinpath("data", "electrical_limits.json").read_text(encoding="utf-8")
    return json.loads(text)


def _segments(rows) -> tuple:
    """A curve's pieces as :class:`~linkelf.core.analysis.loss_fits.LossSegment`: each piece's four coefficients (a0, a1, a2, a4) as
    the data gives them, multiplied by its ``scale`` where the equation writes one before its brackets (Equations (162B-1), (162B-2)
    and (162B-4) of IEEE Std 802.3ck-2022)."""
    out = []
    for s in rows:
        c = tuple(float(x) for x in s["coeffs"])
        if "scale" in s:
            c = tuple(float(s["scale"]) * x for x in c)
        out.append(LossSegment(float(s["f_ghz"][0]), float(s["f_ghz"][1]), c, bool(s["closed"][0]), bool(s["closed"][1])))
    return tuple(out)


def _freeze(v):
    """A JSON value as a profile holds it: lists as tuples, so a profile's values do not change under it."""
    if isinstance(v, list):
        return tuple(_freeze(x) for x in v)
    if isinstance(v, dict):
        return {k: _freeze(x) for k, x in v.items()}
    return v


def electrical_limits_catalog() -> dict[str, ElectricalLimitsEntry]:
    """Every electrical limits profile, by name.

    Examples
    --------
    >>> c = electrical_limits_catalog()
    >>> sorted(c)[:5], c["P802.3dj-D3.3-179-CR"].status, c["802.3ck-2022-120F-C2C"].clause
    (['802.3ck-2022-120F-C2C', '802.3ck-2022-120G-C2M-host', '802.3ck-2022-120G-C2M-module', '802.3ck-2022-162-CR', '802.3ck-2022-163-KR'], 'draft', '120F')
    """
    return {p["name"]: ElectricalLimitsEntry(p["name"], p["title"], p["document"], p["clause"], tuple(p["interfaces"]), p["status"])
            for p in _data()["profiles"]}


def electrical_limits_profile(name: str) -> Profile:
    """The profile ``name``: a standard profile whose parameters carry the clause's values and their sources.

    Parameters
    ----------
    name : str
        A name of :func:`electrical_limits_catalog`.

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
    >>> p = electrical_limits_profile("802.3ck-2022-162-CR")
    >>> p.value("reference_impedance_ohm"), p.value("signaling_rate")["receiver"]["tolerance_ppm"], sorted(p.value("erl"))
    (100.0, 100, ['cable_assembly', 'receiver', 'transmitter'])
    """
    entries = {p["name"]: p for p in _data()["profiles"]}
    if name not in entries:
        raise KeyError(f"no electrical limits profile {name!r}; the catalog has {sorted(entries)}")
    e = entries[name]
    params: dict[str, Parameter] = {k: Parameter(k, _freeze(v["value"]), v.get("unit", ""), v["source"]) for k, v in e["values"].items()}
    where = f"{e['document']} Clause {e['clause']}"
    for k in ("document", "clause", "status"):
        params[k] = Parameter(k, e[k], "", where)
    params["interfaces"] = Parameter("interfaces", tuple(e["interfaces"]), "", where)
    params["standard"] = Parameter("standard", where + (" (unapproved draft)" if e["status"] == "draft" else ""), "", where)
    return Profile(name, "standard", params)


def _profile(profile) -> Profile:
    p = electrical_limits_profile(profile) if isinstance(profile, str) else profile
    if not isinstance(p, Profile) or "erl" not in p.parameters or "signaling_rate" not in p.parameters:
        raise ProfileConflict("give an electrical limits profile (linkelf.profiles.electrical_limits) or its name")
    return p


def erl_devices(profile) -> tuple[str, ...]:
    """The devices whose ERL a profile judges, in :data:`ERL_DEVICES`' order.

    Examples
    --------
    >>> erl_devices("802.3ck-2022-163-KR"), erl_devices("P802.3dj-D3.3-179-CR")
    (('channel',), ('transmitter', 'receiver', 'cable_assembly'))
    """
    have = _profile(profile).value("erl")
    return tuple(d for d in ERL_DEVICES if d in have)


def erl_spec(profile, device: str, *, choices: Mapping | None = None) -> ErlSpec:
    """A clause's ERL of one device: the parameters of Annex 93A.5 from the clause's ERL table and COM table, the reference
    impedance, the rule of T_fx, the limit and any waiver.

    Parameters
    ----------
    profile : Profile or str
        An electrical limits profile.
    device : str
        One of :func:`erl_devices`.
    choices : mapping, optional
        Where the clause's DER_0 is a choice of its COM table (Annex 120F's ``der_case``,
        :func:`linkelf.profiles.com_tables.infer_choice`): ``{"der_case": "Case 1"}`` or ``"Case 2"``.

    Returns
    -------
    ErlSpec

    Raises
    ------
    ProfileConflict
        A device the clause has no ERL table for (a KR transmitter or receiver: judged by its difference ERL, Annex 163A); a DER_0
        that depends on a choice not given, or an option the clause does not have.

    Examples
    --------
    >>> s = erl_spec("P802.3dj-D3.3-179-CR", "cable_assembly")
    >>> s.test_points, s.settings.n_ui, s.settings.z_t_ohm, round(s.settings.f_r_hz / 1e9, 6), s.limit_db, s.com_exemption_db
    (('TP1', 'TP4'), 9000, 46.25, 58.4375, 8.25, 4.0)
    >>> s = erl_spec("802.3ck-2022-162-CR", "transmitter")
    >>> s.settings.n_ui, round(s.settings.t_r_s * 1e12, 9), round(s.t_fx_less_s * 1e9, 12), s.limit_db
    (800, 10.0, 0.2, 7.3)
    >>> [erl_spec("802.3ck-2022-120F-C2C", "channel", choices={"der_case": c}).settings.der0 for c in ("Case 1", "Case 2")]
    [1e-05, 6.7e-06]
    """
    p = _profile(profile)
    erl = p.value("erl")
    if device not in erl:
        why = ("; the KR transmitter and receiver are judged by their difference ERL (Annex 163A, "
               "linkelf.profiles.tx_characterization)" if device in ("transmitter", "receiver") else "")
        raise ProfileConflict(f"{p.name}: no ERL table for the {device}; the clause has {list(erl_devices(p))}{why}")
    e = erl[device]
    baud = float(e["baud_gbd"]) * 1e9
    t = e["t_fx"]
    rule = t["rule"]
    t_fx_table = float(t.get("value_ns", 0.0)) * 1e-9 if rule == "table" else 0.0
    der0 = e["der0"]
    com_table = e["com_table"]
    if isinstance(der0, Mapping):
        name = e["der0_choice"]
        option = dict(choices or {}).get(name)
        if option is None:
            raise ProfileConflict(f"{p.name}: the {device}'s DER_0 depends on the COM table's {name} ({sorted(der0)}): give "
                                  f"choices={{{name!r}: ...}} (linkelf.profiles.com_tables.infer_choice)")
        if option not in der0:
            raise ProfileConflict(f"{p.name}: {name} is one of {sorted(der0)}, not {option!r}")
        der0 = der0[option]
        com_table = f"{com_table} [{name} {option}]"
    settings = ErlSettings(baud, int(e["samples_per_ui"]), float(e["t_r_ns"]) * 1e-9, float(e["f_r_baud"]) * baud, int(e["n_ui"]),
                           int(e["n_bx"]), float(e["rho_x"]), float(e["beta_x_ghz"]), t_fx_table, bool(e["tukey"]), int(e["n_levels"]),
                           float(der0), float(p.value("reference_impedance_ohm")) / 2)
    sources = {"table": e["table"], "com_table": com_table, "t_fx": t["source"], "limit": e["limit_source"],
               "reference_impedance": p.parameters["reference_impedance_ohm"].source}
    if e.get("com_exemption_db") is not None:
        sources["exemption"] = e["exemption_source"]
    return ErlSpec(p.name, device, e["subclause"], tuple(e["test_points"]), settings, rule, float(t.get("less_ns", 0.0)) * 1e-9,
                   float(e["limit_db"]), None if e.get("com_exemption_db") is None else float(e["com_exemption_db"]), sources,
                   p.value("status"))


def erl_limit(profile, device: str) -> tuple[float, tuple, str]:
    """A clause's ERL limit of one device, with no choice needed: ``(limit_db, test_points, source)``.

    Examples
    --------
    >>> erl_limit("802.3ck-2022-120F-C2C", "channel")
    (9.7, ('TP0', 'TP5'), 'IEEE Std 802.3ck-2022 120F.4.3, Table 120F-7 (minimum, at TP0 and at TP5)')
    """
    p = _profile(profile)
    erl = p.value("erl")
    if device not in erl:
        raise ProfileConflict(f"{p.name}: no ERL table for the {device}; the clause has {list(erl_devices(p))}")
    e = erl[device]
    return float(e["limit_db"]), tuple(e["test_points"]), e["limit_source"]


def _rate(p: Profile, side: str, r: Mapping, interface: str, over: Mapping | None) -> RateRange:
    tol = float((over or {}).get("tolerance_ppm", r["tolerance_ppm"]))
    return RateRange(p.name, side, float(r["nominal_gbd"]) * 1e9, tol, (over or {}).get("source", r["source"]), r.get("condition", ""),
                     (over or {}).get("status", p.value("status")), interface)


def signaling_rate_range(profile, side: str, interface: str | None = None) -> RateRange:
    """A clause's signaling rate range for the transmitter or the receiver.

    Parameters
    ----------
    profile : Profile or str
    side : {"transmitter", "receiver"}
    interface : str, optional
        Where the range depends on the interface (Annex 120F's receiver): one of the profile's interfaces. Elsewhere, an interface
        of the profile, or None.

    Raises
    ------
    ProfileConflict
        A side other than :data:`RATE_SIDES`; a range that depends on the interface and none given; an interface the profile does
        not have.

    Examples
    --------
    >>> r = signaling_rate_range("802.3ck-2022-163-KR", "receiver")
    >>> r.nominal_hz, r.tolerance_ppm, r.source
    (53125000000.0, 100.0, 'IEEE Std 802.3ck-2022 163.9.3.1, Table 163-8')
    >>> [signaling_rate_range("802.3ck-2022-120F-C2C", "receiver", i).tolerance_ppm for i in ("100GAUI-1 C2C", "800GAUI-8 C2C")]
    [100.0, 50.0]
    """
    p = _profile(profile)
    if side not in RATE_SIDES:
        raise ProfileConflict(f"a signaling rate range is the {RATE_SIDES[0]}'s or the {RATE_SIDES[1]}'s, not {side!r}")
    r = p.value("signaling_rate")[side]
    known = tuple(p.value("interfaces"))
    if interface is not None and interface not in known:
        raise ProfileConflict(f"{p.name}: no interface {interface!r}; the profile has {list(known)}")
    by = r.get("interfaces")
    if not by:
        return _rate(p, side, r, interface or "", None)
    if interface is None:
        raise ProfileConflict(f"{p.name}: the {side}'s signaling rate range depends on the interface: give interface, one of {list(known)}")
    return _rate(p, side, r, interface, by.get(interface))


def signaling_rate_ranges(profile, side: str) -> tuple[RateRange, ...]:
    """Every signaling rate range of a side: one where the range is the clause's for all its interfaces, else one per interface.

    Examples
    --------
    >>> [(r.interface, r.tolerance_ppm) for r in signaling_rate_ranges("802.3ck-2022-120F-C2C", "receiver")][-2:]
    [('800GAUI-8 C2C', 50.0), ('1.6TAUI-16 C2C', 50.0)]
    >>> len(signaling_rate_ranges("802.3ck-2022-163-KR", "receiver"))
    1
    """
    p = _profile(profile)
    if side not in RATE_SIDES:
        raise ProfileConflict(f"a signaling rate range is the {RATE_SIDES[0]}'s or the {RATE_SIDES[1]}'s, not {side!r}")
    r = p.value("signaling_rate")[side]
    if not r.get("interfaces"):
        return (signaling_rate_range(p, side),)
    return tuple(signaling_rate_range(p, side, i) for i in p.value("interfaces"))


def insertion_loss_devices(profile) -> tuple[str, ...]:
    """The paths a profile states insertion-loss limits for, by device: its own first (the channel or cable assembly its clause
    specifies), then any further path it recommends a loss for (802.3ck-2022 Annex 162A, the host from TP0 to TP2 or TP3 to
    TP5, ``"host"``, and the channel from TP0 to TP5, ``"channel"``, beside Clause 162's cable assembly).

    Examples
    --------
    >>> insertion_loss_devices("802.3ck-2022-162-CR"), insertion_loss_devices("802.3ck-2022-163-KR")
    (('cable_assembly', 'host', 'channel'), ('channel',))
    """
    il = _profile(profile).value("insertion_loss")
    return (il["device"], *(x["device"] for x in il.get("further", ())))


def insertion_loss_limits(profile, *, device: str | None = None) -> tuple[LossLimit, ...]:
    """A clause's insertion-loss limits on its channel or cable assembly, in the table's order; with ``device``, those of that path
    (:func:`insertion_loss_devices`; default the profile's own).

    Examples
    --------
    >>> [(x.name, x.kind, x.bound, x.normative) for x in insertion_loss_limits("802.3ck-2022-163-KR")]
    [('il_26p56_max', 'at_frequency', 'max', False), ('il_max_curve', 'curve', 'max', False)]
    >>> x = insertion_loss_limits("P802.3dj-D3.3-179-CR")[0]
    >>> x.classes, x.limit_for("CA-C"), x.fit
    (('CA-A', 'CA-B', 'CA-C', 'CA-D'), 29.0, (10000000.0, 67000000000.0, 10000000.0))
    >>> [(x.name, x.path, x.normative) for x in insertion_loss_limits("802.3ck-2022-162-CR", device="channel")]
    [('il_channel_26p56_max', 'TP0 to TP5', False)]
    """
    p = _profile(profile)
    il = p.value("insertion_loss")
    if device is not None and device != il["device"]:
        il = next((x for x in il.get("further", ()) if x["device"] == device), None)
        if il is None:
            raise ProfileConflict(f"{p.name} states no insertion loss of a {device!r}: its paths are {list(insertion_loss_devices(p))}")
    out = []
    for r in il["rows"]:
        segs = _segments(r.get("segments", ()))
        fit = r.get("fit")
        fit = None if fit is None else (float(fit["f_min_ghz"]) * 1e9, float(fit["f_max_ghz"]) * 1e9, float(fit["max_step_ghz"]) * 1e9)
        out.append(LossLimit(r["name"], r["kind"], r["bound"], bool(r["normative"]), r["source"], il["path"], il["device"],
                             None if r.get("f_ghz") is None else float(r["f_ghz"]) * 1e9, r.get("value_db"), segs, fit))
    return tuple(out)


# ------------------------------------------------------------------ the transmitter test fixture

#: how the bound on the insertion loss deviation may be read: the magnitude at every frequency of the band, or the figure of merit
#: FOM_ILD of Annex 93A.4, Equation (93A-56), with its weights of Equation (93A-57)
DEVIATION_READINGS = ("per_frequency", "fom_ild")


@dataclass(frozen=True)
class DeviationLimit:
    """A bound on a test fixture's insertion loss deviation (Annex 93A.4).

    Attributes
    ----------
    max_db : float
    f_min_hz, f_max_hz : float
        The band the bound holds on, and the fit of 93A.3 is taken over.
    max_step_hz : float
        The largest frequency step the fit takes (``inf``: any uniform step).
    t_t_s, f_b_hz, f_r_hz : float
        T_t (its 3 dB frequency f_t = 0.2365 / T_t), f_b and f_r of Equation (93A-57), the weights of FOM_ILD.
    reading : str or None
        One of :data:`DEVIATION_READINGS`, or None where the reading is open (the check judges only what both agree on).
    sources : mapping of str to str
        ``limit``, ``fit``, ``reading``.
    """

    max_db: float
    f_min_hz: float
    f_max_hz: float
    max_step_hz: float
    t_t_s: float
    f_b_hz: float
    f_r_hz: float
    reading: str | None
    sources: Mapping[str, str] = field(default_factory=dict)

    def __post_init__(self):
        if self.reading is not None and self.reading not in DEVIATION_READINGS:
            raise ProfileConflict(f"a deviation's reading is one of {DEVIATION_READINGS} or None, not {self.reading!r}")
        if not 0 <= self.f_min_hz < self.f_max_hz:
            raise ProfileConflict("a deviation's band runs from 0 Hz or more up to a higher frequency")


#: the test fixtures a reference insertion loss is for (802.3ck-2022 Annex 162B, P802.3dj D3.3 Annex 179B): the TP2 or TP3 test
#: fixture (162B.2, 179B.2, the host compliance board), the cable assembly test fixture (162B.3, 179B.3, the module compliance board),
#: and the two mated (162B.4, 179B.4)
REFERENCE_BOARDS = ("tp2_tp3", "cable_assembly", "mated")


@dataclass(frozen=True)
class ReferenceLoss:
    """A test fixture's reference insertion loss: a curve the clause gives with no limit, the effects of an actual fixture's difference
    from it to be accounted for in the measurements (802.3ck-2022 162B.2.1, 162B.3.1; P802.3dj D3.3 179B.2.1, 179B.3.1), or the mated
    fixtures' reference between their limits (162B.4.1, 179B.4.1). A check reports the difference from it, never judges it.

    Attributes
    ----------
    board : str
        One of :data:`REFERENCE_BOARDS`.
    name, what, equation, subclause : str
        Its symbol, what it is in words, its equation (``"(162B-1)"``) and the subclause that gives it.
    segments : tuple of LossSegment
        The curve (f in GHz, dB), over the range the equation states (or, where it states none, the range the profile's source reads).
    at_hz : float
        The frequency the difference is also reported at: where the text states the mated reference (26.56 GHz by 162B.1, 53.125 GHz
        by 179B.1).
    stated_at_db : float or None
        The value the text states at ``at_hz`` (162B.1: 6.6 dB for the mated fixtures; 179B.1: 9.75 dB, which is Equation (179B-3)'s
        maximum there, 1 dB above Equation (179B-5)), where it states one.
    sources : mapping of str to str
        ``curve`` and, with a stated value, ``stated``; with ``derived_from_mated``, ``derived``.
    derived_from_mated : bool
        Whether the clause derives an actual fixture's loss as the mated pair's less the other fixture's (179B.3.1: the cable assembly
        test fixture's is the loss measured with a TP2 or TP3 test fixture less that fixture's own); a check given the TP2 or TP3
        fixture alone then reports this board's difference from its reference by that rule.
    """

    board: str
    name: str
    what: str
    equation: str
    subclause: str
    segments: tuple
    at_hz: float
    stated_at_db: float | None = None
    sources: Mapping[str, str] = field(default_factory=dict)
    derived_from_mated: bool = False

    def __post_init__(self):
        if self.board not in REFERENCE_BOARDS:
            raise ProfileConflict(f"a reference insertion loss is one of the {REFERENCE_BOARDS} fixtures', not {self.board!r}")

    @property
    def f_lo_hz(self) -> float:
        return float(self.segments[0].f_lo_ghz) * 1e9

    @property
    def f_hi_hz(self) -> float:
        return float(self.segments[-1].f_hi_ghz) * 1e9

    def loss_db(self, f_hz):
        """The reference insertion loss at ``f_hz`` (dB; NaN outside the equation's range)."""
        return loss_limit_db(np.asarray(f_hz, dtype=float) / 1e9, self.segments)


@dataclass(frozen=True)
class FixtureSpec:
    """A clause's transmitter test fixture limits (:func:`fixture_spec`).

    Attributes
    ----------
    profile, subclause : str
    path : str
        "TP0 to TP0v": port 1 of the fixture's S-parameters at TP0 (the device), port 2 at TP0v (the test connector). The mated test
        fixtures of Annexes 162B and 179B: port 1 at the TP2 or TP3 test fixture's test connector, port 2 at the cable assembly test
        fixture's.
    test_point : str
        Where the ERL is judged, "TP0v"; for the mated fixtures both test connectors (:attr:`mated`).
    loss : tuple of LossLimit
        The insertion loss at one frequency (kind ``"at_frequency"``) or over a band (kind ``"curve"``, the mated fixtures), each a
        requirement.
    deviation : DeviationLimit
    erl : ErlSpec
        Its device ``"test_fixture"``; at TP0v, or at both ends of the mated fixtures. Its reference impedance is the ERL's own where
        the clause sets one apart (179B.4.2.1: 92.5 ohm, independent of the S-parameter data's), else the fixture's.
    z_t_ohm : float
        The single-ended reference impedance the fixture's S-parameters are judged in: half the differential one the fixture's own
        subclause gives (179B.1.1: 92.5 ohm), else the clause's.
    not_judged : tuple of mapping
        The parts of the subclause the check leaves out, each with ``subclause``, ``what``, ``why`` and, where the profile gives
        them, ``standing`` (``"not covered"`` or ``"text needed"``, as a compliance row's) and the ``limit`` as data.
    recommendations : tuple of mapping
        Recommendations with no number, reported and never judged.
    source : str
    status : str
    references : tuple of ReferenceLoss
        The fixtures' reference insertion losses (Clause 162: Equations (162B-1), (162B-2) and (162B-5); Clause 179 and Annex 176D:
        Equations (179B-1), (179B-2) and (179B-5)); none elsewhere.
    uses : tuple of mapping
        Which fixture each measurement is made with: ``measurement``, ``board`` (``"tp2_tp3"`` or ``"cable_assembly"``) and
        ``source`` (802.3ck-2022 162B.1; P802.3dj D3.3 179B.1, Table 179-6, 176D.6.2).
    further_erl : tuple of ErlSpec
        The ERL computed again on the same ends with another T_fx and limit, each judged (179B.4.2.1: at least 9 dB with T_fx 0, beside
        :attr:`erl`'s 10.3 dB with T_fx 0.15 ns); none elsewhere.
    """

    profile: str
    subclause: str
    path: str
    test_point: str
    loss: tuple
    deviation: DeviationLimit
    erl: ErlSpec
    z_t_ohm: float
    not_judged: tuple = ()
    recommendations: tuple = ()
    source: str = ""
    status: str = "published"
    references: tuple = ()
    uses: tuple = ()
    further_erl: tuple = ()

    @property
    def mated(self) -> bool:
        """Whether the fixtures are judged mated, their ERL at both ends (802.3ck-2022 162B.4)."""
        return len(self.erl.test_points) == 2

    def reference(self, board: str) -> ReferenceLoss:
        """The reference insertion loss of ``board`` (one of :data:`REFERENCE_BOARDS`).

        Raises
        ------
        ProfileConflict
            A board the clause gives no reference for (every board outside Annexes 162B and 179B).
        """
        for r in self.references:
            if r.board == board:
                return r
        raise ProfileConflict(f"{self.profile}: no reference insertion loss for the {board!r} fixture; the clause gives "
                              f"{[r.board for r in self.references] or 'none'}")


def fixture_spec(profile) -> FixtureSpec:
    """A clause's transmitter test fixture limits: the insertion loss at a frequency, the insertion loss deviation over a band and
    the ERL at TP0v (802.3ck-2022 163.9.2.1 with Tables 163-6 and 163-11; P802.3dj D3.3 178.9.2.2 with Tables 178-7 and 178-15).

    For 802.3ck-2022 Clause 162 the limits are those of the mated test fixtures of Annex 162B (162B.4): the insertion loss between
    Equations (162B-3) and (162B-4), FOM_ILD, and the ERL by Table 162B-1 at both test connectors; with the fixtures' reference
    insertion losses (Equations (162B-1), (162B-2) and (162B-5)) and which fixture each measurement uses (162B.1). For P802.3dj D3.3
    Clause 179 and Annex 176D's host and module (by 176D.6.2) they are those of Annex 179B's mated test fixtures (179B.4): the loss
    between Equations (179B-3) and (179B-4), FOM_ILD, and the ERL by Table 179B-1 at 92.5 ohm, at least 10.3 dB with T_fx 0.15 ns and
    at least 9 dB with T_fx 0 (:attr:`FixtureSpec.further_erl`); the references of Equations (179B-1), (179B-2) and (179B-5).

    Raises
    ------
    ProfileConflict
        A profile with no test fixture limits.

    Examples
    --------
    >>> s = fixture_spec("802.3ck-2022-163-KR")
    >>> [(x.bound, x.f_hz / 1e9, x.value_db) for x in s.loss], s.deviation.max_db, s.deviation.f_max_hz / 1e9, s.deviation.reading
    ([('min', 26.56, 1.7), ('max', 26.56, 5.0)], 0.2, 26.56, None)
    >>> s.erl.test_points, s.erl.settings.n_ui, s.erl.settings.n_bx, s.erl.limit_db, s.z_t_ohm
    (('TP0v',), 200, 0, 15.0, 50.0)
    >>> fixture_spec("P802.3dj-D3.3-178-KR").erl.settings.z_t_ohm
    46.25
    >>> m = fixture_spec("802.3ck-2022-162-CR")
    >>> [(x.kind, x.bound) for x in m.loss], m.deviation.max_db, m.deviation.reading, m.erl.limit_db, m.erl.test_points, m.mated
    ([('curve', 'max'), ('curve', 'min')], 0.15, 'fom_ild', 10.3, ('HCB test connector', 'MCB test connector'), True)
    >>> r = m.reference("mated")
    >>> r.equation, round(float(r.loss_db(26.56e9)), 3), r.stated_at_db
    ('(162B-5)', 6.604, 6.6)
    >>> b = fixture_spec("P802.3dj-D3.3-179-CR")
    >>> [(x.bound, x.segments[-1].f_hi_ghz) for x in b.loss], b.deviation.f_max_hz / 1e9, b.erl.settings.z_t_ohm
    ([('max', 67.0), ('min', 67.0)], 67.0, 46.25)
    >>> [(round(x.settings.t_fx_s * 1e9, 9), x.limit_db) for x in (b.erl, *b.further_erl)]
    [(0.15, 10.3), (0.0, 9.0)]
    >>> round(float(b.reference("mated").loss_db(53.125e9)), 3), b.reference("mated").stated_at_db
    (8.749, 9.75)
    """
    p = _profile(profile)
    if "test_fixture" not in p.parameters or p.value("test_fixture") is None:
        raise ProfileConflict(f"{p.name}: no test fixture limits")
    t = p.value("test_fixture")
    z_t = float(t.get("reference_impedance_ohm", p.value("reference_impedance_ohm"))) / 2
    z_source = t.get("reference_impedance_source") or p.parameters["reference_impedance_ohm"].source
    rows = []
    for r in t["insertion_loss"]:
        if r["kind"] == "curve":                         # the mated fixtures: Equations (162B-3) and (162B-4), (179B-3) and (179B-4)
            rows.append(LossLimit(r["name"], r["kind"], r["bound"], bool(r["normative"]), r["source"], t["path"], "test_fixture",
                                  segments=_segments(r["segments"])))
            continue
        if r["kind"] != "at_frequency":
            raise ProfileConflict(f"{p.name}: a test fixture's insertion-loss row is at one frequency or a curve, not {r['kind']!r}")
        rows.append(LossLimit(r["name"], r["kind"], r["bound"], bool(r["normative"]), r["source"], t["path"], "test_fixture",
                              float(r["f_ghz"]) * 1e9, r["value_db"]))
    d = t["deviation"]
    step = d.get("max_step_ghz")
    dev = DeviationLimit(float(d["max_db"]), float(d["f_min_ghz"]) * 1e9, float(d["f_max_ghz"]) * 1e9,
                         math.inf if step is None else float(step) * 1e9, float(d["t_t_ns"]) * 1e-9, float(d["baud_gbd"]) * 1e9,
                         float(d["f_r_baud"]) * float(d["baud_gbd"]) * 1e9, d.get("reading"),
                         {"limit": d["source"], "fit": d["fit_source"], "reading": d["reading_source"]})
    e = t["erl"]
    baud = float(e["baud_gbd"]) * 1e9
    z_erl = float(e["reference_impedance_ohm"]) / 2 if e.get("reference_impedance_ohm") is not None else z_t

    def erl_of(tf, limit_db, limit_source):
        if tf["rule"] != "table":
            raise ProfileConflict(f"{p.name}: the test fixture's T_fx is its table's value, not the rule {tf['rule']!r}")
        settings = ErlSettings(baud, int(e["samples_per_ui"]), float(e["t_r_ns"]) * 1e-9, float(e["f_r_baud"]) * baud, int(e["n_ui"]),
                               int(e["n_bx"]), float(e["rho_x"]), float(e["beta_x_ghz"]), float(tf.get("value_ns", 0.0)) * 1e-9,
                               bool(e["tukey"]), int(e["n_levels"]), float(e["der0"]), z_erl)
        sources = {"table": e["table"], "com_table": e["com_table"], "t_fx": tf["source"], "limit": limit_source,
                   "reference_impedance": e.get("reference_impedance_source") or z_source}
        if e.get("ends_source"):
            sources["ends"] = e["ends_source"]
        return ErlSpec(p.name, "test_fixture", e["subclause"], tuple(e["test_points"]), settings, "table", 0.0, float(limit_db), None,
                       sources, p.value("status"))

    erl = erl_of(e["t_fx"], e["limit_db"], e["limit_source"])
    further = tuple(erl_of(x["t_fx"], x["limit_db"], x["limit_source"]) for x in e.get("further", ()))
    refs = []
    for r in t.get("references", ()):
        src = {"curve": r["source"]}
        if r.get("stated_source"):
            src["stated"] = r["stated_source"]
        if r.get("derived_source"):
            src["derived"] = r["derived_source"]
        refs.append(ReferenceLoss(r["board"], r["name"], r["what"], r["equation"], r["subclause"], _segments(r["segments"]),
                                  float(r["at_ghz"]) * 1e9, None if r.get("stated_at_db") is None else float(r["stated_at_db"]), src,
                                  bool(r.get("derived_from_mated", False))))
    if any(r.derived_from_mated and r.board != "cable_assembly" for r in refs):
        raise ProfileConflict(f"{p.name}: only the cable assembly test fixture's loss is derived from the mated pair's (179B.3.1)")
    uses = tuple(dict(x) for x in t.get("uses", ()))
    for u in uses:
        if u["board"] not in REFERENCE_BOARDS[:2]:
            raise ProfileConflict(f"{p.name}: a measurement is made with one of the {REFERENCE_BOARDS[:2]} fixtures, not {u['board']!r}")
    return FixtureSpec(p.name, t["subclause"], t["path"], t["test_point"], tuple(rows), dev, erl, z_t,
                       tuple(dict(x) for x in t.get("not_judged", ())), tuple(dict(x) for x in t.get("recommendations", ())),
                       p.parameters["test_fixture"].source, p.value("status"), tuple(refs), uses, further)


def fixture_reference(profile, board: str) -> ReferenceLoss:
    """A test fixture's reference insertion loss (:class:`ReferenceLoss`): the TP2 or TP3 test fixture's (``"tp2_tp3"``, 802.3ck-2022
    162B.2.1, Equation (162B-1)), the cable assembly test fixture's (``"cable_assembly"``, 162B.3.1, Equation (162B-2)) or the mated
    fixtures' (``"mated"``, 162B.4.1, Equation (162B-5), 6.6 dB at 26.56 GHz by 162B.1); for the draft's Clause 179 and Annex 176D,
    Equations (179B-1), (179B-2) and (179B-5) of P802.3dj D3.3 179B.2.1, 179B.3.1 and 179B.4.1, read at 53.125 GHz.

    Raises
    ------
    ProfileConflict
        A profile with no test fixture limits, or none for that board.

    Examples
    --------
    >>> [round(float(fixture_reference("802.3ck-2022-162-CR", b).loss_db(26.56e9)), 4) for b in ("tp2_tp3", "cable_assembly", "mated")]
    [2.5088, 2.3009, 6.6038]
    >>> [round(float(fixture_reference("P802.3dj-D3.3-179-CR", b).loss_db(53.125e9)), 4) for b in ("tp2_tp3", "cable_assembly", "mated")]
    [3.7997, 4.95, 8.7495]
    """
    return fixture_spec(profile).reference(board)


# ------------------------------------------------------------------ the insertion loss budget (802.3ck-2022 Annex 162A)

@dataclass(frozen=True)
class LossBudget:
    """A clause's insertion loss budget at one frequency (:func:`insertion_loss_budget`), informative: ``table`` with its ``subclause``,
    ``page``, the ``file`` and its ``file_page`` it was read from; ``f_hz``; ``values`` (each parameter's value in dB, as printed in ``printed``);
    ``relations`` (each equation that ties a value to others: ``equation``, ``result``, ``terms`` as (parameter, multiplier),
    ``source``); ``equations`` (the equation each parameter is read from at ``f_hz``); ``source``."""

    profile: str
    table: str
    subclause: str
    page: int
    file: str
    file_page: int
    f_hz: float
    values: Mapping
    printed: tuple
    relations: tuple
    equations: Mapping
    source: str

    def relation_db(self, equation: str) -> tuple[float, float]:
        """``(stated, by its terms)``: a relation's result as the table states it, and as its terms give it."""
        r = next((x for x in self.relations if x["equation"] == equation), None)
        if r is None:
            raise KeyError(f"{self.table} has no relation {equation}; it has {[x['equation'] for x in self.relations]}")
        return float(self.values[r["result"]]), float(sum(self.values[k] * m for k, m in r["terms"]))


def insertion_loss_budget(profile) -> LossBudget:
    """A clause's informative insertion loss budget: 802.3ck-2022 Table 162A-1, the CR channel's losses at 26.56 GHz (162A.5), and
    the relations of Equations (162A-4) and (162A-5) that tie them.

    Raises
    ------
    ProfileConflict
        A profile with no budget.

    Examples
    --------
    >>> b = insertion_loss_budget("802.3ck-2022-162-CR")
    >>> b.values["ILdd_Chmax"], b.relation_db("(162A-4)"), b.relation_db("(162A-5)")
    (28.5, (28.5, 28.5), (19.75, 19.75))
    """
    p = _profile(profile)
    if "insertion_loss_budget" not in p.parameters:
        raise ProfileConflict(f"{p.name} states no insertion loss budget")
    b = p.value("insertion_loss_budget")
    values = {r[0]: float(r[1]) for r in b["rows"]}
    return LossBudget(p.name, b["table"], b["subclause"], int(b["page"]), b["file"], int(b["file_page"]), float(b["f_ghz"]) * 1e9, values,
                      tuple(tuple(r) for r in b["rows"]), tuple(dict(x) for x in b["relations"]), dict(b["equations"]),
                      p.parameters["insertion_loss_budget"].source)
