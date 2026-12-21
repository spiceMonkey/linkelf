"""Stressed receiver profiles: the receive tables of IEEE 802.3's single-mode PAM4 PMDs, the conditions of their stressed receiver
conformance test signal and the error ratio their receivers are judged against, as data.

One profile per receive-table column (``profiles/data/stressed_rx.json``), named as the TDECQ profile of the same column
(:mod:`linkelf.profiles.tdecq`), whose reference receiver measures the signal's SECQ:

=================================== ======== ========== ========= ========== =========== ========================================
name                                family   SRS (dBm)  SECQ (dB) aggressor  error ratio test pattern
=================================== ======== ========== ========= ========== =========== ========================================
``802.3-2022-121-200GBASE-DR4``     ber      -4.3       3.2       2.8        BER 2.4e-4  PRBS31Q
``802.3-2022-124-400GBASE-DR4``     ber      -1.9       3.4       4.2        BER 2.4e-4  PRBS31Q
``802.3-2022-140-100GBASE-DR``      ber      -1.9       3.4       none       BER 2.4e-4  PRBS31Q
``802.3-2022-140-100GBASE-FR1``     ber      -2.5       3.4       none       BER 2.4e-4  PRBS31Q
``802.3-2022-140-100GBASE-LR1``     ber      -4.1       3.4       none       BER 2.4e-4  PRBS31Q
``802.3-2022-151-400GBASE-FR4``     ber      -2.6       3.4       1.4        BER 2.4e-4  PRBS31Q
``802.3-2022-151-400GBASE-LR4-6``   ber      -4.8       3.4       -0.4       BER 2.4e-4  PRBS31Q
``P802.3dj-D3.3-180-DR1``           bler     -0.9       3.4       4.2        180-19      PRBS31Q
``P802.3dj-D3.3-180-DR2-DR4-DR8``   bler     -0.9       3.4       4.2        180-19      PRBS31Q
``P802.3dj-D3.3-181-FR4-500``       bler     -0.7       3.4       1.3        180-19      PRBS31Q
``P802.3dj-D3.3-182-DR1-2``         bler     -1.9       3.4       4.2        182-16      PRBS31 through the Inner FEC
``P802.3dj-D3.3-182-DR2-DR4-DR8-2`` bler     -1.9       3.4       4.2        182-16      PRBS31 through the Inner FEC
``P802.3dj-D3.3-183-FR4``           bler     -1.2       3.4       0.8        182-16      PRBS31 through the Inner FEC
``P802.3dj-D3.3-183-LR4``           bler     -3.0       3.9       0.3        182-16      PRBS31 through the Inner FEC
=================================== ======== ========== ========= ========== =========== ========================================

One more profile is of a two-level (NRZ) interface, judged by its BER too:

=================================== ======== ========== ========= ========== =========== ========================================
name                                family   SRS (dBm)  SEC (dB)  aggressor  error ratio test pattern
=================================== ======== ========== ========= ========== =========== ========================================
``OCI-1.0-200G-NRZ``                ber      -6.2       3.4       -3.2       BER 2.4e-4  PRBS31
=================================== ======== ========== ========= ========== =========== ========================================

**The NRZ profile.** Its ``closure`` is ``"sec"``, the stressed eye closure TDEC's measurement reads (the PAM4 profiles' is ``"secq"``,
TDECQ's). Its numbers are the OCI's, read from the TDEC profile it names (``tdec_profile``, :mod:`linkelf.profiles.tdec`) with their
sources, so each is written once: ``srs_oma_max_dbm``, ``sec_db``, ``aggressor_oma_dbm``, ``ber_target``, ``srs_er_min_db``, the receive
limits, the reference receiver ``sec_receiver_bt4_ghz`` and the clock recovery ``cru_corner_mhz``. The OCI gives no recipe for the
signal, so the method is IEEE Std 802.3-2022 95.8.8's, Clause 95's NRZ test, and what the method gives is marked as IEEE's
(``srs_isi_sec_db``, ``sj_calibration_hz``, the jitter mask); ``srs_exceptions`` lists what of it is not used and why. The sinusoidal
jitter is an added part, not the OCI's: ``jitter_methods`` holds the masks it can follow, each a :class:`JitterMethod`, a clause's mask
with the clock recovery that clause measures on, never one clause's mask with another's clock recovery. ``jtol_mask`` with
``cru_corner_mhz`` is the default, Table 95-11 and 10 MHz; Clause 121's, Table 121-12 and 4 MHz, is the labelled alternative.

The ``ber`` family (IEEE Std 802.3-2022) is judged by its BER target, ``ber_target``: 2.4e-4 by 121.1.1, 124.1.1, 140.1.1 and
151.1.1, each read (``ber_target_verified``, its source naming the clause's own x.1.1). The ``bler`` family (P802.3dj D3.3, an unapproved draft) is judged by the
block error ratio of an error ratio profile (``error_ratio_profile``, :mod:`linkelf.profiles.error_ratio`) for each PMD of the
column (``error_ratio_pmds``), by 174A.9.5 or 174A.9.6 and not 174A.9.7 (``error_ratio_methods``), with precoding when the receiver
asks for it (``precoding``: ``"on_request"``; the 2022 clauses: ``"none"``).

A profile's parameters (:class:`~linkelf.profiles.base.Parameter`) carry their value, unit and source:

- the receive table (Q6): ``damage_threshold_dbm``, ``average_receive_power_max_dbm``, ``average_receive_power_min_dbm``,
  ``receive_oma_max_dbm``, ``lane_oma_difference_max_db`` (None where the table has no row), ``receiver_reflectance_max_db``,
  ``rx_sensitivity_oma_max`` (its form: an equation in SECQ, or two pieces in TECQ), ``srs_oma_max_dbm`` (the stressed receiver
  sensitivity), and the test's conditions ``secq_db``, ``secq_less_ceq_max_db`` (None where the clause has none),
  ``aggressor_oma_dbm`` (None for the single-lane 140 PMDs) and ``aggressor_note``;
- the conformance signal (Q1): ``srs_method``, ``srs_exceptions``, ``srs_er_min_db`` and ``srs_er_rule``, ``srs_transition_time_max_ps``,
  ``srs_rin_max_db_per_hz`` with its return loss ``srs_rin_orl_db``, the strength of the RIN condition ``srs_rin_strength`` and how
  LinkElf reads RIN (``rin_method``), ``srs_overshoot_max_pct`` and ``srs_power_excursion_max_dbm`` where the clause names them,
  ``si_frequency_hz`` (the interferer's range; the drafts state only its bottom), ``sj_calibration_hz`` (50 MHz to 10 times the
  receiver's loop bandwidth), ``sj_table``, ``srs_test_patterns``, ``srs_test_pattern`` and ``srs_calibration_pattern``;
- the receiver sensitivity: ``rx_sensitivity_oma_max`` with ``ecq_max_db``, the top of the eye closures its limit is
  defined for (:func:`sensitivity_limit`); ``sensitivity_signal`` (``"transmitter_and_attenuator"``, or ``"lrs"``, the drafts'
  Low-stressed Receiver Sensitivity signal) with ``lrs_exceptions`` (P802.3dj D3.3 Table 180-18, None for the 2022 clauses);
  ``sensitivity_test_pattern``;
- how RIN is read (``rin_method``, :data:`RIN_METHODS`): ``"52.9.6"`` for the 2022 clauses (IEEE Std 802.3-2022 121.8.8, 124.8.8,
  140.7.11, 151.8.11: the method of 52.9.6, its measuring system's upper -3 dB at ``rin_filter_bw_baud`` times the signaling
  rate), and ``"equation_180_21"`` for the drafts (P802.3dj D3.3 180.9.13);
- LinkElf's choices where the clauses leave a step open, each saying so: ``samples_per_ui``, ``si_frequency_default_hz``,
  ``sj_default_hz``, ``noise_band_baud``, ``lpf_order``, ``rin_margin_db``, ``secq_tolerance_db``, ``er_tolerance_db``,
  ``transition_tolerance_ps``, ``confidence``, ``rin_filter_order``;
- ``family``, ``tdecq_profile``, ``document``, ``clause``, ``pmds``, ``status``, ``standard``, and ``jtol_mask``, the sinusoidal
  jitter mask of the TDECQ profile (:func:`~linkelf.profiles.jtol.standard_jtol_mask`).

:mod:`linkelf.system.stressed_rx` calibrates the signal and runs the test from a profile.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from importlib import resources
import json

from linkelf.profiles.base import Parameter, Profile, ProfileConflict
from linkelf.profiles.jtol import JtolMask, mask_parameter, standard_jtol_mask
from linkelf.profiles.tdec import tdec_profile
from linkelf.profiles.tdecq import tdecq_profile

__all__ = ["CLOSURES", "JitterMethod", "jitter_method", "StressedRxEntry", "stressed_rx_catalog", "stressed_rx_profile", "rx_sensitivity_dbm", "sensitivity_limit", "FAMILIES",
           "RIN_METHODS"]

#: how a profile reads RIN_xOMA: by IEEE Std 802.3-2022 52.9.6 (the 2022 clauses), or by P802.3dj D3.3 Equation (180-21)
RIN_METHODS = ("52.9.6", "equation_180_21")

#: how a family's receiver is judged: by a BER target, or by the block error ratio of Annex 174A
FAMILIES = ("ber", "bler")

#: the eye closure a profile's signal is calibrated to: SECQ, TDECQ's (PAM4), or SEC, TDEC's (NRZ)
CLOSURES = ("secq", "sec")


@dataclass(frozen=True)
class StressedRxEntry:
    """One stressed receiver profile of the catalog."""

    name: str
    title: str
    document: str
    clause: str
    pmds: tuple[str, ...]
    status: str            #: "published" or "draft"
    family: str            #: "ber" or "bler"
    closure: str = "secq"  #: "secq" (PAM4) or "sec" (NRZ)


@dataclass(frozen=True)
class JitterMethod:
    """The sinusoidal jitter of a stressed receiver test: a clause's mask with the clock recovery that clause measures its signals on.

    The two go together: a mask's 1/f range ends at the corner of its clause's clock recovery, beyond which the recovered clock no
    longer follows. A mask with another corner is refused.

    Attributes
    ----------
    name : str
        The clause, a name of :func:`~linkelf.profiles.jtol.jtol_catalog`, or the profile's own.
    mask : JtolMask
    cru_corner_mhz : float
        The corner of the first-order clock recovery the signal is read on.
    source : str
        Where the clock recovery's corner comes from; the mask holds its own source.
    label : str

    Raises
    ------
    ProfileConflict
        A mask whose 1/f range does not end at ``cru_corner_mhz``.

    Examples
    --------
    >>> m = jitter_method("OCI-1.0-200G-NRZ")
    >>> m.name, m.cru_corner_mhz, m.amplitude_ui(1e6), m.amplitude_ui(1e7)
    ('802.3-2022-95', 10.0, 0.5, 0.05)
    """

    name: str
    mask: JtolMask
    cru_corner_mhz: float
    source: str = ""
    label: str = ""

    def __post_init__(self):
        corner = float(self.mask.f_hz[-1])
        if abs(corner - float(self.cru_corner_mhz) * 1e6) > 1e-6 * corner:
            raise ProfileConflict(f"{self.name}: the jitter mask {self.mask.name} ({self.mask.source}) goes with a clock recovery of "
                                  f"{corner / 1e6:g} MHz, where its 1/f range ends, not {float(self.cru_corner_mhz):g} MHz: give a "
                                  "clause's mask with its own clock recovery")

    def amplitude_ui(self, f_hz) -> float:
        """The mask's peak-to-peak amplitude at ``f_hz``, UI.

        Raises
        ------
        ValueError
            A frequency where the mask states no requirement.
        """
        f = float(f_hz)
        if not f > 0 or not bool(self.mask.specified(f)):
            raise ValueError(f"{self.name}: the sinusoidal jitter mask states no requirement at {f:g} Hz ({self.mask.source}); from "
                             f"{self.mask.f_hz[0]:g} Hz up")
        return round(float(self.mask.amplitude_ui(f)), 12)


@lru_cache(maxsize=1)
def _data() -> dict:
    text = resources.files("linkelf.profiles").joinpath("data", "stressed_rx.json").read_text(encoding="utf-8")
    return json.loads(text)


def _freeze(v):
    """A JSON value as a profile holds it: lists as tuples, so a profile's values do not change under it."""
    if isinstance(v, list):
        return tuple(_freeze(x) for x in v)
    if isinstance(v, dict):
        return {k: _freeze(x) for k, x in v.items()}
    return v


def stressed_rx_catalog() -> dict[str, StressedRxEntry]:
    """Every stressed receiver profile, by name.

    Examples
    --------
    >>> c = stressed_rx_catalog()
    >>> len(c), c["P802.3dj-D3.3-180-DR1"].family, c["802.3-2022-121-200GBASE-DR4"].family
    (15, 'bler', 'ber')
    >>> [n for n, e in c.items() if e.closure == "sec"]
    ['OCI-1.0-200G-NRZ']
    """
    return {p["name"]: StressedRxEntry(p["name"], p["title"], p["document"], p["clause"], tuple(p["pmds"]), p["status"], p["family"],
                                       p.get("closure", "secq"))
            for p in _data()["profiles"]}


def _from_tdec(name: str, where) -> Parameter:
    """A value of a TDEC profile by its name there, or the bound of a row of its limits by ``[limits, quantity, bound]``."""
    tp = tdec_profile(name)
    if isinstance(where, str):
        return tp.parameters[where]
    limits, quantity, bound = where
    rows = [r for r in tp.value(limits) if r["quantity"] == quantity and r["bound"] == bound]
    if len(rows) != 1:
        raise ProfileConflict(f"{name}: {len(rows)} rows of {limits} limit {quantity} ({bound}), not one")
    return Parameter(quantity, rows[0]["value"], rows[0].get("unit", ""), rows[0]["source"])


def _methods(entry: dict) -> dict[str, JitterMethod]:
    """An NRZ entry's jitter methods: each clause's mask with the clock recovery of the profile it names."""
    out = {}
    for k, e in entry["jitter_methods"].items():
        of = tdec_profile(entry["tdec_profile"]) if e["cru_from"] == "tdec_profile" else tdecq_profile(e["cru_from"])
        cru = of.parameters["cru_corner_mhz"]
        out[k] = JitterMethod(k, standard_jtol_mask(k), float(cru.value), cru.source, e["label"])
    return out


def jitter_method(profile, name: str | None = None) -> JitterMethod:
    """The sinusoidal jitter a stressed receiver profile's test applies: its mask and the clock recovery it goes with.

    Parameters
    ----------
    profile : Profile or str
        A stressed receiver profile, or its name.
    name : str, optional
        One of the profile's ``jitter_methods``. Default the profile's own pair, ``jtol_mask`` and ``cru_corner_mhz`` (a PAM4
        profile's corner is its TDECQ profile's).

    Raises
    ------
    KeyError
        A method the profile does not hold, listing those it does.
    ProfileConflict
        A mask with the clock recovery of another clause.

    Examples
    --------
    >>> [(m.mask.source, m.cru_corner_mhz) for m in (jitter_method("OCI-1.0-200G-NRZ", k) for k in ("802.3-2022-95", "802.3-2022-121"))]
    [('IEEE Std 802.3-2022 95.8.8.5, Table 95-11', 10.0), ('IEEE Std 802.3-2022 121.8.10.4, Table 121-12', 4.0)]
    """
    p = stressed_rx_profile(profile) if isinstance(profile, str) else profile
    held = dict(p.value("jitter_methods")) if "jitter_methods" in p.parameters else {}
    if name is not None:
        if name not in held:
            raise KeyError(f"{p.name}: no jitter method {name!r}; it has {sorted(held)}")
        return held[name]
    cru = (p if "cru_corner_mhz" in p.parameters else tdecq_profile(p.value("tdecq_profile"))).parameters["cru_corner_mhz"]
    mask = p.value("jtol_mask")
    own = [m for m in held.values() if m.mask == mask and m.cru_corner_mhz == float(cru.value)]
    return own[0] if own else JitterMethod(mask.name, mask, float(cru.value), cru.source)


def stressed_rx_profile(name: str) -> Profile:
    """The stressed receiver profile ``name``: a standard profile whose parameters carry the clause's values and their sources.

    Parameters
    ----------
    name : str
        A name of :func:`stressed_rx_catalog`.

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
    >>> p = stressed_rx_profile("P802.3dj-D3.3-180-DR1")
    >>> p.value("srs_oma_max_dbm"), p.value("secq_db"), p.value("srs_transition_time_max_ps"), p.value("error_ratio_profile")
    (-0.9, 3.4, 8, 'P802.3dj-D3.3-180-DR')
    >>> q = stressed_rx_profile("802.3-2022-121-200GBASE-DR4")
    >>> q.value("ber_target"), q.value("secq_less_ceq_max_db"), q.parameters["ber_target"].source
    (0.00024, 3.2, 'IEEE Std 802.3-2022 121.1.1 (BER after Clause 120 processing; frame loss ratio below 1.7e-12 for 64-octet frames assumed random errors)')
    """
    d = _data()
    entries = {p["name"]: p for p in d["profiles"]}
    if name not in entries:
        raise KeyError(f"no stressed receiver profile {name!r}; the catalog has {sorted(entries)}")
    e = entries[name]
    params: dict[str, Parameter] = {}
    closure = e.get("closure", "secq")
    shared = d["choices"] if closure == "secq" else {k: d["choices"][k] for k in e["shared_choices"]}
    for k, where in e.get("from_tdec", {}).items():
        q = _from_tdec(e["tdec_profile"], where)
        params[k] = Parameter(k, q.value, q.unit, q.source)
    for group in (shared, e["values"]):
        for k, v in group.items():
            params[k] = Parameter(k, _freeze(v["value"]), v.get("unit", ""), v["source"])
    where = f"{e['document']} Clause {e['clause']}"
    measured = "tdecq_profile" if closure == "secq" else "tdec_profile"
    for k in ("family", "document", "clause", "status", measured):
        params[k] = Parameter(k, e[k], "", where)
    params["closure"] = Parameter("closure", closure, "", where)
    params["pmds"] = Parameter("pmds", tuple(e["pmds"]), "", where)
    params["standard"] = Parameter("standard", where + (" (unapproved draft)" if e["status"] == "draft" else ""), "", where)
    params["notes"] = Parameter("notes", tuple(e["notes"]), "", "LinkElf's reading of the clause text")
    if closure == "secq":
        params["jtol_mask"] = tdecq_profile(e["tdecq_profile"]).parameters["jtol_mask"]
    else:
        methods = _methods(e)
        params["jitter_methods"] = Parameter("jitter_methods", methods, "", "each method's mask and clock recovery name their clauses")
        params["jtol_mask"] = mask_parameter(methods[e["jitter_method"]].mask)
    return Profile(name, "standard", params)


def rx_sensitivity_dbm(form, ecq_db: float) -> float:
    """The receiver sensitivity limit (OMA_outer, dBm) a receive table states, at an eye closure: SECQ for the equation form
    (IEEE Std 802.3-2022 Equations (121-13) and (124-1): the larger of a constant and SECQ plus an offset), TECQ for the two-piece
    form (P802.3dj D3.3 Table 180-8 and the 140 FR1, LR1 and 151 tables: a constant below the knee, an offset plus TECQ from it).

    Parameters
    ----------
    form : mapping
        A profile's ``rx_sensitivity_oma_max``: ``form`` ``"equation"`` or ``"two_piece_tecq"``, ``constant_dbm``, ``offset_db``,
        ``knee_db``.
    ecq_db : float

    Examples
    --------
    >>> rx_sensitivity_dbm(stressed_rx_profile("802.3-2022-121-200GBASE-DR4").value("rx_sensitivity_oma_max"), 3.2)
    -4.3
    >>> rx_sensitivity_dbm(stressed_rx_profile("P802.3dj-D3.3-180-DR1").value("rx_sensitivity_oma_max"), 0.5)
    -3.4
    """
    f = dict(form)
    x = float(ecq_db)
    if f.get("form") == "equation":
        return round(max(float(f["constant_dbm"]), x + float(f["offset_db"])), 12)
    if f.get("form") == "two_piece_tecq":
        return round(float(f["constant_dbm"]) if x < float(f["knee_db"]) else float(f["offset_db"]) + x, 12)
    raise ValueError(f"a receiver sensitivity form is 'equation' or 'two_piece_tecq', not {f.get('form')!r}")


def sensitivity_limit(profile, ecq_db: float) -> float:
    """A profile's receiver sensitivity limit (OMA_outer, dBm) at the eye closure of the conformance signal, within the range its
    table defines it for (:func:`rx_sensitivity_dbm`; ``ecq_max_db``).

    The eye closure is the SECQ of the transmitter for the equation form (IEEE Std 802.3-2022 Equations (121-13), (124-1) and
    (140-1): defined for SECQ up to 3.2 or 3.4 dB) and the TECQ of the conformance signal for the two-piece form (IEEE Std 802.3-2022
    Tables 140-7 and 151-8, up to 3.4 dB; P802.3dj D3.3 Table 180-8 and its counterparts, up to the table's SECQ). Both are TDECQ's
    measurement without the test fiber.

    Parameters
    ----------
    profile : Profile or str
        A stressed receiver profile.
    ecq_db : float
        SECQ or TECQ of the conformance signal, dB.

    Raises
    ------
    ValueError
        An eye closure below 0 or above the range the table defines the limit for.

    Examples
    --------
    >>> [sensitivity_limit("P802.3dj-D3.3-180-DR1", x) for x in (0.0, 0.9, 1.6, 3.4)]
    [-3.4, -3.4, -2.7, -0.9]
    >>> [sensitivity_limit("802.3-2022-121-200GBASE-DR4", x) for x in (1.0, 1.4, 3.2)]
    [-6.1, -6.1, -4.3]
    """
    p = stressed_rx_profile(profile) if isinstance(profile, str) else profile
    form = p.value("rx_sensitivity_oma_max")
    x, top = float(ecq_db), float(form["ecq_max_db"])
    if not 0.0 <= x <= top:
        raise ValueError(f"{p.name}: the receiver sensitivity limit is defined for an eye closure from 0 to {top:g} dB "
                         f"({p.parameters['rx_sensitivity_oma_max'].source}), not {x:g} dB")
    return rx_sensitivity_dbm(form, x)
