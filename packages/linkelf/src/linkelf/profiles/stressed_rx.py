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

from linkelf.profiles.base import Parameter, Profile
from linkelf.profiles.tdecq import tdecq_profile

__all__ = ["StressedRxEntry", "stressed_rx_catalog", "stressed_rx_profile", "rx_sensitivity_dbm", "sensitivity_limit", "FAMILIES",
           "RIN_METHODS"]

#: how a profile reads RIN_xOMA: by IEEE Std 802.3-2022 52.9.6 (the 2022 clauses), or by P802.3dj D3.3 Equation (180-21)
RIN_METHODS = ("52.9.6", "equation_180_21")

#: how a family's receiver is judged: by a BER target, or by the block error ratio of Annex 174A
FAMILIES = ("ber", "bler")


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
    (14, 'bler', 'ber')
    """
    return {p["name"]: StressedRxEntry(p["name"], p["title"], p["document"], p["clause"], tuple(p["pmds"]), p["status"], p["family"])
            for p in _data()["profiles"]}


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
    for group in (d["choices"], e["values"]):
        for k, v in group.items():
            params[k] = Parameter(k, _freeze(v["value"]), v.get("unit", ""), v["source"])
    where = f"{e['document']} Clause {e['clause']}"
    for k in ("family", "document", "clause", "status", "tdecq_profile"):
        params[k] = Parameter(k, e[k], "", where)
    params["pmds"] = Parameter("pmds", tuple(e["pmds"]), "", where)
    params["standard"] = Parameter("standard", where + (" (unapproved draft)" if e["status"] == "draft" else ""), "", where)
    params["notes"] = Parameter("notes", tuple(e["notes"]), "", "LinkElf's reading of the clause text")
    params["jtol_mask"] = tdecq_profile(e["tdecq_profile"]).parameters["jtol_mask"]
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
