"""Error ratio profiles: the allocations of P802.3dj D3.3 Annex 174A and the error ratio parameters of the 200 Gb/s per lane PMD
clauses, as data.

``profiles/data/error_ratio.json`` holds:

- the allocation of each path (174A.4 to 174A.8: MAC-to-MAC, xMII Extender, PCS-to-PCS, FEC-to-FEC, PCS-to-FEC): the frame loss
  ratio, and where the annex states them the codeword (or CRC) error ratio it is equivalent to and BERtotal
  (:func:`path_allocations`);
- the receiver error masks the clauses print, Tables 178-11, 179-14 and 180-20, and Annex 176C's Table 176C-6 and Annex 176D's
  Table 176D-11, by p (:func:`receiver_mask`);
- one profile per error ratio table of a PMD clause (:func:`error_ratio_catalog`, :func:`error_ratio_profile`):

  ============================= =================================================================== ======= ============== ==========
  name                          PMDs (p)                                                            table   BERadded (PMA) mask
  ============================= =================================================================== ======= ============== ==========
  ``P802.3dj-D3.3-178-KR``      200GBASE-KR1 to 1.6TBASE-KR8 (1 to 8)                                178-10  1.6e-5         178-11
  ``P802.3dj-D3.3-179-CR``      200GBASE-CR1 to 1.6TBASE-CR8 (1 to 8)                                179-13  1.6e-5         179-14
  ``P802.3dj-D3.3-180-DR``      200GBASE-DR1 to 1.6TBASE-DR8 (1 to 8)                                180-19  6.4e-5         180-20
  ``P802.3dj-D3.3-181-FR4-500`` 800GBASE-FR4-500 (4)                                                 180-19  6.4e-5         180-20
  ``P802.3dj-D3.3-182-DR-2``    200GBASE-DR1-2 to 1.6TBASE-DR8-2 (1 to 8)                            182-16  6.4e-5         180-20
  ``P802.3dj-D3.3-183-FR4-LR4`` 800GBASE-FR4, 800GBASE-LR4 (4)                                       182-16  6.4e-5         180-20
  ``P802.3dj-D3.3-176C-C2C``    200GAUI-1 C2C to 1.6TAUI-8 C2C (1 to 8)                             176C-5  2.841e-4       176C-6
  ``P802.3dj-D3.3-176D-C2M``    200GAUI-1 C2M to 1.6TAUI-8 C2M (1 to 8), host and module receivers  176D-10 2.681e-4       176D-11
  ============================= =================================================================== ======= ============== ==========

A profile's parameters (:class:`~linkelf.profiles.base.Parameter`) carry their value and source: ``path`` (the allocation the
clause's PHY meets), ``bler_limit``, ``ber_total``, ``ber_added`` (the PMA methods of 174A.9), ``ber_added_pcs`` (the PCS
method of 174A.11; None where the clause states none, as Annexes 176C and 176D, whose receivers are measured at the PMA only),
``ber_max``, ``mask_table`` and ``mask`` (the printed table, by p), ``methods`` (the subclauses of 174A the clause allows for its
receiver tests), ``lanes`` (each PMD's p, or each interface's for Annexes 176C and 176D), ``document``, ``clause``, ``status`` and
``standard``.
:func:`error_ratio_arguments` gives the keywords of :func:`~linkelf.core.analysis.error_ratio.error_ratio_report` for one PMD.

P802.3dj D3.3 is an unapproved draft: every profile here has status ``"draft"``.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from importlib import resources
import json

from linkelf.profiles.base import Parameter, Profile

__all__ = ["ErrorRatioEntry", "error_ratio_catalog", "error_ratio_profile", "path_allocations", "receiver_mask",
           "error_ratio_arguments"]


@dataclass(frozen=True)
class ErrorRatioEntry:
    """One error ratio profile of the catalog."""

    name: str
    title: str
    document: str
    clause: str
    lanes: tuple[tuple[str, int], ...]     #: (PMD, p) pairs
    status: str                            #: "published" or "draft"


@lru_cache(maxsize=1)
def _data() -> dict:
    text = resources.files("linkelf.profiles").joinpath("data", "error_ratio.json").read_text(encoding="utf-8")
    return json.loads(text)


def _freeze(v):
    """A JSON value as a profile holds it: lists as tuples, so a profile's values do not change under it."""
    if isinstance(v, list):
        return tuple(_freeze(x) for x in v)
    if isinstance(v, dict):
        return {k: _freeze(x) for k, x in v.items()}
    return v


def error_ratio_catalog() -> dict[str, ErrorRatioEntry]:
    """Every error ratio profile, by name.

    Examples
    --------
    >>> c = error_ratio_catalog()
    >>> len(c), dict(c["P802.3dj-D3.3-180-DR"].lanes)["800GBASE-DR4"], c["P802.3dj-D3.3-178-KR"].status
    (8, 4, 'draft')
    """
    d = _data()
    return {p["name"]: ErrorRatioEntry(p["name"], p["title"], d["document"], p["clause"], tuple(p["lanes"].items()), p["status"])
            for p in d["profiles"]}


def path_allocations() -> dict[str, dict]:
    """The allocation of each path of Annex 174A (174A.4 to 174A.8): ``{path: {"title", "subclause", quantity: Parameter}}``.

    Examples
    --------
    >>> a = path_allocations()
    >>> sorted(a)
    ['fec_to_fec', 'mac_to_mac', 'pcs_to_fec', 'pcs_to_pcs', 'xmii_extender']
    >>> a["pcs_to_pcs"]["codeword_error_ratio"].value, a["pcs_to_pcs"]["ber_total"].value, a["pcs_to_pcs"]["subclause"]
    (1.45e-11, 0.0002921, '174A.6')
    """
    out = {}
    for path, e in _data()["paths"].items():
        row = {"title": e["title"], "subclause": e["subclause"]}
        for k, v in e["values"].items():
            row[k] = Parameter(k, _freeze(v["value"]), v.get("unit", ""), v["source"])
        out[path] = row
    return out


def receiver_mask(table: str, p: int) -> tuple[float, ...]:
    """Hmax(1) to Hmax(16) as a clause prints them: Table ``table`` (``"178-11"``, ``"179-14"``, ``"180-20"``, ``"176C-6"`` or
    ``"176D-11"``), the column of ``p``.

    Examples
    --------
    >>> m = receiver_mask("180-20", 4)
    >>> len(m), m[0], m[-1]
    (16, 0.23, 1e-22)
    """
    masks = _data()["masks"]
    if table not in masks:
        raise KeyError(f"no receiver mask {table!r}; the data has {sorted(masks)}")
    by_p = masks[table]["by_p"]
    if str(int(p)) not in by_p:
        raise KeyError(f"Table {table} has no column for p = {p}; it has p = {sorted(int(k) for k in by_p)}")
    return tuple(float(x) for x in by_p[str(int(p))])


def error_ratio_profile(name: str) -> Profile:
    """The error ratio profile ``name``: a standard profile whose parameters carry the clause's values and their sources.

    Parameters
    ----------
    name : str
        A name of :func:`error_ratio_catalog`.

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
    >>> p = error_ratio_profile("P802.3dj-D3.3-180-DR")
    >>> p.value("ber_total"), p.value("ber_added"), p.value("ber_added_pcs"), p.value("bler_limit")
    (0.0002921, 6.4e-05, 3.2e-05, 1.45e-11)
    >>> p.parameters["ber_added"].source
    'IEEE P802.3dj D3.3 180.2 and Table 180-19'
    """
    d = _data()
    entries = {p["name"]: p for p in d["profiles"]}
    if name not in entries:
        raise KeyError(f"no error ratio profile {name!r}; the catalog has {sorted(entries)}")
    e = entries[name]
    params: dict[str, Parameter] = {k: Parameter(k, _freeze(v["value"]), v.get("unit", ""), v["source"]) for k, v in e["values"].items()}
    table = params["mask_table"].value
    params["mask"] = Parameter("mask", {int(k): tuple(v) for k, v in d["masks"][table]["by_p"].items()}, "Hmax(1) to Hmax(16) by p",
                               d["masks"][table]["source"])
    params["lanes"] = Parameter("lanes", dict(e["lanes"]), "p, physical lanes", e["lanes_source"])
    where = f"{d['document']} Clause {e['clause']}"
    params["document"] = Parameter("document", d["document"], "", where)
    params["clause"] = Parameter("clause", e["clause"], "", where)
    params["status"] = Parameter("status", e["status"], "", where)
    params["standard"] = Parameter("standard", where + (" (unapproved draft)" if e["status"] == "draft" else ""), "", where)
    return Profile(name, "standard", params)


def error_ratio_arguments(name: str, pmd: str, *, ber_added: str = "ber_added") -> dict:
    """The keywords of :func:`~linkelf.core.analysis.error_ratio.error_ratio_report` for one PMD of a profile: ``ber_total``,
    ``ber_added``, ``bler_limit``, ``p`` and the printed ``mask`` of its p.

    Parameters
    ----------
    name : str
        A name of :func:`error_ratio_catalog`.
    pmd : str
        One of the profile's PMDs.
    ber_added : {"ber_added", "ber_added_pcs"}, default "ber_added"
        The PMA methods' BERadded, or the PCS method's (refused where the clause states none).

    Examples
    --------
    >>> a = error_ratio_arguments("P802.3dj-D3.3-183-FR4-LR4", "800GBASE-LR4")
    >>> a["p"], a["ber_added"], a["mask"][0]
    (4, 6.4e-05, 0.23)
    """
    prof = error_ratio_profile(name)
    lanes = prof.value("lanes")
    if pmd not in lanes:
        raise KeyError(f"{name} has no PMD {pmd!r}; it has {sorted(lanes)}")
    if ber_added not in ("ber_added", "ber_added_pcs"):
        raise ValueError(f"ber_added is 'ber_added' or 'ber_added_pcs', not {ber_added!r}")
    p = int(lanes[pmd])
    if prof.value(ber_added) is None:
        raise ValueError(f"{name} states no {ber_added} ({prof.parameters[ber_added].source})")
    return {"ber_total": float(prof.value("ber_total")), "ber_added": float(prof.value(ber_added)),
            "bler_limit": float(prof.value("bler_limit")), "p": p, "mask": tuple(prof.value("mask")[p])}
