"""Named standard profiles: which standard a COM config follows, its annex and the sources.

The catalog is data (``linkelf/profiles/data/standards.json``), read with :func:`catalog`. JSON rather
than Python because a profile is declarative data by contract (architecture page, "Profile contract"):
the entries can be read, reviewed and edited without running code, checked by a test,
and later moved to the link file format unchanged; nothing in an
entry is computed. Each entry names the standard, the annex it invokes for COM with the
clause and table that say so, the method sources of that annex (Eq. (93A-33)/(93A-34),
(93A-30)/(93A-35), 802.3ck 93A.1.6.1), and the official config sheets it covers. Parameter values are
never typed into the catalog: :func:`catalog_profile` reads them from a COM config sheet
(:func:`~linkelf.profiles.standard.standard_profile`), with each parameter's sheet and cell as its
source. For IEEE P802.3dj, a draft, the annex's source is the config sheet. The COM parameter tables of
Clauses 162, 163, 178 and 179 are entered as data of their own (:mod:`linkelf.profiles.com_tables`):
``catalog_profile(..., values="table")`` takes a profile's values from its clause's table, the sheet supplying
only what the table leaves out; the default stays the sheet, so no recorded result moves.

An entry that stands for the PMDs of an electrical clause names that clause's receiver jitter tolerance (``jtol``, a name
of :func:`linkelf.profiles.jtol.jtol_catalog`), so its profile also carries ``jtol_mask`` (the clause's cases),
``cru_corner_mhz`` and ``cru_slope_db_per_decade`` (the reference clock recovery unit of its transmitter measurements),
with their clause and table as sources (:func:`linkelf.profiles.jtol.jtol_parameters`), as the TDECQ profiles carry
theirs. The sheet does not hold them and the run does not read them (:data:`~linkelf.profiles.standard.RESERVED`).

========================  ======  ============================================================== ======================
name                      annex   standard                                                       jitter tolerance
========================  ======  ============================================================== ======================
802.3-2022-93A            93A     IEEE Std 802.3-2022 Annex 93A (legacy COM)
802.3ck-KR                93A+ck  IEEE Std 802.3ck-2022, Clause 163 (Table 163-11)               ``802.3ck-2022-163``
802.3ck-CR                93A+ck  IEEE Std 802.3ck-2022, Clause 162 (Table 162-20)               ``802.3ck-2022-162``
802.3ck-C2M               93A+ck  IEEE Std 802.3ck-2022, Annex 120G host channel (MTF sheet)
802.3dj-200G-KR           178A    IEEE P802.3dj KR and CPC (config sheets, PKGA and PKGB)        ``P802.3dj-D3.3-178``
802.3dj-200G-CR           178A    IEEE P802.3dj CR                                               ``P802.3dj-D3.3-179``
802.3dj-200G-C2C          178A    IEEE P802.3dj C2C
802.3dj-200G-C2M          178A    IEEE P802.3dj C2M
802.3dj-200G-KR-RxTol     178A    IEEE P802.3dj KR/CA receiver tolerance calibration
802.3dj-200G-C2M-RxTol    178A    IEEE P802.3dj C2M module receiver tolerance calibration
802.3ck-C2C               93A+ck  IEEE Std 802.3ck-2022, Annex 120F (Table 120F-8)               ``802.3ck-2022-120F``
========================  ======  ============================================================== ======================

The ``802.3dj-200G-KR`` profile also stands for the CPC interface, whose clause LinkElf does not cover: its jitter
tolerance is Clause 178's, the clause of 200GBASE-KR1. The ``802.3dj-200G-C2C`` profile's table is Annex 176C's
(:mod:`linkelf.profiles.com_tables`, ``P802.3dj-D3.3-176C``) and its jitter tolerance ``P802.3dj-D3.3-176C`` of the jitter
tolerance catalog, which its receiver profiles name (:mod:`linkelf.profiles.rx_jitter_amplitude`); the entry itself is
unchanged, so a recorded case's profile does not change.
"""

from __future__ import annotations

import dataclasses
import json
from dataclasses import dataclass
from functools import lru_cache
from importlib import resources
from typing import Iterable

from linkelf.core.methods import ANNEXES, PROCEDURES
from linkelf.profiles.base import ProcedureOverride, Profile
from linkelf.profiles.jtol import jtol_catalog, jtol_parameters
from linkelf.profiles.standard import standard_profile

__all__ = ["CatalogEntry", "catalog", "catalog_entry", "catalog_profile", "annex_method_sources"]


@dataclass(frozen=True)
class CatalogEntry:
    """One named standard profile of the catalog (the data of ``standards.json``)."""

    name: str
    title: str
    standard: str
    status: str                       #: "published" or "draft"
    annex: str
    annex_source: str
    interfaces: tuple[str, ...]
    config_templates: tuple[str, ...]  #: the official COM config sheets it covers, each by its own file name as the IEEE 802.3
                                       #: working group publishes it (no folder: where a copy is kept is not the catalog's)
    notes: str = ""
    jtol: str = ""                     #: the clause of its receiver jitter tolerance, a name of the jtol catalog ("": none)


@lru_cache(maxsize=1)
def _data() -> dict:
    text = resources.files("linkelf.profiles").joinpath("data", "standards.json").read_text(encoding="utf-8")
    return json.loads(text)


def catalog() -> dict[str, CatalogEntry]:
    """Every named standard profile, by name.

    Examples
    --------
    >>> c = catalog()
    >>> c["802.3ck-KR"].annex, c["802.3dj-200G-C2M"].status
    ('93A+ck', 'draft')
    """
    out = {}
    for e in _data()["profiles"]:
        entry = CatalogEntry(e["name"], e["title"], e["standard"], e["status"], e["annex"], e["annex_source"],
                             tuple(e.get("interfaces", ())), tuple(e.get("config_templates", ())), e.get("notes", ""),
                             e.get("jtol", ""))
        if entry.annex not in ANNEXES:
            raise ValueError(f"catalog entry {entry.name}: unknown annex {entry.annex!r}")
        if entry.jtol and entry.jtol not in jtol_catalog():
            raise ValueError(f"catalog entry {entry.name}: no jitter-tolerance clause {entry.jtol!r}")
        out[entry.name] = entry
    return out


def catalog_entry(name: str) -> CatalogEntry:
    """The catalog entry ``name`` (KeyError listing the names when unknown)."""
    c = catalog()
    if name not in c:
        raise KeyError(f"no standard profile {name!r}; the catalog has {sorted(c)}")
    return c[name]


def annex_method_sources(annex: str) -> dict[str, str]:
    """``{procedure: source}``: the clause or equation behind each of the annex's default methods.

    Examples
    --------
    >>> annex_method_sources("93A+ck")["dfe_bank_placement"].split(":")[0]
    'ck_greedy'
    """
    methods = _data()["annexes"][annex]["methods"]
    return {p: methods[p] for p in PROCEDURES}


def catalog_profile(name: str, config, *, procedures: Iterable[ProcedureOverride] = (), label: str | None = None,
                    command: dict | None = None, values: str = "sheet", hosts: dict | None = None,
                    choices: dict | None = None) -> Profile:
    """The standard profile ``name`` with its parameter values read from the COM config ``config``, or from its clause's table.

    Parameters
    ----------
    name : str
        A catalog name (:func:`catalog`).
    config : str or Path
        The COM config sheet whose values the profile holds (an official template, or a case's sheet).
    procedures : iterable of ProcedureOverride
        Methods chosen per procedure in place of the annex's, each with its reason and source (a mixed
        case: for example a 178A sheet run with a non-MMSE receiver).
    label, command
        As for :func:`~linkelf.profiles.standard.standard_profile`.
    values : {"sheet", "table"}, default "sheet"
        ``"sheet"``: every value the sheet's. ``"table"``: the values of the clause's COM parameter table, the sheet supplying
        only what the table leaves out (:func:`linkelf.profiles.com_tables.table_profile`; its ``sheet_supplies`` names them).
    hosts : dict, optional
        With ``values="table"``: each side's host class (Clause 179), as :func:`linkelf.profiles.com_tables.compare_sheet`.
    choices : dict, optional
        With ``values="table"``: the table's choices (Annex 120F's ``der_case``, :func:`linkelf.profiles.com_tables.infer_choice`).

    Returns
    -------
    Profile
        kind ``"standard"``, named ``name``; for an entry with ``jtol``, also ``jtol_mask``, ``cru_corner_mhz`` and
        ``cru_slope_db_per_decade`` (:func:`linkelf.profiles.jtol.jtol_parameters`).

    Raises
    ------
    ValueError
        ``values`` neither, or ``"table"`` for a profile whose clause has no table here, or with a choice of its table not given;
        ``choices`` with ``values="sheet"`` (a sheet's values are its own).
    """
    if values == "table":
        from linkelf.profiles.com_tables import table_profile

        return table_profile(name, config, label=label, hosts=hosts, procedures=procedures, command=command, choices=choices)
    if values != "sheet":
        raise ValueError(f"values must be 'sheet' or 'table', not {values!r}")
    if choices:
        raise ValueError("choices pick between a table's rows: give them with values='table'; a sheet's values are its own")
    e = catalog_entry(name)
    p = standard_profile(config, name=e.name, annex=e.annex, standard=e.standard, annex_source=e.annex_source,
                         procedures=procedures, label=label, command=command)
    if not e.jtol:
        return p
    return dataclasses.replace(p, parameters={**p.parameters, **jtol_parameters(e.jtol)})
