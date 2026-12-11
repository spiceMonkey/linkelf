"""Standard profiles from COM config sheets, the methods a profile selects, and a profile applied to a sheet.

A **standard profile** (:func:`standard_profile`) is built from a COM config sheet (.xlsx, or a .mat
or .csv holding the same cell): every parameter read from the sheet becomes a
:class:`~linkelf.profiles.base.Parameter` named as in the sheet, with its value as the sheet holds it
and its source set to the sheet and cell (:func:`linkelf.io.com_params.sheet_entries`). Beside them a
standard profile carries, as parameters with their own sources:

- ``annex``: the annex whose procedures apply where the standards differ (one of
  :data:`~linkelf.core.methods.ANNEXES`), named by the profile instead of inferred from the config;
- ``modulation``: ``"NRZ"``, ``"PAM4"``, ... from the sheet's ``L``;
- ``noise_set``: which noise declarations the time-domain engine realizes:
  ``"standard"`` (the standard's definitions, :func:`linkelf.profiles.noise.standard_noise`) or
  ``"physical"`` (a design's declared sources);
- ``standard``: the standard and draft it follows.

Its limits are the ranges of the swept equalizer settings (Tx FFE taps ``c(k)``, CTLE gains ``g_DC``
and ``g_DC_HP``), so a design profile can narrow them (:meth:`~linkelf.profiles.base.Profile.apply`).

**Methods** (:func:`profile_methods`): the annex selects the default bundle
(:func:`~linkelf.core.methods.annex_methods`); a :class:`~linkelf.profiles.base.ProcedureOverride`
with a ``method`` chooses another method for one procedure (later overrides win), so a mixed case is
explicit and recorded: for example a 178A profile whose receiver is not the MMSE one keeps the
Annex 93A noise definitions (``noise_placement = "slicer"``).
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import numpy as np

from linkelf.core.methods import ANNEXES, AnnexMethods, annex_methods
from linkelf.io import com_params as CP
from linkelf.profiles.base import Parameter, ProcedureOverride, Profile, ProfileConflict

__all__ = ["RESERVED", "NOISE_SETS", "SWEPT", "modulation_name", "standard_profile", "profile_annex",
           "profile_methods", "method_overrides", "ProfileRecord", "profile_record"]

#: profile parameters that are not COM sheet parameters (the jitter-tolerance requirement and reference clock recovery unit
#: a catalog profile carries, :func:`linkelf.profiles.jtol.jtol_parameters`, among them; and what a profile from a clause's table
#: says it took, :func:`linkelf.profiles.com_tables.table_profile`)
RESERVED = ("annex", "modulation", "noise_set", "noise", "standard", "adc_full_scale_v", "adc_clip_backoff_db",
            "vga_gain_db", "vga_gain_min_db", "vga_gain_max_db", "vga_gain_step_db", "adc_clipping",
            "jtol_mask", "noise_through", "link_spec", "cru_corner_mhz", "cru_slope_db_per_decade", "com_table", "sheet_supplies", "com_table_choices")

#: values of the ``noise_set`` parameter
NOISE_SETS = ("standard", "physical")

#: sheet parameters whose value is a swept range: a standard profile gives them limits (min, max)
SWEPT = re.compile(r"^(c\(-?[1-9]\d*\)|g_DC|g_DC_HP|g_DC2)$", re.IGNORECASE)

_COMMAND = {"TESTING": 0, "TDMODE": 0, "GET_FD": 1, "CONFIG2MAT_ONLY": 0}


def modulation_name(levels) -> str:
    """``"NRZ"`` for 2 levels, else ``"PAM<L>"``.

    Examples
    --------
    >>> modulation_name(2), modulation_name(4.0), modulation_name(6)
    ('NRZ', 'PAM4', 'PAM6')
    """
    n = int(round(float(levels)))
    return "NRZ" if n == 2 else f"PAM{n}"


def _sheet_label(path: Path, label: str | None) -> str:
    name = label or path.name
    kind = {".xlsx": "COM_Settings", ".mat": "parameter", ".csv": "csv"}.get(path.suffix.lower(), "sheet")
    return f"{name}:{kind}"


#: a sheet entry's source as :func:`standard_profile` writes it, ``"<sheet>:<kind>!<cell>"`` (:func:`_sheet_label`)
_SHEET_SOURCE = re.compile(r"^(?P<sheet>[^!]+):(?:COM_Settings|parameter|csv|sheet)!")


def _sheet_named(profile: Profile) -> str:
    """The sheet a profile's entries were read from, as their sources name it (its file name, or the label it was read with); ``""``
    when no entry names one.

    Examples
    --------
    >>> _sheet_named(Profile("p", "standard", {"f_b": Parameter("f_b", 53.125, "", "kr.csv:csv!B2")}))
    'kr.csv'
    >>> _sheet_named(Profile("d", "design", {"N_qb": Parameter("N_qb", 6, "bit", "datasheet")}))
    ''
    """
    for p in profile.parameters.values():
        m = _SHEET_SOURCE.match(str(p.source))
        if m:
            return m.group("sheet")
    return ""


def _numbers(value) -> np.ndarray | None:
    """The numbers a sheet value holds (text evaluated by :func:`linkelf.io.com_params.eval_numeric_text`), or None
    for text that is not numeric."""
    if isinstance(value, str):
        try:
            value = CP.eval_numeric_text(value)
        except ValueError:
            return None
    try:
        a = np.asarray(value, dtype=float)
    except (TypeError, ValueError):
        return None
    return a


def standard_profile(config, *, name: str, annex: str, standard: str = "", annex_source: str = "",
                     noise_set: str = "standard", procedures: Iterable[ProcedureOverride] = (),
                     label: str | None = None, command: dict | None = None) -> Profile:
    """A standard profile from a COM config sheet.

    Parameters
    ----------
    config : str or Path
        The config: the official .xlsx (sheet ``COM_Settings``), or a .mat / .csv holding the same cell.
    name : str
        The profile's name (e.g. a catalog name, :mod:`linkelf.profiles.catalog`).
    annex : {"93A", "93A+ck", "178A"}
        The annex the standard invokes for COM.
    standard : str
        The standard and draft it follows (recorded as the ``standard`` parameter).
    annex_source : str
        Where the annex comes from (a clause and table, or the config sheet for a draft).
    noise_set : {"standard", "physical"}, default "standard"
    procedures : iterable of ProcedureOverride
        Methods chosen per procedure in place of the annex's (with ``method``), or described changes.
    label : str, optional
        How the config is named in the sources (default: its file name).
    command : dict, optional
        The command line's controls when reading the sheet (default: frequency domain, no test mode).

    Returns
    -------
    Profile
        kind ``"standard"``: one parameter per sheet entry read (named as in the sheet; package
        block entries as ``"<block>/<name>"``) with source ``"<file>:<sheet>!<cell>"``, plus
        ``annex``, ``modulation``, ``noise_set`` and ``standard``; limits on the swept settings
        (:data:`SWEPT`).

    Raises
    ------
    ValueError
        An unknown annex, noise set or method.
    """
    if annex not in ANNEXES:
        raise ValueError(f"annex must be one of {ANNEXES}, not {annex!r}")
    if noise_set not in NOISE_SETS:
        raise ValueError(f"noise_set must be one of {NOISE_SETS}, not {noise_set!r}")
    procedures = tuple(procedures)
    profile_methods(Profile("check", "standard", {"annex": Parameter("annex", annex)}, overrides=procedures))
    path = Path(config)
    where = _sheet_label(path, label)
    sheet = CP.load_parameter_sheet(path)
    entries, _ = CP.sheet_entries(sheet, dict(command or _COMMAND))
    params: dict[str, Parameter] = {}
    limits: dict[str, tuple[float, float]] = {}
    for e in entries:
        params[e.key] = Parameter(e.key, e.value, "", f"{where}!{e.cell}")
        if not e.block and SWEPT.match(e.name):
            a = _numbers(e.value)
            if a is not None and a.size > 1 and np.all(np.isfinite(a)):
                limits[e.key] = (float(np.min(a)), float(np.max(a)))
    levels = next((e for e in entries if e.key.lower() == "l" and not e.block), None)
    if levels is None:
        raise ValueError(f"{path.name}: no L (signal levels) in the sheet")
    params["annex"] = Parameter("annex", annex, "", annex_source)
    params["modulation"] = Parameter("modulation", modulation_name(levels.value), "",
                                     f"{where}!{levels.cell} (L = {levels.value:g})")
    params["noise_set"] = Parameter("noise_set", noise_set, "", "standard profile: the standard's noise "
                                    "definitions" if noise_set == "standard" else "")
    params["standard"] = Parameter("standard", standard, "", annex_source)
    return Profile(name, "standard", params, limits, procedures)


def profile_annex(profile: Profile | None) -> str | None:
    """The annex a profile names, or None (no profile, or a profile without one, such as a design's).

    Examples
    --------
    >>> profile_annex(Profile("p", "standard", {"annex": Parameter("annex", "93A+ck")}))
    '93A+ck'
    >>> profile_annex(Profile("d", "design")) is None
    True
    """
    if profile is None or "annex" not in profile.parameters:
        return None
    annex = profile.value("annex")
    if annex not in ANNEXES:
        raise ProfileConflict(f"{profile.name}: annex must be one of {ANNEXES}, not {annex!r}")
    return annex


def method_overrides(profile: Profile) -> tuple[ProcedureOverride, ...]:
    """The procedure overrides of ``profile`` that choose a named method (in order)."""
    return tuple(o for o in profile.overrides if o.method)


def profile_methods(profile: Profile) -> AnnexMethods | None:
    """The methods a profile selects: its annex's bundle with each method override applied in order.

    Returns None when the profile names no annex (the engine then infers one, as without a profile).

    Raises
    ------
    ProfileConflict
        An override names an unknown procedure or method.

    Examples
    --------
    >>> p = Profile("dj-c2m", "standard", {"annex": Parameter("annex", "178A")},
    ...             overrides=(ProcedureOverride("noise_placement", "FV-LMS receiver", method="slicer"),))
    >>> m = profile_methods(p)
    >>> m.annex, m.fom_xtalk, m.noise_placement
    ('178A', 'spectral', 'slicer')
    """
    annex = profile_annex(profile)
    if annex is None:
        return None
    methods = annex_methods(annex)
    for o in method_overrides(profile):
        try:
            methods = methods.with_method(o.step, o.method)
        except ValueError as e:
            raise ProfileConflict(f"{profile.name}: {e}") from e
    return methods


@dataclass(frozen=True)
class ProfileRecord:
    """What a result records about the profile it used (:func:`profile_record`)."""

    names: tuple[str, ...]                  #: the profile's name ("standard+design" when combined)
    annex: str                              #: "" when the profile names none
    methods: tuple[tuple[str, str], ...]    #: (procedure, method) for :data:`~linkelf.core.methods.PROCEDURES`
    overrides: tuple[str, ...]              #: one line per procedure override, method choices first
    noise_set: str                          #: "" when the profile names none


def profile_record(profile: Profile) -> ProfileRecord:
    """The profile's names, annex, methods and procedure overrides, as a result's provenance records them.

    Examples
    --------
    >>> p = Profile("802.3ck-KR", "standard", {"annex": Parameter("annex", "93A+ck")})
    >>> r = profile_record(p)
    >>> r.names, r.annex, dict(r.methods)["dfe_bank_placement"]
    (('802.3ck-KR',), '93A+ck', 'ck_greedy')
    """
    m = profile_methods(profile)
    lines = []
    for o in method_overrides(profile):
        lines.append(f"procedure {o.step} = {o.method}: {o.description}" + (f" [{o.source}]" if o.source else ""))
    for o in profile.overrides:
        if not o.method:
            lines.append(f"procedure {o.step}: {o.description}" + (f" [{o.source}]" if o.source else ""))
    lines += profile.replaced
    noise = profile.parameters.get("noise_set")
    return ProfileRecord(names=(profile.name,), annex=m.annex if m else "",
                         methods=tuple(m.as_dict().items()) if m else (), overrides=tuple(lines),
                         noise_set=str(noise.value) if noise is not None else "")


def _cell_value(v):
    """A profile value as a sheet cell holds it: text, float, or bracket text for an array (``[1.0, 2.0; 3.0, 4.0]``)."""
    if isinstance(v, str):
        return v
    a = np.asarray(v, dtype=float)
    if a.ndim == 0:
        return float(a)
    if a.ndim == 1:
        return "[" + ", ".join(repr(float(x)) for x in a) + "]"
    return "[" + "; ".join(", ".join(repr(float(x)) for x in row) for row in a) + "]"
