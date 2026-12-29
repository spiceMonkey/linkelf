"""What the server reads from the package: the profiles, the reference designs, the block types, and how a kept link is built,
edited, configured and checked.

Nothing here computes a physical quantity: each function calls the package's own (the catalogs, the profiles, the builders,
:meth:`Link.with_settings <linkelf.blocks.link.Link.with_settings>` and its edits, :func:`~linkelf.system.config.configure`) and says what it answered;
what the engines would refuse is :mod:`~linkelf.mcp_server.checks`'s, which, like the engines, reads no profile.

**Profiles** come in families (:data:`FAMILIES`), each a catalog of the package; a profile's id is ``<family>/<name>``, since one
name can stand in several families (``802.3-2022-140-100GBASE-DR`` is a TDECQ, a stressed receiver and an optical cabling profile).
The ``sheet`` family is the catalog of :func:`linkelf.profiles.catalog.catalog`: a standard's channel and reference receiver, whose
values a config sheet gives (the IEEE 802.3 working group's, by its file name) or, for the clauses entered, the clause's parameter
table with the sheet supplying the rest; without a sheet the table's rows are what the package holds. The ``design`` family is the
reference designs (:data:`DESIGNS`), each a design profile whose values can be changed by name and which names its builder. A
design's pieces given as Touchstone files (its values ending ``_sparams``, each the piece's ``sparams=``)
are files inside the folders the server may read: each is held to them when the link is made, kept by its whole path, and listed in
the link's record with its digest.

**A link's base** is how it was first made: ``{"kind": "reference"}``, a standard's reference link on a channel
(:func:`~linkelf.system.reference.reference_link`); ``{"kind": "profile"}``, the link a profile describes, built by
:func:`~linkelf.system.build.build_link` with its corner, part and variants (``options``); or ``{"kind": "blocks"}``, blocks given
one by one. Its **operations** are the typed edits of ``edit_link``: ``set`` (knobs),
``bypass``, ``insert``, ``remove``, ``replace``, ``circuit`` (a block's circuit sized and attached,
:mod:`~linkelf.mcp_server.circuits`), and the two swaps, ``swap_channel`` and ``swap_profile``, which make the base again on
the new channel or profile and apply the link's earlier operations to it in order. No operation runs code it is given: a block is
named by its type, one of :func:`~linkelf.blocks.base.block_types`, with its fields as the link spec writes them.
"""

from __future__ import annotations

import dataclasses
import importlib
import json
import warnings
from dataclasses import dataclass
from typing import Callable

from linkelf.blocks import Link, LinkError, block_types
from linkelf.blocks.spec import decode
from linkelf.core.types import TimeBase
from linkelf.mcp_server.store import RECORD_FORMAT, StoreError, Workspace, file_sha256, spec_paths
from linkelf.mcp_server.views import plain
from linkelf.profiles import Profile, ProfileConflict

__all__ = ["OPS", "ToolError", "Family", "FAMILIES", "Design", "DESIGNS", "split_profile_id", "profile_summary", "family_entries",
           "describe_profile", "profile_ref", "make_profile", "profile_id_of", "make_block", "design_base", "build_solves", "build_base",
           "apply_op", "made_whole", "block_whole", "loop_sets", "remade", "make_record", "rebuild", "configured", "claim", "data_only", "captured", "block_view"]

#: the operations of ``edit_link``
OPS = ("set", "bypass", "insert", "remove", "replace", "circuit", "swap_channel", "swap_profile")


class ToolError(Exception):
    """A tool's refusal: the message says what was wrong and how to put it right."""


# ------------------------------------------------------------------ profile families

@dataclass(frozen=True)
class Family:
    """One family of profiles: its catalog and how a profile of it is made.

    Attributes
    ----------
    name : str
        The family's name, the first part of a profile's id.
    title : str
        What its profiles describe, one line.
    module : str
        The package module that holds the catalog.
    catalog : str
        The catalog function's name in ``module`` (``{name: entry}``).
    profile : str
        The function that makes a profile from a name; empty where the family's values need more (``sheet``: a config sheet) or are
        parameters only (``jtol``).
    """

    name: str
    title: str
    module: str
    catalog: str
    profile: str = ""

    def entries(self) -> dict:
        return getattr(importlib.import_module(self.module), self.catalog)()

    def make(self, name: str) -> Profile:
        return getattr(importlib.import_module(self.module), self.profile)(name)


#: the families of profiles, by name (module notes)
FAMILIES = {f.name: f for f in (
    Family("sheet", "a standard's channel and reference receiver: a config sheet's values, or the clause's parameter table",
           "linkelf.profiles.catalog", "catalog"),
    Family("design", "a reference design of LinkElf: a design profile and the builder of its link, judged against a bit error "
           "ratio target", "linkelf.mcp_server.library", "_design_catalog"),
    Family("tdecq", "an optical PMD's transmitter and dispersion eye closure (TDECQ) test", "linkelf.profiles.tdecq", "tdecq_catalog",
           "tdecq_profile"),
    Family("stressed_rx", "an optical PMD's stressed receiver sensitivity test", "linkelf.profiles.stressed_rx",
           "stressed_rx_catalog", "stressed_rx_profile"),
    Family("optical_cabling", "an optical PMD's fiber optic cabling: its channel's insertion loss, dispersion and reflections",
           "linkelf.profiles.optical_cabling", "optical_cabling_catalog", "optical_cabling_profile"),
    Family("tx_characterization", "an electrical transmitter's characterization at its test point (linear fit, SNDR, jitter)",
           "linkelf.profiles.tx_characterization", "tx_characterization_catalog", "tx_characterization_profile"),
    Family("rx_interference", "an electrical receiver's interference tolerance test", "linkelf.profiles.rx_interference",
           "rx_interference_catalog", "rx_interference_profile"),
    Family("rx_jitter_amplitude", "an electrical receiver's jitter and amplitude tolerance tests",
           "linkelf.profiles.rx_jitter_amplitude", "rx_jitter_amplitude_catalog", "rx_jitter_amplitude_profile"),
    Family("electrical_limits", "an electrical clause's channel and device limits (insertion and return loss, impedance)",
           "linkelf.profiles.electrical_limits", "electrical_limits_catalog", "electrical_limits_profile"),
    Family("cable_assemblies", "a copper cable assembly clause's requirements", "linkelf.profiles.cable_assemblies",
           "cable_assemblies_catalog", "cable_assemblies_profile"),
    Family("error_ratio", "a PMD's error ratio requirement and the path it is judged on", "linkelf.profiles.error_ratio",
           "error_ratio_catalog", "error_ratio_profile"),
    Family("jtol", "a clause's receiver jitter tolerance mask and reference clock recovery unit", "linkelf.profiles.jtol",
           "jtol_catalog"),
    Family("pmd", "a PMD's list of requirements, row by row, with the test that judges each: what judge_pmd reports",
           "linkelf.profiles.compliance", "compliance_catalog"),
)}

#: the longest list of parameters ``describe_profile`` gives whole, characters of JSON; past it the sources and the long values are left
#: to a call that names the parameters, since a client caps a tool's answer
PARAMETERS_SHOWN = 30_000
#: the longest value a shortened list keeps, characters of JSON
_VALUE_SHOWN = 200


def split_profile_id(profile_id: str) -> tuple[Family, str]:
    """``(family, name)`` of a profile id ``<family>/<name>``.

    Raises
    ------
    ToolError
        Not an id, an unknown family, or a name its catalog does not hold.
    """
    fam, sep, name = str(profile_id).partition("/")
    if not sep or fam not in FAMILIES:
        raise ToolError(f"{profile_id!r} is not a profile id: ids read <family>/<name>, the families being {sorted(FAMILIES)}; "
                        "list_profiles gives every id")
    entries = FAMILIES[fam].entries()
    if name not in entries:
        raise ToolError(f"the {fam} family has no profile {name!r}; it has {sorted(entries)}")
    return FAMILIES[fam], name


def _entry_text(entry, *keys) -> str:
    for k in keys:
        v = getattr(entry, k, "")
        if v:
            return str(v)
    return ""


def profile_summary(family: Family, name: str, entry) -> dict:
    """One line of ``list_profiles``: the id, the family, the name, its title, its kind, its status and its document."""
    if family.name == "design":
        return {"id": f"design/{name}", "family": "design", "name": name, "title": entry.title, "kind": "design", "status": "design",
                "document": "LinkElf's reference design"}
    status = _entry_text(entry, "status") or "published"
    return {"id": f"{family.name}/{name}", "family": family.name, "name": name,
            "title": _entry_text(entry, "title") or f"{_entry_text(entry, 'document')} {_entry_text(entry, 'clause')}".strip(),
            "kind": "standard", "status": status, "document": _entry_text(entry, "standard", "document")}


def family_entries(family: str | None = None) -> list[dict]:
    """Every profile of a family (or of all), as :func:`profile_summary` gives it."""
    fams = FAMILIES.values() if family is None else (FAMILIES[family],)
    return [profile_summary(f, n, e) for f in fams for n, e in f.entries().items()]


def _parameters(profile: Profile, names=None) -> list[dict]:
    keep = None if not names else set(names)
    missing = sorted(keep - set(profile.parameters)) if keep else []
    if missing:
        raise ToolError(f"{profile.name} has no parameter {missing}; it has {sorted(profile.parameters)}")
    return [{"name": p.name, "value": plain(p.value), "unit": p.unit, "source": p.source}
            for k, p in profile.parameters.items() if keep is None or k in keep]


def _shortened(rows: list[dict]) -> tuple[list[dict], str]:
    """``(rows, note)``: a long list of parameters with its sources and its long values left out, and what to call for them; the rows as
    they are, and no note, where they fit :data:`PARAMETERS_SHOWN`."""
    if len(json.dumps(rows)) <= PARAMETERS_SHOWN:
        return rows, ""
    cut = [r["name"] for r in rows if len(json.dumps(r["value"])) > _VALUE_SHOWN]
    short = [{**r, "value": "(long: ask for it by name)" if r["name"] in cut else r["value"], "source": ""} for r in rows]
    return short, (f"a long profile ({len(rows)} parameters): their sources are left out here" + (f", and the values of {', '.join(cut)}"
                                                                                                    if cut else "")
                   + "; describe_profile with parameters=[names] gives those whole, and the profile's resource gives every one")


def _limits(profile: Profile) -> list[dict]:
    return [{"name": k, "low": plain(float(lo)), "high": plain(float(hi))} for k, (lo, hi) in profile.limits.items()]


def _com_table(name: str) -> dict | None:
    from linkelf.profiles.com_tables import table_for_catalog

    try:
        t = table_for_catalog(name)
    except ValueError:
        return None
    rows = [{"table": r.table, "row": r.row, "symbol": r.symbol, "value": plain(r.value), "unit": r.unit, "source": r.source,
             **({"class": r.cls} if r.cls else {}), **({"choice": list(r.choice)} if r.choice else {})} for r in t.rows]
    th = t.threshold
    return {"name": t.name, "title": t.title, "document": t.document, "clause": t.clause, "status": t.status, "tables": list(t.tables),
            "threshold": {"value_db": plain(th.value_db), "relation": th.relation, "applies_to": th.applies_to, "source": th.source},
            "choices": sorted(t.choices), "rows": rows}


def _pmd_rows(name: str) -> tuple[list[str], list[str]]:
    """``(notes, rows)`` of a PMD's list: its classes and interfaces, and each requirement as a line: its key, title, subclause, whether
    it is required, and the test that judges it with what the test reads."""
    from linkelf.profiles.compliance import compliance_list
    from linkelf.system.compliance import compliance_tests

    lst = compliance_list(name)
    test = {k: t for t in compliance_tests(lst) for k in t.rows}
    rows = []
    for r in lst.rows:
        t = test.get(r.key)
        how = f"{t.method} reads {', '.join(t.needs) or 'nothing of the subject'}" if t is not None else f"no test ({r.standing})"
        rows.append(f"{r.key}: {r.title} ({r.subclause}); {r.requirement}; {how}")
    entry = FAMILIES["pmd"].entries()[name]
    notes = [f"judge_pmd runs these tests on what it is given and reports every row; PMD {name}, clause {entry.clause}",
             *([f"interfaces: {', '.join(entry.interfaces)}"] if entry.interfaces else []),
             *([f"classes (judge_pmd's pmd_class): {', '.join(entry.classes)}"] if entry.classes else []), *entry.notes]
    return notes, rows


def describe_profile(ws: Workspace, profile_id: str, *, sheet: str | None = None, values: str = "sheet",
                     names=None, whole: bool = False) -> dict:
    """What ``describe_profile`` answers: a profile's values, units, limits and sources (clause citations, never the text). A long list
    of parameters is shortened (:data:`PARAMETERS_SHOWN`) unless ``names`` picks some or ``whole`` asks for every one.

    Raises
    ------
    ToolError
        An unknown id; a sheet for a family that takes none; a sheet the package refuses.
    """
    family, name = split_profile_id(profile_id)
    entry = family.entries()[name]
    out = {**profile_summary(family, name, entry), "notes": [], "parameters": [], "limits": [], "procedures": [], "table": None,
           "needs_sheet": False, "config_templates": [], "judged_by": [], "resource": f"linkelf://profile/{family.name}/{name}"}
    if sheet is not None and family.name != "sheet":
        raise ToolError(f"a config sheet gives the values of a sheet profile only; {profile_id} holds its own")
    if family.name == "sheet":
        out["config_templates"] = list(entry.config_templates)
        out["notes"] = [n for n in (entry.notes, f"annex {entry.annex}: {entry.annex_source}",
                                    f"receiver jitter tolerance: jtol/{entry.jtol}" if entry.jtol else "") if n]
        out["table"] = _com_table(name)
        if sheet is None:
            out["needs_sheet"] = True
            out["notes"].append("its values come from a COM config sheet (the working group's, named in config_templates): give "
                                "sheet= for the profile's values; the table's rows, where the clause's is entered, are the clause's")
        else:
            p = make_profile(ws, profile_ref(ws, profile_id, sheet=sheet, values=values))
            out["parameters"], out["limits"] = _parameters(p, names), _limits(p)
            out["procedures"] = [f"{o.step}: {o.method or o.description} ({o.source})" for o in p.overrides]
        if out["table"] is not None:
            th = out["table"]["threshold"]
            out["judged_by"] = [f"COM {th['relation']} {th['value_db']} dB ({th['source']}), simulated by the statistical engine on the "
                                "clause's reference receiver"]
        return out
    if family.name == "jtol":
        from linkelf.profiles.jtol import jtol_parameters

        params = jtol_parameters(name)
        keep = None if not names else set(names)
        out["parameters"] = [{"name": p.name, "value": plain(p.value), "unit": p.unit, "source": p.source} for p in params.values()
                             if keep is None or p.name in keep]
        out["notes"] = [f"{k}: {plain(getattr(entry, k))}" for k in ("table", "path", "test_point", "calibration") if getattr(entry, k, "")]
        return out
    if family.name == "pmd":
        if names:
            raise ToolError(f"{profile_id} holds requirements, not parameters: ask for it without parameters")
        out["notes"], out["procedures"] = _pmd_rows(name)
        return out
    p = DESIGNS[name].profile() if family.name == "design" else family.make(name)
    out["parameters"], out["limits"] = _parameters(p, names), _limits(p)
    said = ""
    if not names and not whole:
        out["parameters"], said = _shortened(out["parameters"])
    out["procedures"] = [f"{o.step}: {o.method or o.description} ({o.source})" for o in p.overrides]
    if family.name == "design":
        d = DESIGNS[name]
        out["notes"] = [d.summary, *([d.values_note] if d.values_note else []), f"its link: create_link with from='profile' and profile='{profile_id}'; options "
                        f"{sorted(d.options())}" + ("; a channel of Touchstone files is optional" if d.takes_channel else ""),
                        "every figure a run of it gives is simulated from its blocks' models, never measured", *d.trust]
        out["judged_by"] = list(d.judged_by)
    if said:
        out["notes"] = [*out["notes"], said]
    return out


# ------------------------------------------------------------------ reference designs

@dataclass(frozen=True)
class Design:
    """A reference design: its profile and how it is judged. Its link is the profile's to build
    (:func:`~linkelf.system.build.build_link`), with the corners, parts and variants :func:`~linkelf.system.build.build_options`
    lists.

    Attributes
    ----------
    name, title, summary : str
    profile : callable
        ``profile(**values)``: the design profile, a value of the design changed by its name.
    judged_by : tuple of str
        The figures a run of it reports, first the ones its field reads first; every one
        simulated.
    values_note : str
        What a client most often changes by ``design_values``, in a sentence; empty: nothing to say.
    profile_corner : bool
        The design's run reads its corner from its profile, so the server makes the profile at the corner (:func:`at_corner`) and
        builds the link from that; False: the builder takes the corner, and the run reads the link.
    trust : tuple of str
        How far a result of it may be trusted, in the words of its own page of the guide (or of its profile, where it has none):
        ``describe_profile`` says it, and so does every result (:func:`~linkelf.mcp_server.analyses.plan`). Empty: nothing beyond
        what every simulated figure is.
    """

    name: str
    title: str
    summary: str
    profile: Callable
    judged_by: tuple = ()
    values_note: str = ""
    profile_corner: bool = False
    trust: tuple = ()

    def options(self) -> dict:
        """``{"corner": default, "part": "link", variant: default, ...}``: what ``create_link`` takes as ``options``, every part's
        variants with their defaults (:func:`~linkelf.system.build.build_options`)."""
        from linkelf.system.build import build_options

        o = build_options(self.profile())
        out = {"part": o["parts"][0]} if len(o["parts"]) > 1 else {}
        if o["corners"]:
            out["corner"] = o["corners"][0]
        for part, takes in self.parts().items():
            for k, v in o["variants"].get(part, {}).items():
                if k in takes:
                    out.setdefault(k, v)
        return out

    def parts(self) -> dict:
        """``{part: the options only its build takes}``, the first the one built when none is named; the corner is every part's. A
        variant of the link that the design's run would leave out, building its link again from its profile, is not among them."""
        from linkelf.system._designs import builder_of

        b = builder_of(self.profile())
        kept = {part: frozenset(b.variants.get(part, {})) for part in b.parts}
        if b.rebuilt_with is not None:
            kept[b.parts[0]] &= frozenset(b.rebuilt_with)
        return kept

    @property
    def takes_channel(self) -> bool:
        """Whether its builder takes channel files in place of its own channel (a variant ``channels``)."""
        from linkelf.system.build import build_options

        return any("channels" in v for v in build_options(self.profile())["variants"].values())


def _nrz_profile(**values):
    from linkelf.profiles.nrz_reference import nrz_reference_profile

    return nrz_reference_profile(**values)


def _nrz_optical_profile(**values):
    from linkelf.profiles.nrz_reference import nrz_optical_reference_profile

    return nrz_optical_reference_profile(**values)


def _pam4_profile(**values):
    from linkelf.profiles.pam4_pluggable import pam4_pluggable_profile

    return pam4_pluggable_profile(**values)


def _siph_profile(**values):
    from linkelf.profiles.siph_pluggable import siph_pluggable_profile

    return siph_pluggable_profile(**values)


def _mrm_profile(**values):
    from linkelf.profiles.mrm_cpo_nrz import mrm_cpo_nrz_profile

    return mrm_cpo_nrz_profile(**values)


def _cpx_profile(**values):
    from linkelf.profiles.cpx_400g import cpx_400g_profile

    return cpx_400g_profile(**values)


def _vcsel_profile(**values):
    from linkelf.profiles.vcsel_npo import vcsel_npo_profile

    return vcsel_npo_profile(**values)


def _micro_led_profile(**values):
    from linkelf.profiles.micro_led_npo import micro_led_npo_profile

    return micro_led_npo_profile(**values)


_OPTICAL_TERMS = ("the bit error ratio (BER) at the design point, against the profile's target DER_0",
                  "the received optical modulation amplitude (OMA, outer) and average power at the photodiode",
                  "the receiver sensitivity: the received OMA at which the BER reaches DER_0",
                  "the power margin: the extra optical loss in dB (10 log10 of power) before the photodiode at which the BER reaches "
                  "DER_0")

#: the reference designs, by their profile's name
DESIGNS = {d.name: d for d in (
    Design("nrz-25g-reference", "The NRZ reference link, 25.78125 Gb/s electrical",
           "NRZ at 25.78125 Gb/s over a backplane: a transmitter with a three-tap FFE, the device packages of IEEE 802.3 Annex 93A, a "
           "CTLE, a 14-tap DFE and a bang-bang clock recovery; the COM parameters of IEEE Std 802.3-2022 Table 93-8 under the sheet's "
           "names, judged against a bit error ratio target, no clause's compliance",
           _nrz_profile, judged_by=("the bit error ratio (BER) at the design point, against the profile's target DER_0 (1e-12 by default)",
                      "the margin at the target, in dB (the walk's figure in the form of IEEE 802.3 Annex 93A)",
                      "the clock recovery's jitter transfer and jitter tolerance against an illustrative mask")),
    Design("nrz-optical-reference", "The optical NRZ reference link, 64 GBd",
           "NRZ at 64 GBd from an EML at 1310 nm over 10 km of single-mode fiber, a photodiode and a TIA, then the electrical NRZ "
           "reference link's CTLE, 14-tap DFE and bang-bang clock recovery; judged against a bit error ratio target, no clause's "
           "compliance", _nrz_optical_profile, judged_by=(*_OPTICAL_TERMS, "the worst margin at the target, in dB, second")),
    Design("pam4-100g-pluggable", "The 100G PAM4 pluggable reference design, 53.125 GBd, O band",
           "a 100GBASE-FR1-class module at 100 Gb/s per lane: the host's SerDes, its channel, the module's linear driver and EML, 2 km "
           "of single-mode fiber, the photodiode and TIA, and the host's receiver (AC coupling, CTLE, a jittered sampler, an ADC, a "
           "receiver FFE and a slicer with a DFE); the transmitter judged by TDECQ, the link end to end by its bit error ratio",
           _pam4_profile, judged_by=(*_OPTICAL_TERMS, "TDECQ of the transmitter through the 100GBASE-DR reference receiver",
                      "the slicer margin (at 1e-4), second: each level's distance to its threshold over the reach of its tail at "
                      "1e-4, the worst side, in dB; the form of the figure 802.3 judges electrical channels by, kept to compare "
                      "receiver choices")),
    Design("pam4-200g-siph-pluggable", "The 200G PAM4 silicon-photonics pluggable reference design, 106.25 GBd, 1311 nm",
           "a lane of an 800GBASE-DR4-class module at 200 Gb/s per lane: the module DSP's transmitter (a 9-tap FFE, a DAC) driving a "
           "silicon depletion Mach-Zehnder directly through its package, a board trace and a bump, a DFB laser shared by four lanes, "
           "500 m of single-mode fiber, a germanium photodiode and a TIA, and the DSP's receiver (AC coupling, CTLE, a jittered "
           "sampler, an ADC, a receiver FFE and a DFE); the transmitter judged by TDECQ, the link end to end by its bit error ratio",
           _siph_profile, judged_by=(*_OPTICAL_TERMS, "TDECQ of the transmitter through the 800GBASE-DR4 reference receiver, and its "
                      "OMA, extinction ratio, average power and transition time against the transmitter's limits",
                      "the slicer margin (at 1e-4), second: each level's distance to its threshold over the reach of its tail at "
                      "1e-4, the worst side, in dB; the form of the figure 802.3 judges electrical channels by, kept to compare "
                      "receiver choices")),
    Design("nrz-200g-mrm-cpo", "The micro-ring co-packaged NRZ reference design, 53.125 GBd per wavelength, 1308 to 1315 nm",
           "a lane of an OCI-type optical engine beside a switch or an accelerator, 200 Gb/s per fiber direction as four wavelengths of "
           "NRZ: an external laser source, a driver on a silicon depletion micro-ring through the package's crossing, the group's other "
           "three lanes on the same bus, single-mode fiber with its reflections, a demultiplexing ring, a germanium photodiode and a "
           "TIA through the receive crossing, a CTLE, a DFE and a digital clock recovery; the transmitter judged by TDEC and the OCI's "
           "transmitter rows at TP2, the link end to end by its bit error ratio and its receiver sensitivity",
           _mrm_profile,
           judged_by=("the bit error ratio (BER) at the design point, against the profile's target 2.4e-4",
                      "the received optical modulation amplitude (OMA) and average power at TP3, the receiver's input",
                      "the receiver sensitivity: the received OMA at TP3 at which the BER reaches the target, against the OCI's limit, "
                      "the larger of -8.2 dBm and the transmitter's TDEC less 9.6 dB",
                      "the power margin: the extra optical loss in dB (10 log10 of power) before the receiver at which the BER reaches "
                      "the target",
                      "TDEC of the transmitter through the OCI's reference receiver, with OMA - TDEC, OMA, extinction ratio, transition "
                      "time, overshoot and RIN_OMA (with the test's 21.4 dB of return loss) against the OCI's transmitter rows"),
           values_note="design_values most often changed: integration '2p5d' (the dies side by side on an interposer, the default) or "
                       "'3d' (the electrical die bonded on the optical one; the driver's edge is then 10 ps unless driver_edge_s is "
                       "given too), driver_edge_s (the driver's 20 to 80 % edge, s), tx_driver_model 'system' or 'circuit' (the "
                       "driver solved as a transistor circuit, of tx_driver_topology at driver_swing_vpp), tx_device_table and "
                       "rx_device_table (a device table's name, or a table file's path in an allowed folder), dfe_taps, "
                       "tia_bandwidth_hz, fiber_length_m; and variant, a named set of values",
           profile_corner=True),
    Design("pam4-400g-cpx-dr-tfln", "The 400G PAM4 co-packaged or near-package link for exploration, 212.5 GBd, 1311 nm",
           "a 400 Gb/s lane of the Open CPX type: the host's transmitter (a 6-bit DAC, a 5-tap FFE, precoding), its board trace and the "
           "module's socket, a linear driver on a thin-film lithium niobate Mach-Zehnder fed by an external laser, 500 m of single-mode "
           "fiber, a photodiode and a TIA, the way back to the host, and the host's receiver, a 21-tap FFE with a 1-tap DFE or an MLSD; "
           "co-packaged and near-package are this one link, set apart by the host's loss; an exploration, no standard's compliance",
           _cpx_profile,
           judged_by=("the bit error ratio (BER) at the slicer, counted after the precoding's decoder, against the profile's target 2.4e-4",
                      "the slicer SNR its receiver was solved to, and the received optical modulation amplitude (OMA, outer) at the "
                      "photodiode",
                      "TDECQ at the modulator's output as an exploration figure, through a reference receiver scaled from the 200G one: no "
                      "limit is judged"),
           values_note="the host's loss is the corner c2m_5db (5 dB more between host and module) or design_values c2m_loss_db, any loss; "
                       "the receiver is the option detector, 'dfe' or 'mlsd', with alpha, its target 1 + alpha D, and precoding; "
                       "design_values most often changed: channel_loss_db (which moves the received power), tia_noise_a_per_rthz, "
                       "mzm_length_m, driver_bandwidth_hz, fiber_length_m",
           profile_corner=True,
           trust=("how far to trust it: a link for exploration; no standard exists at 400 Gb/s per lane, so nothing is judged for "
                  "compliance",
                  "several of its values are assumptions no source to hand pins, the TIA's noise (20 pA/rtHz), the electrode's loss and the "
                  "host's trace and socket among them: describe_profile gives each value's status and source",
                  "not modelled: multi-path interference, the laser's phase noise, a dielectric loss of the electrode, the driver's own "
                  "noise, and an inner FEC")),
    Design("nrz-32g-vcsel-npo-mmf", "The 32 Gb/s NRZ micro-VCSEL lane for exploration, 1060 nm over 50 m of multimode fiber",
           "one lane of a parallel near-package or co-packaged optical link: a 1060 nm micro-VCSEL driven directly by a push-pull or a "
           "current-steering stage through a bump or a bond wire, 50 m of multimode fiber made for 1060 nm, a photodiode, a TIA, and a "
           "slicer on an ideal clock with a stated jitter; no equalizer and no error correction; an exploration, no standard's compliance",
           _vcsel_profile,
           judged_by=("the margin at the target 1e-12, in dB of received light, read bit by bit: every bit's own value and its own noise at "
                      "the slicer, the laser's larger at its bright level; the verdict is this reading's",
                      "the receiver sensitivity: the received OMA at which that reading reaches the target",
                      "errors counted at the less light where the reading gives 1e-3 and 3e-4, which bear the reading out or leave the "
                      "verdict not proven",
                      "the energy a bit, from the laser to the slicers, by part"),
           values_note="corners: driver and package (push_pull_wire, steering_same_drive, steering_bump, steering_wire), the "
                       "least-energy points (least_energy, least_energy_wire), a slow drive (slow_drive), the laser's response read the "
                       "other way (electrical_reading) and another fiber (single_mode, om4); design_values most often changed: "
                       "driver_type 'push-pull' or 'current steering', package 'flip_chip_bump' or 'wirebond', laser_bias_a, "
                       "laser_swing_a, extra_pole_hz, fiber_length_m, tia_z_t_ohm, tia_bandwidth_hz, rx_clock_rj_ui",
           profile_corner=True,
           trust=("how far to trust its margin: not far. No standard fits such a lane; against published 1060 nm links the models meet 10 "
                  "of 18 comparisons, and each of the 8 misses is in the models' favour",
                  "the default lane keeps 5.3 of its 8.4 dB with the slowness one published eye asks for (corner slow_drive): take the lane "
                  "as plausible and its margin as not shown",
                  "not in any figure: crosstalk between lanes, the spread from lane to lane, skew, the clock's lane, mode partition noise, "
                  "light reflected into the laser, aging")),
    Design("nrz-4g-micro-led-npo", "The 4 Gb/s NRZ micro-LED lane for exploration, 430 nm over 10 m of multimode fiber",
           "one lane of a wide, slow optical link: a blue micro-LED driven directly, 10 m of multimode fiber of its own, a lateral silicon "
           "photodiode behind a lens with its TIA beside it, and a slicer on an ideal clock with a stated jitter; no equalizer, with no "
           "error correction or for the threshold of a light code across the channels; an exploration, no standard's compliance",
           _micro_led_profile,
           judged_by=("the margin at the target (1e-12, or the corner's), in dB of received light, read bit by bit; the verdict is this "
                      "reading's, since no count reaches such a target",
                      "the receiver sensitivity: the received OMA at which that reading reaches the target",
                      "errors counted at the lane's own power, which can only prove a fail",
                      "the energy a bit, from the diode to the slicer, by part"),
           values_note="corners: light_fec (the target 1.3e-7 that a light code brings to 1e-12, whose payload bit costs 46/40 of a "
                       "lane's), corrected (2e-4, a host's own code), the steered driver (steering, steering_light_fec) and an "
                       "illumination fiber (illumination_fiber, illumination_fiber_light_fec), each with its own solved diode; "
                       "design_values most often changed: fiber_length_m, led_width_m, led_diameter_m, led_bias_a, led_swing_a, "
                       "launch_loss_db, pd_quantum_efficiency, rx_lens_aperture, tia_z_t_ohm",
           profile_corner=True,
           trust=("how far to trust it: these are a model's estimates, not a measured link's; no standard fits such a lane, and several of "
                  "its values no source prints",
                  "one of those values changed at a time moves the energy over about 0.6 to 1.7 pJ a bit with no code (0.93 as it stands) and "
                  "0.5 to 1.3 pJ a bit of payload with the light code (0.77), and further with no lens at the photodiode or with the "
                  "published kind of fiber",
                  "against what is published: one receiver array needs 12 to 16 dB more light than the one here, a miss on the model's side; "
                  "and the lane is 7.8 dB short of a link announced in 2025",
                  "not in any figure: crosstalk between channels, the spread from channel to channel, the clock's channel, aging, heat in the "
                  "diode, and the code's own logic")),
)}


def at_corner(ref: dict, base: dict) -> tuple[dict, dict]:
    """A design link's ``(profile, base)`` with its corner where the design's run reads it: for a design of ``profile_corner`` the
    corner is the profile's, a ``corner`` among its values, and ``base``'s options name the same one; any other design's are as
    given. A corner among the values wins over the options'."""
    d = DESIGNS[ref["name"]]
    if not d.profile_corner:
        return ref, base
    values = dict(ref["values"])
    default = d.options()["corner"]
    corner = values.pop("corner", None) or base["options"].get("corner") or default
    if corner != default:
        values["corner"] = corner
    return {**ref, "values": values}, {**base, "options": {**base["options"], "corner": corner}}


def _design_catalog() -> dict:
    return dict(DESIGNS)


# ------------------------------------------------------------------ profiles of a kept link

def _sheet_ref(ws: Workspace, sheet: str) -> dict:
    try:
        real = ws.readable(sheet, "config sheet")
    except StoreError as e:
        raise ToolError(str(e)) from None
    return {"path": str(real), "sha256": file_sha256(real)}


#: the ending of a design's values that name Touchstone files, one piece of its electrical chain each
_SPARAMS_SUFFIX = "_sparams"


def _is_table_file(name: str, value) -> bool:
    """Whether a design value names a device table by a file's path, not by a shipped table's name."""
    from linkelf.devices import device_tables

    return name.endswith("_device_table") and isinstance(value, str) and value not in device_tables()


def _design_value(ws: Workspace, name: str, value):
    """A design value as the record keeps it: a piece's Touchstone files (a name ending ``_sparams``) each
    held to the folders the server may read and kept by its whole path, as :class:`~linkelf.blocks.network.TouchstoneFile` fields;
    a device table given as a file (a name ending ``_device_table``) held and kept the same way; any other value as given. The link's
    record then lists each file with its digest (:func:`make_record`), and a file changed
    since is refused when the link is made again.

    Raises
    ------
    ToolError
        An entry that is not a file entry, or a file outside the allowed folders or missing.
    """
    if _is_table_file(name, value):
        try:
            return str(ws.readable(value, "device table"))
        except StoreError as err:
            raise ToolError(f"design value {name}: {err}") from None
    if not name.endswith(_SPARAMS_SUFFIX):
        return value
    from linkelf.blocks import TouchstoneFile

    data_only(value, f"design value {name}")

    try:
        entries = [TouchstoneFile.of(e) for e in ([] if value is None else [value] if isinstance(value, (str, dict)) else list(value))]
    except (ValueError, TypeError) as e:
        raise ToolError(f"design value {name}: {e}") from None
    out = []
    for e in entries:
        try:
            real = ws.readable(str(e.path), "Touchstone file")
        except StoreError as err:
            raise ToolError(f"design value {name}: {err}") from None
        kept = {f.name: getattr(e, f.name) for f in dataclasses.fields(TouchstoneFile) if getattr(e, f.name) != f.default}
        kept["path"] = str(real)
        if "port_order" in kept and isinstance(kept["port_order"], tuple):
            kept["port_order"] = list(kept["port_order"])
        out.append(kept)
    return out


def profile_ref(ws: Workspace, profile_id: str | None, *, sheet: str | None = None, values: str = "sheet",
                design_values: dict | None = None) -> dict | None:
    """The record's ``profile``: what makes the profile again (module notes of :mod:`~linkelf.mcp_server.store`).

    Raises
    ------
    ToolError
        A family that configures no link, a sheet profile with no sheet, values for a profile that takes none.
    """
    if profile_id is None:
        if sheet is not None or design_values:
            raise ToolError("a sheet or design values belong to a profile: give profile= too")
        return None
    family, name = split_profile_id(profile_id)
    if family.name == "sheet":
        if sheet is None:
            raise ToolError(f"{profile_id}'s values come from a COM config sheet: give sheet= (one of {list(family.entries()[name].config_templates)}, "
                            "or a case's own), inside a folder the server may read")
        if values not in ("sheet", "table"):
            raise ToolError(f"values_from is 'sheet' or 'table', not {values!r}")
        if design_values:
            raise ToolError("design values change a design profile; a sheet profile's are its sheet's")
        return {"family": "sheet", "name": name, "sheet": _sheet_ref(ws, sheet), "values": values}
    if family.name == "design":
        if sheet is not None:
            raise ToolError(f"{profile_id} is a design: it takes no config sheet")
        return {"family": "design", "name": name, "values": {k: _design_value(ws, k, v) for k, v in (design_values or {}).items()}}
    raise ToolError(f"{profile_id} is a {family.name} profile: it judges a test, it does not configure a link; a link takes a sheet or a "
                    "design profile")


def make_profile(ws: Workspace, ref: dict | None) -> Profile | None:
    """The profile a record's ``profile`` names, made again.

    Raises
    ------
    ToolError
        A sheet outside the allowed folders or changed since; values the package refuses (its message).
    """
    if ref is None:
        return None
    if ref["family"] == "sheet":
        from linkelf.profiles import catalog_profile

        try:
            ws.checked_files([ref["sheet"]])
        except StoreError as e:
            raise ToolError(str(e)) from None
        try:
            return catalog_profile(ref["name"], ref["sheet"]["path"], values=ref["values"])
        except (ValueError, KeyError, NotImplementedError) as e:
            raise ToolError(f"the package refuses {ref['name']} on {ref['sheet']['path']}: {e}") from None
    try:
        return DESIGNS[ref["name"]].profile(**{k: data_only(v, f"design value {k}") if k.endswith(_SPARAMS_SUFFIX)    # file entries: plain
                                               else decode(data_only(v, f"design value {k}")) for k, v in ref["values"].items()})
    except (TypeError, ValueError) as e:
        raise ToolError(f"the {ref['name']} profile refuses the values given: {e}") from None


def profile_id_of(ref: dict | None) -> str | None:
    return None if ref is None else f"{ref['family']}/{ref['name']}"


def data_only(value, where: str = "a value"):
    """``value``, a tool's JSON, once every type it names in the link spec's tags is a data type of linkelf: a dataclass or a named
    tuple (``{"__type__": "module:Name"}``), or a block type (``{"__block__": ...}``). The spec's reader builds whatever a tag names;
    from a tool's input it may build data, never call a function.

    Raises
    ------
    ToolError
        A tag that names anything else, or nothing.
    """
    def walk(x):
        if isinstance(x, list):
            for v in x:
                walk(v)
        elif isinstance(x, dict):
            if "__type__" in x:
                name = x["__type__"]
                module, _, qualname = str(name).partition(":")
                target = None
                if module == "linkelf" or module.startswith("linkelf."):
                    try:
                        target = getattr(importlib.import_module(module), qualname, None)
                    except ImportError:
                        target = None
                is_data = isinstance(target, type) and (dataclasses.is_dataclass(target) or
                                                        (issubclass(target, tuple) and hasattr(target, "_fields")))
                if not is_data:
                    raise ToolError(f"{where} names {name!r}: a tag names a data type of linkelf (a dataclass or a named tuple), "
                                    "never a function or anything else")
            extra = sorted(set(x) - {"__type__", "__block__", "fields", "marks"}) if {"__type__", "__block__"} & set(x) else []
            if extra:
                raise ToolError(f"{where} holds {extra} beside a tag's fields, which a link spec does not read: give a block inside another as "
                                "{'type', 'name', 'fields', 'circuit'}")
            if "__block__" in x and x["__block__"] not in block_types():
                raise ToolError(f"{where} names the block type {x['__block__']!r}; list_block_types gives them")
            for v in x.values():
                walk(v)

    walk(value)
    return value


# ------------------------------------------------------------------ building and editing links

def _channel_files(ws: Workspace, handle: str):
    from linkelf.system import ChannelFiles

    try:
        kept = ws.get("channels", handle)
        rec = kept["record"]
        ws.checked_files([f for role in ("thru", "fext", "next") for f in (rec[role] if role != "thru" else [rec[role]])])
    except StoreError as e:
        raise ToolError(str(e)) from None
    return ChannelFiles(rec["thru"]["path"], [f["path"] for f in rec["fext"]], [f["path"] for f in rec["next"]])


def _timebase_of(link: Link) -> TimeBase | None:
    for b in link.blocks.values():
        tb = getattr(b, "timebase", None)
        if isinstance(tb, TimeBase):
            return tb
    return None


def _timebase(spec) -> TimeBase:
    if not isinstance(spec, dict) or not ({"ui_s", "baud_gbd"} & set(spec)):
        raise ToolError("a timebase is {'ui_s': ..., 'samples_per_ui': ...} or {'baud_gbd': ..., 'samples_per_ui': ...}")
    try:
        ui = float(spec["ui_s"]) if "ui_s" in spec else 1e-9 / float(spec["baud_gbd"])
        return TimeBase(ui_s=ui, samples_per_ui=int(spec.get("samples_per_ui", 32)))
    except (TypeError, ValueError) as e:
        raise ToolError(f"timebase {spec}: {e}") from None


def _is_block(v) -> bool:
    """Whether a field's value is a block given as one, ``{"type", "name", "fields"}`` (a transmitter's ``ffe``)."""
    return isinstance(v, dict) and isinstance(v.get("type"), str) and isinstance(v.get("name"), str) and not {"__type__", "__block__"} & set(v)


def make_block(obj: dict, timebase: TimeBase | None):
    """A block from ``{"type", "name", "fields"}``: the type one of :func:`~linkelf.blocks.base.block_types`, its fields as the link
    spec writes them (plain JSON, the spec's tags where a value needs one), ``timebase`` the link's when the type takes one and none is
    given. ``"circuit"`` beside them is a circuit's request (:mod:`~linkelf.mcp_server.circuits`), one its ``resolve`` checked.

    Raises
    ------
    ToolError
        Not such an object, an unknown type, or fields the block refuses (its message).
    """
    if not isinstance(obj, dict) or not isinstance(obj.get("type"), str) or not isinstance(obj.get("name"), str):
        raise ToolError("a block is {'type': <a block type>, 'name': <its name>, 'fields': {...}}; list_block_types gives the types")
    types = block_types()
    cls = types.get(obj["type"])
    if cls is None:
        raise ToolError(f"no block type {obj['type']!r}; list_block_types gives them: {sorted(types)}")
    fields = dict(obj.get("fields") or {})
    if "name" in fields:
        raise ToolError("give the block's name as 'name' beside 'fields', not among them")
    names = {f.name for f in dataclasses.fields(cls)}
    strange = sorted(set(fields) - {f.name for f in dataclasses.fields(cls) if f.init})
    if strange:
        raise ToolError(f"{obj['type']} {obj['name']!r} has no field {strange}; describe_block_type {obj['type']} gives its fields")
    if obj.get("circuit") is None:
        from linkelf.mcp_server.circuits import needs_type

        why = needs_type(obj["type"], fields)
        if why:
            raise ToolError(f"{obj['name']}: {why}")
    if "timebase" in names:
        if "timebase" in fields and isinstance(fields["timebase"], dict) and "__type__" not in fields["timebase"]:
            fields["timebase"] = _timebase(fields["timebase"])
        elif "timebase" not in fields and timebase is not None:
            fields["timebase"] = timebase
    try:
        values = {k: v if isinstance(v, TimeBase) else make_block(v, timebase) if _is_block(v) else decode(data_only(v, f"{obj['type']}.{k}"))
                  for k, v in fields.items()}
        if obj.get("circuit") is None:
            return cls(name=obj["name"], **values)
        from linkelf.mcp_server import circuits

        return circuits.made_with(cls, obj["name"], values, obj["circuit"], timebase)
    except (TypeError, ValueError, KeyError) as e:
        raise ToolError(f"{obj['type']} {obj['name']!r}: {e} (describe_block_type {obj['type']} gives its fields)") from None


def design_base(ref: dict, options: dict, channel: str | None = None) -> tuple[dict, dict]:
    """A design link's ``(profile, base)`` from its profile reference, the ``options`` given (its corner, part and variants) and a
    channel handle: what ``create_link`` keeps, its corner where the design's run reads it (:func:`at_corner`).

    Raises
    ------
    ToolError
        An option the design, or the part, does not take; two corners; a channel for a design that builds its own.
    """
    d = DESIGNS[ref["name"]]
    options = dict(options)
    valued = ref["values"].get("corner")
    if d.profile_corner and valued is not None and options.get("corner", valued) != valued:
        raise ToolError(f"options give the corner {options['corner']!r} and design_values {valued!r}: give one")
    defaults = d.options()
    unknown = sorted(set(options) - set(defaults))
    if unknown:
        raise ToolError(f"{d.name} takes the options {sorted(defaults)}; not {unknown}")
    parts = d.parts()
    part = options.get("part") or next(iter(parts))
    for k in sorted(set(options) - {"part", "corner"} - parts.get(part, set(options))):      # an unknown part: the builder's refusal
        others = [q for q, takes in parts.items() if k in takes]
        raise ToolError(f"{d.name}'s {part} does not take the option {k!r}, which its {' and its '.join(others)} takes: leave it "
                        f"out, or build that part (options {{'part': {others[0]!r}}})")
    if channel is not None and not d.takes_channel:
        raise ToolError(f"{d.name} builds its own channel: it takes no channel handle")
    return at_corner(ref, {"kind": "profile", "options": {**defaults, **options}, "channel": channel})


def build_solves(ws: Workspace, base: dict, ref: dict | None) -> str:
    """Why building a record's base solves a circuit at length, in words, for the design that says so of itself; empty: it does not, so a
    tool builds it in the call."""
    if base["kind"] != "profile" or ref is None:
        return ""
    from linkelf.system._designs import builder_of

    profile = make_profile(ws, ref)
    design = builder_of(profile)
    if design is None or design.solves is None:
        return ""
    return design.solves(profile, base["options"].get("part") or design.parts[0])


def loop_sets(link: Link, key: str) -> str:
    """Why varying the setting ``key`` (``<block>.<knob>``) would show nothing, in words: a clock recovery of the link times its block, so
    a run samples where the loop locks, whatever phase the block holds. Empty: the run takes the setting as it is given."""
    block, _, knob = key.rpartition(".")
    if knob != "phase_samples":
        return ""
    loop = next((r.source for r in link.routes if r.target == block and r.setting == "timing"), None)
    return "" if loop is None else (
        f"{key}: the link's clock recovery ({loop}) sets where {block} samples, at its lock, whatever phase the block holds, so varying it shows "
        "nothing. The link's own run gives the timing opening: the eye's width at the target (eye_width_ui, in the statistical engine) and "
        "its contour (plot kind='eye')")


def remade(ws: Workspace, base: dict, ref: dict | None, history) -> tuple[Link, list[str]]:
    """``(link, warnings)``: the base built again, with its earlier edits applied to it in order.

    Raises
    ------
    ToolError
        What the builder refuses, or an earlier edit that does not apply to the link made again (it names the edit).
    """
    link, said = captured(build_base, ws, base, ref)
    for j, past in enumerate(history):
        try:
            link, w = captured(apply_op, link, past)
        except ToolError as e:
            raise ToolError(f"the link was made again, and its earlier edit {j} ({past.get('op')}) does not apply to it: {e}") from None
        said += w
    return link, list(dict.fromkeys(said))


def build_base(ws: Workspace, base: dict, ref: dict | None) -> Link:
    """The link a record's base makes with its profile.

    Raises
    ------
    ToolError
        What the builder refuses (its message).
    """
    kind = base["kind"]
    try:
        if kind == "reference":
            from linkelf.system import reference_link

            return reference_link(make_profile(ws, ref), _channel_files(ws, base["channel"]), package_case=int(base["package_case"]))
        if kind == "profile":
            from linkelf.system.build import build_link

            from linkelf.system.build import build_options

            profile = make_profile(ws, ref)
            made = build_options(profile)
            o = dict(base["options"])
            corner, part = o.pop("corner", None), o.pop("part", None) or made["parts"][0]
            if DESIGNS[ref["name"]].profile_corner:
                corner = None                                       # the profile is at the corner already (at_corner)
            taken = made["variants"].get(part, {})
            o = {k: v for k, v in o.items() if k in taken}          # each part takes its own variants; the others' defaults stay out
            if base.get("channel") is not None:
                o["channels"] = _channel_files(ws, base["channel"])
            return build_link(profile, corner=corner, part=part, **o)
        if kind == "blocks":
            tb = _timebase(base["timebase"])
            return Link.chain(*(make_block(b, tb) for b in base["blocks"]))
    except ToolError:
        raise
    except (ValueError, NotImplementedError, KeyError, FileNotFoundError) as e:
        raise ToolError(f"the package refuses to build the link: {e}") from None
    raise ToolError(f"no base kind {kind!r}")


def _settings(values: dict) -> dict:
    if not isinstance(values, dict) or not values:
        raise ToolError("set takes settings: {'<block>.<knob>': value, ...}; describe_link gives each block's knobs")
    out = {}
    for key, v in values.items():
        if not isinstance(key, str) or "." not in key:
            raise ToolError(f"{key!r}: a setting's key is '<block>.<knob>'")
        if key.rpartition(".")[2] == "bypass":
            raise ToolError(f"{key!r}: a bypass is its own edit, {{'op': 'bypass', 'block': ..., 'on': true}}, so the link records it")
        out[key] = decode(data_only(v, key))
    return out


def _block(link: Link, name: str):
    if name not in link.blocks:
        raise ToolError(f"the link has no block {name!r}; it has {sorted(link.blocks)}")
    return link.blocks[name]


def _request(op: dict) -> dict:
    """The circuit request of a ``circuit`` edit: what it holds beside the block's name."""
    return {k: v for k, v in op.items() if k not in ("op", "block")}


def made_whole(ws: Workspace, link: Link | None, op: dict) -> dict:
    """``op`` with every circuit request in it checked, and a device table's file read into it (:func:`linkelf.mcp_server.circuits.resolve`):
    what a link's history keeps, so making the link again reads no table.

    Raises
    ------
    ToolError
        What the request's check refuses.
    """
    from linkelf.mcp_server import circuits

    if op.get("op") == "circuit":
        if "block" not in op:
            raise ToolError("circuit needs 'block'")
        kind = type(_block(link, op["block"])).__name__
        return {"op": "circuit", "block": op["block"], **circuits.resolve(ws, kind, _request(op))}
    where = {"insert": "block", "replace": "with"}.get(op.get("op"))
    return op if where is None or not isinstance(op.get(where), dict) else {**op, where: block_whole(ws, op[where])}


def block_whole(ws: Workspace, obj: dict) -> dict:
    """A block's JSON with its circuit's request, if it has one, checked and made whole (:func:`made_whole`)."""
    from linkelf.mcp_server import circuits

    if not isinstance(obj, dict):
        return obj
    out = dict(obj)
    if isinstance(obj.get("fields"), dict):
        out["fields"] = {k: block_whole(ws, v) if _is_block(v) else v for k, v in obj["fields"].items()}
    if obj.get("circuit") is not None:
        out["circuit"] = circuits.resolve(ws, str(obj.get("type")), obj["circuit"])
    return out


def apply_op(link: Link, op: dict) -> Link:
    """``link`` with one of the operations ``set``, ``bypass``, ``insert``, ``remove``, ``replace`` or ``circuit`` (a new link; ``link`` stays).

    Raises
    ------
    ToolError
        An operation the link refuses (its :class:`~linkelf.blocks.link.LinkError` or a block's ``ValueError``), or one that is not
        one of these.
    """
    kind = op.get("op")
    try:
        if kind == "set":
            return link.with_settings(_settings(op.get("settings")))
        if kind == "bypass":
            return link.with_settings({f"{op['block']}.bypass": bool(op.get("on", True))})
        if kind == "insert":
            if ("after" in op) == ("before" in op):
                raise ToolError("insert takes after= or before=, one of them")
            where = {"after": op["after"]} if "after" in op else {"before": op["before"]}
            return link.insert(make_block(op["block"], _timebase_of(link)), path=op.get("path", "through"), **where)
        if kind == "remove":
            return link.remove(op["block"])
        if kind == "replace":
            return link.replace(op["block"], make_block(op["with"], _timebase_of(link)))
        if kind == "circuit":
            from linkelf.mcp_server import circuits

            made = link.replace(op["block"], circuits.attach(_block(link, op["block"]), _request(op), _timebase_of(link)))
            return dataclasses.replace(made, edits=(*link.edits, f"{op['block']} as the circuit {op['topology']}"))
    except ToolError:
        raise
    except KeyError as e:
        raise ToolError(f"{kind} needs {e.args[0]!r}") from None
    except (LinkError, ValueError, TypeError) as e:
        raise ToolError(f"{kind}: {e}") from None
    raise ToolError(f"no operation {kind!r} here; the operations are {list(OPS)}")


def make_record(ws: Workspace, link: Link, ref: dict | None, base: dict) -> dict:
    """The record of a link (module notes of :mod:`~linkelf.mcp_server.store`): its spec, profile, base and the files it reads.

    Raises
    ------
    ToolError
        A link that holds a value with no plain form, or reads a file outside the allowed folders.
    """
    try:
        spec = link.to_spec()
    except TypeError as e:
        raise ToolError(f"the link cannot be kept: {e}") from None
    own = sorted(f"{n} ({type(b).__name__.lstrip('_')})" for n, b in link.blocks.items() if type(b).__name__ not in block_types())
    if own:
        raise ToolError(f"the link cannot be kept: {', '.join(own)} is a block of its design's builder alone, which a link's record cannot name: "
                        "leave out the design value that adds it (the micro-VCSEL lane's extra_pole_hz goes with the push-pull driver)")
    try:
        with ws.guard() as read:                               # what building it again reads, however its blocks hold the paths
            Link.from_spec(json.loads(json.dumps(spec)))
        paths = {ws.readable(p) for p in spec_paths(spec)} | set(read)
        if ref is not None and ref["family"] == "sheet":
            paths.add(ws.readable(ref["sheet"]["path"]))
        tables = set() if ref is None or ref["family"] != "design" else {
            ws.readable(v, "device table") for k, v in ref["values"].items() if _is_table_file(k, v)}
        paths |= tables
    except StoreError as e:
        raise ToolError(str(e)) from None
    except (ValueError, TypeError, KeyError) as e:
        raise ToolError(f"the link cannot be kept: its spec does not build it again ({e})") from None
    files = [{"path": str(p), "sha256": file_sha256(p), **({"what": "device table"} if p in tables else {})} for p in sorted(paths)]
    return {"format": RECORD_FORMAT, "link": spec, "profile": ref, "base": base, "files": files}


def rebuild(ws: Workspace, record: dict) -> Link:
    """The link of a kept record, built again from its spec after its files are checked.

    Raises
    ------
    ToolError
        A file outside the allowed folders or changed since (:class:`~linkelf.mcp_server.store.FileChanged`), or a spec the package
        no longer reads.
    """
    try:
        ws.checked_files(record["files"])
    except StoreError as e:
        raise ToolError(str(e)) from None
    try:
        return Link.from_spec(record["link"])
    except (ValueError, TypeError, KeyError) as e:
        raise ToolError(f"the kept link cannot be built again: {e}; make it again with create_link") from None


# ------------------------------------------------------------------ configure, check, claim

def configured(ws: Workspace, record: dict, link: Link):
    """``(conf, problems, unused)``: the link configured with its profile as its runs configure it, or None and the package's
    refusals."""
    ref = record["profile"]
    try:
        profile = make_profile(ws, ref)
    except ToolError as e:
        return None, [str(e)], []
    try:
        from linkelf.system import configure

        conf = configure(link) if ref is None else configure(link, profile)
    except (LinkError, ProfileConflict, ValueError, NotImplementedError) as e:
        return None, list(getattr(e, "problems", ())) or [str(e)], []
    return conf, [], list(conf.record.unused)


def claim(record: dict, link: Link, profile_value=None) -> tuple[str, list[str]]:
    """``("compliance" or "design", reasons)``: whether a run of the link makes a compliance claim.

    Only a standard's reference link, as :func:`~linkelf.system.reference.reference_link` made it on its channel and with no edit of
    its structure since (``Link.edits`` empty: no bypass, insertion, removal or swap of a block), is the link a profile describes; a
    setting changed is a setting, which the profile's run searches or refuses. Anything else is a design.
    """
    ref, base = record["profile"], record["base"]
    edits = list(link.edits)
    if ref is not None and ref["family"] == "sheet" and base["kind"] == "reference":
        if edits:
            return "design", [f"edited since it was made ({'; '.join(edits)}): no longer the link sheet/{ref['name']} describes, so a "
                              "run of it makes no compliance claim"]
        table = _com_table(ref["name"])
        th = "" if table is None else (f"; the clause's pass threshold: COM {table['threshold']['relation']} "
                                       f"{table['threshold']['value_db']} dB ({table['threshold']['source']})")
        return "compliance", [f"the reference link of sheet/{ref['name']} on its channel, its structure as made{th}"]
    reasons = []
    if ref is not None and ref["family"] == "design":
        target = "" if profile_value is None else f" (DER_0 = {profile_value})"
        reasons.append(f"a reference design, design/{ref['name']}, judged against its target bit error ratio{target}, not a "
                       "clause's compliance")
    elif ref is None:
        reasons.append("a link of blocks given one by one: no standard's profile describes it")
    if edits:
        reasons.append(f"edited since it was made: {'; '.join(edits)}")
    return "design", reasons


def captured(fn, *args, **kwargs):
    """``(value, warnings)``: what ``fn`` returns and the texts of the warnings it gave, in order, each once."""
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        value = fn(*args, **kwargs)
    return value, list(dict.fromkeys(f"{x.category.__name__}: {x.message}" for x in w))


def block_view(link: Link, name: str) -> dict:
    """One block of ``describe_link``: its type, its paths, its settings (small), its stages, its domains and its circuit."""
    from linkelf.mcp_server.circuits import circuit_view

    b = link.blocks[name]
    paths = (["through"] if name in link.through else []) + [a.name for a in link.aggressors if name in a.blocks] + \
            [k for k, v in link.feeds.items() if name in v]
    try:
        stages = [{"kind": type(s).__name__, "name": s.name} for s in b.stages()]
    except NotImplementedError:
        stages = []
    return {"name": name, "type": type(b).__name__, "paths": paths, "bypass": bool(getattr(b, "bypass", False)),
            "settings": {k: plain(v) for k, v in b.settings().items() if k != "bypass"}, "stages": stages,
            "input_domain": b.input_domain, "output_domain": b.output_domain, "circuit": circuit_view(b)}
