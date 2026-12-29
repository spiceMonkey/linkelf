"""How the server shows the package's values: plain JSON, small, with nothing computed.

A tool's answer is read by an assistant whose client caps a tool's output (Claude Code warns at 10,000 tokens), so a value is given as
the package holds it when it is small and summarized when it is not: an array longer than :data:`ARRAY_SHOWN` entries is its shape,
its first and last entries and its least and greatest, never a figure the package did not give. A number keeps its value; a NaN or
an infinity, which JSON lacks, is written as text (``"nan"``, ``"inf"``, ``"-inf"``). A data type of the package is its fields, under
its type's name. Nothing here is physics: the server's numbers are the package's.

A run's result is shown in the terms its field reads (:func:`result_view`): a link's bit error ratio against
its target; an optical link's received OMA, receiver sensitivity, power margin and TDECQ beside it, the slicer margin second; a
time-domain count's errors, bits, ratio and 99 % interval; the CTLE by its peaking with its g_DC beside it. No figure
is a COM figure and no verdict is given against a clause's COM requirement (COM is a benchmark, a sheet an input). Each
figure is the package's own value, written by :func:`plain`, so a finite number reaches the client unchanged, to the bit; the server
picks figures and computes none.

Examples
--------
>>> import numpy as np
>>> plain({"taps": np.array([1.0, -0.25]), "gain": np.float64(2.0), "off": float("inf")})
{'taps': [1.0, -0.25], 'gain': 2.0, 'off': 'inf'}
>>> plain(np.arange(100.0))["shape"]
[100]
"""

from __future__ import annotations

import dataclasses
import math
from pathlib import PurePath

import numpy as np

__all__ = ["ARRAY_SHOWN", "TEXT_SHOWN", "plain", "first_line", "figure", "ctle_view", "result_view", "result_text"]

#: the most entries of an array shown whole
ARRAY_SHOWN = 32
#: the most characters of a text shown whole
TEXT_SHOWN = 2000


def _number(x: float):
    if math.isfinite(x):
        return x
    return "nan" if math.isnan(x) else ("inf" if x > 0 else "-inf")


def _array(a: np.ndarray):
    if a.dtype == object:
        return [plain(v) for v in a.ravel().tolist()] if a.size <= ARRAY_SHOWN else {"shape": list(a.shape), "dtype": "object"}
    if np.iscomplexobj(a):
        if a.size <= ARRAY_SHOWN:
            return {"re": plain(a.real), "im": plain(a.imag)}
        return {"shape": list(a.shape), "dtype": str(a.dtype), "abs_max": _number(float(np.max(np.abs(a)))) if a.size else None}
    if a.size <= ARRAY_SHOWN:
        return [plain(v) for v in a.tolist()] if a.ndim <= 1 else [plain(r) for r in a]
    flat = a.ravel()
    out = {"shape": list(a.shape), "dtype": str(a.dtype), "first": plain(flat[:4]), "last": plain(flat[-4:])}
    if a.dtype.kind in "biuf":
        finite = flat[np.isfinite(flat)] if a.dtype.kind == "f" else flat
        if finite.size:
            out.update(min=plain(finite.min()), max=plain(finite.max()))
    return out


def plain(value):
    """``value`` as small plain JSON (module notes).

    Parameters
    ----------
    value : object
        A number, text, array, sequence, mapping, path, or a dataclass or named tuple of the package.

    Returns
    -------
    object
        Dicts with text keys, lists, text, numbers, booleans and None only.
    """
    if value is None or isinstance(value, (bool, str)):
        return value if not isinstance(value, str) or len(value) <= TEXT_SHOWN else value[:TEXT_SHOWN] + " [...]"
    if isinstance(value, np.generic):
        return plain(value.item())
    if isinstance(value, int):
        return value
    if isinstance(value, float):
        return _number(value)
    if isinstance(value, complex):
        return {"re": _number(value.real), "im": _number(value.imag)}
    if isinstance(value, np.ndarray):
        return _array(value)
    if isinstance(value, PurePath):
        return str(value)
    if isinstance(value, tuple) and hasattr(value, "_fields"):
        return {"type": type(value).__name__, **{k: plain(v) for k, v in value._asdict().items()}}
    if dataclasses.is_dataclass(value) and not isinstance(value, type):
        return {"type": type(value).__name__, **{f.name: plain(getattr(value, f.name)) for f in dataclasses.fields(value)}}
    if isinstance(value, dict):
        return {str(k): plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, set, frozenset)):
        items = sorted(value, key=repr) if isinstance(value, (set, frozenset)) else list(value)
        if len(items) > ARRAY_SHOWN and all(isinstance(v, (int, float, np.number)) and not isinstance(v, bool) for v in items):
            return _array(np.asarray(items))
        return [plain(v) for v in items]
    if callable(value):
        return f"<{getattr(value, '__name__', type(value).__name__)}>"
    return repr(value)[:TEXT_SHOWN]


def first_line(doc: str | None) -> str:
    """The first sentence-line of a docstring, or ``""``.

    Examples
    --------
    >>> first_line("The CTLE.\\n\\nMore.")
    'The CTLE.'
    """
    for line in (doc or "").strip().splitlines():
        if line.strip():
            return line.strip()
    return ""


# ------------------------------------------------------------------ a run's result in the field's terms

_UNITS = (("pj_per_bit", "pJ/bit"), ("_db_per_hz", "dB/Hz"), ("_ps", "ps"), ("_dbm", "dBm"), ("_db", "dB"), ("_dB", "dB"), ("_ghz", "GHz"), ("_hz", "Hz"), ("_ui", "UI"), ("_v", "V"), ("_w", "W"),
          ("_pct", "%"), ("_s", "s"))


def _unit(name: str) -> str:
    for suffix, unit in _UNITS:
        if name.endswith(suffix):
            return unit
    return ""


def figure(name: str, value, what: str) -> dict:
    """One figure of a result: its name as the package names it (its unit in the name), its value as the package gave it (:func:`plain`:
    a finite number unchanged, to the bit), its unit, and what it is, in words."""
    return {"name": name, "value": plain(value), "unit": _unit(name), "what": what}


def ctle_view(link) -> dict | None:
    """The CTLE of ``link`` by its peaking, the largest gain over DC up to f_baud
    (:attr:`Ctle.peaking_db <linkelf.blocks.analog.Ctle.peaking_db>`), with the setting's g_DC beside it, never |g_DC| read as the
    peaking; None for a link with no CTLE."""
    from linkelf.blocks.analog import Ctle

    for name, block in getattr(link, "blocks", {}).items():
        if isinstance(block, Ctle):
            try:
                g_dc = float(block.dc_gain_db)
            except (TypeError, ValueError, IndexError, AttributeError):
                g_dc = None
            return {"block": name, "peaking_db": float(block.peaking_db), "g_dc_db": g_dc, "index": plain(block.index),
                    "bypass": bool(block.bypass)}
    return None


def _first(x):
    """A figure the package gives as a list of one (a walk's ``margin_db``) as that one; a longer list as it is."""
    if isinstance(x, (list, tuple, np.ndarray)) and len(x) == 1:
        return x[0]
    return x


def _get(values, *path):
    for k in path:
        if isinstance(values, dict) and k in values:
            values = values[k]
        elif hasattr(values, k):
            values = getattr(values, k)
        else:
            return None
    return values


_OPTICAL_POWER = (("rx_oma_dbm", "the received optical modulation amplitude (OMA, outer) at the photodiode"),
                  ("rx_avg_dbm", "the average received power at the photodiode"),
                  ("launch_oma_dbm", "the launched OMA (outer)"), ("extinction_ratio_db", "the launch's extinction ratio"),
                  ("loss_db", "the optical loss from the modulator to the photodiode"))
#: the micro-ring link's, whose receiver's input is TP3
_MRM_POWER = (("rx_oma_dbm", "the received optical modulation amplitude (OMA) at TP3, the receiver's input"),
              ("rx_avg_dbm", "the average received power at TP3"), ("tp2_oma_dbm", "the launched OMA at TP2"),
              ("extinction_ratio_db", "the launch's extinction ratio"))

#: the TDEC run's figures with a row of the interface's, in the order read, then those read after
_TDEC_LEAD = (("tdec_db", "TDEC, on the profile's TDEC pattern"), ("oma_minus_tdec_dbm", "the OMA less TDEC"), ("oma_dbm", "the launched OMA"),
              ("extinction_ratio_db", "the extinction ratio"),
              ("transition_time_ps", "the transition time, 20 to 80 %, the slower of the two edges"),
              ("overshoot_pct", "the larger of the overshoot and the undershoot, at a hit ratio of 1e-2"),
              ("rin_oma_db_per_hz", "RIN_OMA, the noise on the two levels over the OMA"))
_TDEC_SECOND = (("average_power_dbm", "the average launch power"), ("tdec_pattern_difference_db", "TDEC's difference between the two patterns"),
                ("tdec_prbs13_db", "TDEC on PRBS13"), ("rin_oma_se_db", "RIN_OMA's standard error"),
                ("rin_oma_no_reflector_db_per_hz", "RIN_OMA with no reflector past the transmitter (not the test's)"))


#: a lane's own reading of its target, bit by bit (``values["reading"]``): the figures read first, then those read after
_READING_LEAD = (("margin_db", "the margin at the target, by the reading: the light in hand, 10 log10 of its power, before the bit error ratio "
                               "reaches the target; the verdict is its"),
                 ("sensitivity_oma_dbm", "the receiver sensitivity: the received OMA at which the reading reaches the target"),
                 ("log10_ber", "the base-10 logarithm of the bit error ratio the reading gives at the lane's own light"),
                 ("rx_oma_dbm", "the received optical modulation amplitude (OMA) at the photodiode"))
_READING_SECOND = (("rx_mean_dbm", "the average received power at the photodiode"), ("launch_oma_dbm", "the launched OMA"),
                   ("extinction_db", "the launched light's extinction ratio"), ("loss_db", "the light's loss from launch to photodiode"),
                   ("eye_open_ui", "the eye's opening in time at the slicer, UI"))


def _reading_figures(lead: list, second: list, notes: list, v: dict, target, verdict, profile):
    """The figures of a lane judged by its own reading, added to ``lead``, ``second`` and ``notes``; its verdict: the run's, or, where the
    run's is its count's alone, the reading's by the rule the design's builder gives (``verdict_of``), but for a count that proves a
    fail."""
    from linkelf.system._designs import builder_of

    rule = getattr(builder_of(profile), "verdict_of", None)
    r = v["reading"]
    lead += [figure(k, r[k], w) for k, w in _READING_LEAD]
    lead += [figure("target", target, "the target bit error ratio, DER_0 (the profile's)"),
             figure("pj_per_bit", r["pj_per_bit"]["total"], "the energy a bit, the parts below together")]
    second += [figure(k, r[k], w) for k, w in _READING_SECOND if k in r]
    second.append(figure("pj_per_bit_by_part", r["pj_per_bit"], "the energy a bit by part, pJ"))
    second += [figure("bit_errors", v["bit_errors"], "bit errors counted at the lane's own light, simulated by the time-domain engine"),
               figure("n_bits", v["n_bits"], "bits counted"), figure("ber", v["ber"], "the counted bit error ratio"),
               figure("interval", list(v["interval"]), "its two-sided 99 % interval; with no error, 0 and the one-sided bound")]
    for i, c in enumerate(v.get("checks") or ()):
        second.append(figure(f"check_{i + 1}", {k: plain(c[k]) for k in ("reading", "ber", "interval", "errors", "n_bits", "x_db", "agrees")},
                             f"errors counted at less light, where the reading gives {c['reading']:g}: whether the count bears it out"))
    basis = v.get("verdict_basis")
    if rule is not None:
        counted, basis = verdict, "the reading, bit by bit, at the lane's own received power"
        verdict = "fail" if counted == "fail" else rule(float(r["margin_db"]))
        notes.append(f"the package's result.verdict is its count's alone, {counted!r}: {v['statement']}, and no count of this length reaches "
                     f"{target:g}")
    notes.append(f"the verdict against the target: {verdict} ({basis}); within 0.2 dB of nothing it is not proven")
    return verdict


def _limited(f: dict, checks) -> dict:
    """A figure with the rows that limit it: each one's bound, its level and whether it is met, as the run judged it."""
    rows = [{"bound": c.bound, "limit": plain(c.limit), "met": bool(c.met)} for c in checks if c.quantity == f["name"]]
    return {**f, "limits": rows} if rows else f


def _found_figures(lead: list, second: list, notes: list, v: dict, plan: dict, walk_ber, eng: str) -> None:
    """The figures of a search at the settings it found, added to ``lead``, ``second`` and ``notes``."""
    if plan["engine"] == "time_domain":
        from linkelf.core.analysis.measure import clustered_interval, count_dispersion

        errors = v["errors"]
        spread = count_dispersion(v)
        lo, hi = clustered_interval(int(errors.bit_errors), int(errors.n_bits), spread, 0.99)
        lead += [figure("ber", errors.ber, f"the bit error ratio counted at the settings found, simulated by {eng}"),
                 figure("bit_errors", int(errors.bit_errors), "bit errors counted there"), figure("n_bits", int(errors.n_bits), "bits counted"),
                 figure("interval", [lo, hi], "its two-sided 99 % interval")]
        if not errors.bit_errors:
            notes.append("no error was counted at the settings found, and candidates with none tie: the first of them is kept. Count more "
                         "symbols, or search in the statistical engine, to tell them apart")
        return
    margins = v.get("margin_db")
    if plan["kind"] == "reference":
        cases = [float(m) for m in np.atleast_1d(np.asarray(margins, dtype=float))]
        lead.append(figure("margin_db", min(cases), f"the slicer margin at the target error ratio at the settings found, the worst package "
                                                    f"case, simulated by {eng}"))
        if len(cases) > 1:
            second.append(figure("margin_by_package_case_db", cases, "the slicer margin of each package case at its own settings, dB"))
        notes.append("the settings are the best by the sheet's figure of merit for each package case; the margin is no verdict against a "
                     "clause: judge_pmd reports a clause's requirements")
        return
    if walk_ber is not None:
        lead.append(figure("ber", walk_ber, f"the bit error ratio at the settings found, simulated by {eng} (its walk)"))
    lead.append(figure("margin_db", _first(margins), f"the slicer margin at the target error ratio there, simulated by {eng}"))


def result_view(result, plan: dict, *, link=None, profile=None, walk_ber=None, standing=None) -> dict:
    """A run's result in the terms its field reads: ``lead`` (the figures read first), ``second`` (those read after),
    ``verdict``, ``target``, ``ctle`` (:func:`ctle_view` of the link at the run's settings) and ``notes``. A design leads with its bit
    error ratio against its target; an optical design, which runs in the time domain, with its count (errors, bits,
    ratio and 99 % interval) and the received OMA, the receiver sensitivity and the power margin beside it, each counted or labelled
    as an extrapolation (TDECQ, or TDEC, is the transmitter's run), its slicer margin from the samples at the slicer second; a link of blocks or
    a sheet's link, run at its settings, with its bit error ratio, the signal's and the noise's amplitudes at the decision second; a
    time-domain count with its errors, bits, ratio and 99 % interval. No figure is a COM figure and no verdict is given against a clause's COM requirement: a sheet is an input. Every figure
    is the package's value, simulated.

    Parameters
    ----------
    result
        What the package's function returned.
    plan : dict
        The job's plan (:func:`~linkelf.mcp_server.analyses.plan`).
    link : Link, optional
        The link the run took, for its CTLE when the result holds no link at its settings.
    profile : Profile, optional
        The run's profile.
    walk_ber : float, optional
        The walk's bit error ratio of a linear link (:func:`~linkelf.system.link_analysis.walk_ber`), where the run
        gave one.
    standing : dict, optional
        A receiver sensitivity against its interface's limit (:func:`~linkelf.system.tdec.judge_sensitivity`), where the run gave one.
    """
    a, e, kind = plan["analysis"], plan["engine"], plan["kind"]
    eng = "the statistical engine" if e == "statistical" else "the time-domain engine"
    v = dict(getattr(result, "values", None) or {})
    lead, second, notes = [], [], []
    verdict, target = getattr(result, "verdict", None), getattr(result, "target", None)
    optical = kind in ("nrz_optical", "pluggable", "mrm")
    powers = _MRM_POWER if kind == "mrm" else _OPTICAL_POWER
    if a == "ber" and isinstance(v.get("reading"), dict):
        verdict = _reading_figures(lead, second, notes, v, target, verdict, profile)
    elif a in ("ber", "sensitivity") and e == "time_domain":
        errors = v.get("errors")
        if errors is not None and "bit_errors" not in v:                  # run_system's count
            from linkelf.core.analysis.measure import clustered_interval, count_dispersion

            spread = count_dispersion(v)
            lo, hi = clustered_interval(int(errors.bit_errors), int(errors.n_bits), spread, 0.99)
            lead += [figure("bit_errors", int(errors.bit_errors), "bit errors counted, simulated by the time-domain engine"),
                     figure("n_bits", int(errors.n_bits), "bits counted"),
                     figure("ber", errors.ber, "the counted bit error ratio"),
                     figure("interval", [lo, hi], "its two-sided 99 % interval (binomial)" if spread == 1.0 else
                            f"its two-sided 99 % interval, widened for errors in bursts (dispersion {spread:.3g})")]
            second.append(figure("symbol_errors", int(errors.symbol_errors), "symbol errors counted"))
        else:
            spread = float(v.get("dispersion") or 1.0)                    # a design's count: its own dispersion beside it
            lead += [figure("bit_errors", v.get("bit_errors"), "bit errors counted, simulated by the time-domain engine"),
                     figure("n_bits", v.get("n_bits"), "bits counted, after the loops settled"),
                     figure("ber", v.get("ber"), "the counted bit error ratio"),
                     figure("interval", list(v.get("interval", ())),
                            "with no error, 0 and the one-sided 99 % bound the verdict takes" if v.get("bit_errors") == 0 else
                            "its two-sided 99 % interval" if spread <= 1.0 else
                            f"its two-sided 99 % interval, widened for errors in bursts (dispersion {spread:.3g})"),
                     figure("target", target, "the target bit error ratio, DER_0 (the profile's)")]
            if v.get("statement"):
                notes.append(f"the count: {v['statement']}")
            if optical and _get(v, "power", "rx_oma_dbm") is not None:
                lead += [figure(k, _get(v, "power", k), w) for k, w in powers[:2]]
            if v.get("oma_pd_dbm") is not None:
                lead.append(figure("oma_pd_dbm", v["oma_pd_dbm"], "the received optical modulation amplitude (OMA, outer) at the photodiode"))
                if math.isfinite(v["slicer_snr_db"]):                     # solved in this run; a run at given settings solves none
                    lead.append(figure("slicer_snr_db", v["slicer_snr_db"], "the slicer SNR its receiver was solved to: the levels' mean "
                                       "square over the error's, the decisions fed back taken as right"))
                notes.append("TDECQ is the transmitter's own run, an exploration figure: analysis='tdecq' on the link's transmitter (options "
                             "{'part': 'transmitter'})")
            if v.get("power_margin_extrapolated_db") is not None:         # a target no count reaches
                lead += [figure("ber_extrapolated", v.get("ber_extrapolated"),
                                "the bit error ratio at the design point by extrapolation: the line of Q against the received power "
                                "through counted points, extended (not counted)"),
                         figure("power_margin_extrapolated_db", v.get("power_margin_extrapolated_db"),
                                "the power margin by the same extrapolation: the extra optical loss at which the line reaches the "
                                "target's Q (not counted)")]
                if v.get("power_margin_extrapolated_interval_db") is not None:
                    lead.append(figure("power_margin_extrapolated_interval_db", list(v["power_margin_extrapolated_interval_db"]),
                                       "its 99 % interval from the counted points' own spread (the line's bend at high power, "
                                       "which reads optimistic, is not in it); the verdict is not proven where it holds 0"))
            if verdict is not None:
                notes.append(f"the verdict against the target: {verdict} ({v.get('verdict_basis') or 'the count, which proves a fail, or a pass only with enough bits'})")
        sens = v.get("sensitivity") if a == "sensitivity" else None
        if sens:
            how = ("by extrapolation from counted points (the line of Q against the received power)" if sens.get("method") != "counted"
                   else "counted")
            if "rx_oma_at_target_dbm" not in sens and v.get("oma_pd_dbm") is not None:
                lead.append(figure("power_margin_db", sens["power_margin_db"], "the power margin: the extra optical loss before the photodiode at "
                                   f"which the bit error ratio reaches the target, {how}, the receiver held as the design point solved it"))
                notes.append("the receiver sensitivity in OMA is oma_pd_dbm less power_margin_db")
            else:
                lead += [figure("rx_oma_at_target_dbm", sens.get("rx_oma_at_target_dbm"),
                                f"the receiver sensitivity: the received OMA at which the bit error ratio reaches the target, {how}"),
                         figure("power_margin_db", sens.get("power_margin_db"),
                                "the power margin: the extra optical loss before the photodiode at which the bit error ratio reaches the "
                                f"target, {how}"),
                         figure("rx_power_at_target_dbm", sens.get("rx_power_at_target_dbm"), "the average received power there")]
            if sens.get("converged") is False:
                notes.append("the search for the receiver sensitivity did not converge: this run gives no sensitivity and no power margin"
                             if not math.isfinite(sens["power_margin_db"]) else
                             "the search for the receiver sensitivity did not converge: read its figures as an estimate, not as the "
                             "sensitivity at the target")
            if standing is not None:
                at = [i for i, f in enumerate(lead) if f["name"] == "rx_oma_at_target_dbm"][0]
                lead[at] = {**lead[at], "limits": [{"bound": "max", "limit": plain(standing["limit_dbm"]), "met": standing["met"]}]}
                word = {True: "met", False: "not met", None: "no verdict"}[standing["met"]]
                notes.append(f"the receiver sensitivity against the interface's limit, {standing['rule']} dBm of OMA ({standing['source']}): "
                             f"{word}: {standing['why']}" + ("" if standing["tdec_needed_db"] is None else
                                                             ", which is analysis='tdec' on the transmitter (options {'part': 'transmitter'})"))
                if standing["sensitivity_interval_dbm"]:
                    second.append(figure("sensitivity_interval_dbm", list(standing["sensitivity_interval_dbm"]),
                                         "the receiver sensitivity's approximate 99 % interval, from the power margin's"))
            if sens.get("power_margin_interval_db") is not None:
                second.append(figure("power_margin_interval_db", list(sens["power_margin_interval_db"]),
                                     "the power margin's approximate 99 % interval from the counts of the trial at the target and "
                                     "its neighbour" if sens.get("method") == "counted" else
                                     "the power margin's 99 % interval from the counted points' own spread (the line's bend at "
                                     "high power, which reads optimistic, is not in it)"))
            second.append(figure("converged", sens.get("converged"), "whether the sensitivity search converged"))
            if sens.get("method") == "counted":
                second.append(figure("trials", [list(t[:4]) for t in sens.get("trials", ())],
                                     "the search's trials: the received power's change, dB, the errors, the bits and the ratio"))
        if optical:
            lead += [figure(k, _get(v, "power", k), w) for k, w in powers[2:] if _get(v, "power", k) is not None]
            if kind == "mrm":
                notes.append("TDEC and the transmitter's other rows are the transmitter's own run: analysis='tdec' on the link's "
                             "transmitter (options {'part': 'transmitter'})")
            if kind == "pluggable":
                notes.append("TDECQ is the transmitter's own run: analysis='tdecq' on the pluggable's transmitter (options {'part': "
                             "'transmitter'})")
        com = _first(v.get("margin_db")) if kind in ("nrz", "nrz_optical", "pluggable", "mrm") else None
        if com is not None:
            what = ("the slicer margin at 1e-4 from the time domain's samples at the slicer: each level's distance to its threshold over "
                    "the reach of its tail at 1e-4, the worst side" if kind == "mrm" else "the COM-style margin (the slicer's, at 1e-4) from the time domain's samples at the slicer: each level's distance to "
                    "its threshold over the reach of its tail at 1e-4, the worst side" if optical else "the slicer margin")
            second.append(figure("margin_db", com, what))
    elif a == "optimize":
        _found_figures(lead, second, notes, v, plan, walk_ber, eng)
    elif a in ("ber", "sensitivity"):
        ber = v.get("ber")
        if kind in ("nrz", "nrz_optical", "pluggable"):
            lead.append(figure("ber", ber, f"the bit error ratio at the design point, simulated by {eng}"))
            lead.append(figure("target", target, "the target bit error ratio, DER_0 (the profile's)"))
        else:                                                             # a link of blocks or a sheet's link, at its settings
            if walk_ber is not None:
                lead.append(figure("ber", walk_ber, f"the bit error ratio at the sampling instant, simulated by {eng} (its walk)"))
            elif ber is not None:
                lead.append(figure("ber", ber, f"the bit error ratio at the decision, simulated by {eng}"))
            else:
                notes.append("no bit error ratio: the walk gives one for a linear link of blocks that ends in a slicer, where its "
                             "number of levels is a power of two (a sheet's link: two levels)")
            if v.get("ser") is not None:
                lead.append(figure("ser", v.get("ser"), "the symbol error ratio at the decision"))
            second += [figure(k, v[k], w) for k, w in (("A_s", "the signal's amplitude at the decision, V"),
                                                        ("A_ni", "the noise and interference's amplitude at the decision, V"))
                       if v.get(k) is not None]
            if kind == "reference":
                if v.get("margin_db") is not None:
                    second.append(figure("margin_db", _first(v["margin_db"]), "the slicer margin at the sheet's target error ratio, with the "
                                         "sheet's transmitter and receiver noise"))
                notes.append("no search of its receiver was made: the link ran at the settings it holds; optimize searches those its sheet "
                             "permits, and keeps the link at the ones it finds")
        com = _first(v.get("margin_db")) if kind == "nrz" else None
        if com is not None:                                               # a design's margin, second, under the package's key
            second.append(figure("margin_db", com, "the slicer margin at the target"))
        eye = v.get("eye") if isinstance(v.get("eye"), dict) else None
        if eye and "height_v" in eye and e == "statistical":
            second += [figure("eye_height_v", eye.get("height_v"), "the eye's height at the target"),
                       figure("eye_width_ui", eye.get("width_ui"), "the eye's width at the target")]
    elif a == "tdecq":
        rep = v.get("tdecq")
        q = dict(getattr(rep, "quantities", {}) or {})
        lead += [figure(k, q[k], w) for k, w in (("tdecq_db", "TDECQ, the largest over the test fiber's corners"),
                                                 ("oma_outer_dbm", "the outer OMA"), ("extinction_ratio_db", "the extinction ratio"),
                                                 ("average_power_dbm", "the average launch power")) if k in q]
        second += [figure(k, val, "as the TDECQ measurement reports it") for k, val in q.items()
                   if k not in ("tdecq_db", "oma_outer_dbm", "extinction_ratio_db", "average_power_dbm")
                   and (rep.checks or math.isfinite(val))]                # an exploration's test leaves TECQ out: no figure of it
        if rep is not None:
            verdict = "no limit judged" if not rep.checks else "every limit met" if rep.passed else "a limit not met"
            notes.append(f"the corner of the largest TDECQ: {rep.worst}; {len(rep.checks)} limit(s) checked")
            if not rep.checks:
                notes.append("an exploration figure: the test is the 200G one scaled to this signaling rate, its reference equalizer a "
                             "proposal's; no standard sets this test or a limit for it")
    elif a == "tdec":
        checks, skipped = tuple(result.checks), dict(result.not_judged)
        lead += [_limited(figure(k, v[k], w), checks) for k, w in _TDEC_LEAD if k in v]
        second += [_limited(figure(k, v[k], w), checks) for k, w in _TDEC_SECOND if k in v]
        phases = v.get("rin_oma_reflector")
        if phases:
            second.append(figure("rin_oma_by_reflector_phase", {k: plain(x["rin_oma_db_per_hz"]) for k, x in phases.items()},
                                 "RIN_OMA with the test's reflector at each phase, dB/Hz; the row's is the worst"))
            notes.append(f"RIN_OMA is read with the test's return loss, a reflector past the transmitter at {len(phases)} phases; the "
                         f"worst is at {v.get('rin_oma_label')}")
        missed = [c.quantity for c in checks if not c.met]
        verdict = (f"a limit not met: {', '.join(missed)}" if missed else f"every limit judged is met ({len(checks)} rows)" if checks else
                   "no limit judged")
        if "rin_oma_db_per_hz" in skipped:
            notes.append("RIN_OMA is reported, not judged: " + skipped["rin_oma_db_per_hz"]
                         + ("" if phases else "; tdec reads it with the reflector by default (rin_test true)"))
        others = sorted(k for k in skipped if k != "rin_oma_db_per_hz")
        if others:
            notes.append(f"rows of the interface's table this run does not read: {', '.join(others)}")
    elif a == "jitter_transfer":
        lead += [figure("bandwidth_hz", result.bandwidth_hz, f"the -3 dB frequency of the jitter transfer, simulated by {eng}"),
                 figure("peaking_db", result.peaking_db, "the jitter transfer's peaking")]
        second += [figure("amplitude_ui", result.amplitude_ui, "the sinusoid's peak (0: the walk's linearized gain)"),
                   figure("gain", result.gain, "the detector gain the loop runs at, per UI")]
    elif a == "jitter_tolerance":
        margins = None if result.margin_db is None else [float(m) for m in np.asarray(result.margin_db)]
        finite = [m for m in (margins or []) if math.isfinite(m)]
        lead.append(figure("worst_margin_db", min(finite) if finite else None,
                           f"the smallest margin of the tolerance over the mask, simulated by {eng}"))
        lead.append(figure("passes", result.passes, "whether every point the mask covers is at or above it"))
        second.append(figure("points", [{"f_hz": float(f), "tolerance_ui": float(t), "mask_ui": None if result.mask is None else
                                         plain(float(m)), "margin_db": None if margins is None else plain(margins[i])}
                                        for i, (f, t, m) in enumerate(zip(result.f_hz, result.tolerance,
                                                                          result.mask if result.mask is not None else result.f_hz))],
                                "per frequency: the largest sinusoid that passed, peak to peak UI, the mask and the margin"))
        notes.append("the mask is illustrative (no standard sets one for these links)")
    at = getattr(result, "link", None)
    ctle = ctle_view(getattr(at, "link", at)) if at is not None else None
    if ctle is None and link is not None:
        ctle = ctle_view(link)
    notes += plan.get("trust", ())
    return {"lead": lead, "second": second, "verdict": verdict, "target": plain(target) if target is not None else None, "ctle": ctle,
            "notes": notes}


def _more_text(summary: dict) -> list[str]:
    """The lines a sweep, a search or a compliance report adds: its table, its settings, its rows."""
    def short(v):
        return "-" if v is None else f"{v:.4g}" if isinstance(v, float) else str(v)

    lines = []
    if "points" in summary:
        name = summary["swept"]["name"]
        shown = [c["name"] for c in summary["swept"]["columns"] if any(not isinstance(pt["figures"].get(c["name"]), (list, dict, type(None)))
                                                                     for pt in summary["points"] if "figures" in pt)]
        lines.append(f"{summary['swept']['analysis']} at each {name}: " + ", ".join(shown))
        lines += [f"- {short(pt['value'])}: " + (f"did not run: {pt['error']}" if "error" in pt else
                                                 ", ".join(short(pt["figures"].get(k)) for k in shown)) for pt in summary["points"]]
    if "found" in summary:
        f = summary["found"]
        lines.append(f"{f['evaluated']:,} of {f['candidates']:,} candidates gave a figure ({f['method']}{', an estimate' if f['estimate'] else ''}); the link found: "
                     f"{f['link']}")
        lines += [f"- {k} = {short(v)}" for k, v in f["settings"].items() if not isinstance(v, (list, dict)) or len(v) <= 8]
    if "report" in summary:
        r = summary["report"]
        lines += [f"- {x['row']}: {x['status']}" + ("" if x["measured"] is None else f", {short(x['measured'])} {x['unit']}".rstrip())
                  + (f" ({x['limit']})" if isinstance(x["limit"], str) else "") for x in r["rows"]]
        lines += [f"- {x['test']} refused its input: {x['why']}" for x in r["refused"]]
        if r["not_run"]:
            lines.append("not run for want of an input: " + "; ".join(f"{x['test']} ({', '.join(x['lacks'])})" for x in r["not_run"]))
    return lines


def _trust(summary: dict) -> list[str]:
    """How far to trust a result of a design for exploration, as its notes say it (:attr:`~linkelf.mcp_server.library.Design.trust`)."""
    from linkelf.mcp_server.library import DESIGNS

    design = DESIGNS.get(str(summary.get("provenance", {}).get("profile") or "").removeprefix("design/"))
    return [n for n in summary.get("notes", ()) if design is not None and n in design.trust]


def result_text(summary: dict) -> str:
    """A few lines of a result's summary for a client that reads only text: the lead figures, the verdict, the CTLE, the warnings."""
    def show(f):
        val = f["value"]
        if isinstance(val, float):
            val = f"{val:.4g}"
        limits = ", ".join(f"{r['bound']} {r['limit']:g}: {'met' if r['met'] else 'no verdict' if r['met'] is None else 'not met'}"
                           for r in f.get("limits", ()))
        return (f"{f['name']} {val}{(' ' + f['unit']) if f['unit'] and not isinstance(f['value'], (list, dict, bool)) else ''}"
                + (f" ({limits})" if limits else ""))

    lines = [f"{summary['job']}: {summary['analysis']} in the {summary['engine'].replace('_', '-')} engine, simulated "
             f"({summary['provenance']['function']})"]
    lines.append("; ".join(show(f) for f in summary["lead"] if f["value"] is not None))
    lines += _more_text(summary)
    if summary.get("verdict"):
        lines.append(f"verdict: {summary['verdict']}")
    if summary.get("second"):
        lines.append("then: " + "; ".join(show(f) for f in summary["second"] if not isinstance(f["value"], (list, dict))))
    if summary.get("ctle"):
        c = summary["ctle"]
        lines.append(f"CTLE {c['block']}: {c['peaking_db']:.2f} dB of peaking (g_DC {c['g_dc_db']:g} dB)" if c.get("g_dc_db") is not None
                     else f"CTLE {c['block']}: {c['peaking_db']:.2f} dB of peaking")
    lines += [f"warning: {w}" for w in summary["warnings"]]
    lines += _trust(summary)
    if summary.get("data"):
        lines.append("data: " + ", ".join(d["name"] for d in summary["data"]))
    if summary.get("plots"):
        lines.append("plots: " + ", ".join(summary["plots"]))
    return "\n".join(x for x in lines if x)
