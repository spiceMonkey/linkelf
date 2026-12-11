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

_UNITS = (("_dbm", "dBm"), ("_db", "dB"), ("_dB", "dB"), ("_ghz", "GHz"), ("_hz", "Hz"), ("_ui", "UI"), ("_v", "V"), ("_w", "W"),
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


def result_view(result, plan: dict, *, link=None, profile=None, walk_ber=None) -> dict:
    """A run's result in the terms its field reads: ``lead`` (the figures read first), ``second`` (those read after),
    ``verdict``, ``target``, ``ctle`` (:func:`ctle_view` of the link at the run's settings) and ``notes``. A design leads with its bit
    error ratio against its target, an optical one with the received OMA, the receiver sensitivity and the power margin beside it (TDECQ
    is the transmitter's run), its slicer margin second; a link of blocks or a sheet's link, run at its settings, with its bit error
    ratio, the signal's and the noise's amplitudes at the decision second; a time-domain count with its errors, bits, ratio and 99 %
    interval. No figure is a COM figure and no verdict is given against a clause's COM requirement: a sheet is an input. Every figure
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
        The walk's bit error ratio of a linear link of two levels (:func:`~linkelf.system.link_analysis.walk_ber`), where the run
        gave one.
    """
    a, e, kind = plan["analysis"], plan["engine"], plan["kind"]
    eng = "the statistical engine" if e == "statistical" else "the time-domain engine"
    v = dict(getattr(result, "values", None) or {})
    lead, second, notes = [], [], []
    verdict, target = getattr(result, "verdict", None), getattr(result, "target", None)
    optical = kind in ("nrz_optical", "pluggable")
    if a == "ber" and e == "time_domain":
        errors = v.get("errors")
        if errors is not None and "bit_errors" not in v:                  # run_system's count
            from linkelf.core.analysis.measure import binomial_interval

            lo, hi = binomial_interval(int(errors.bit_errors), int(errors.n_bits), 0.99)
            lead += [figure("bit_errors", int(errors.bit_errors), "bit errors counted, simulated by the time-domain engine"),
                     figure("n_bits", int(errors.n_bits), "bits counted"),
                     figure("ber", errors.ber, "the counted bit error ratio"),
                     figure("interval", [lo, hi], "its two-sided 99 % interval (binomial)")]
            second.append(figure("symbol_errors", int(errors.symbol_errors), "symbol errors counted"))
        else:
            lead += [figure("bit_errors", v.get("bit_errors"), "bit errors counted, simulated by the time-domain engine"),
                     figure("n_bits", v.get("n_bits"), "bits counted, after the loops settled"),
                     figure("ber", v.get("ber"), "the counted bit error ratio"),
                     figure("interval", list(v.get("interval", ())), "its two-sided 99 % interval"),
                     figure("target", target, "the target bit error ratio, DER_0 (the profile's)")]
            if optical and _get(v, "power", "rx_oma_dbm") is not None:
                lead += [figure(k, _get(v, "power", k), w) for k, w in _OPTICAL_POWER[:2]]
            if verdict is not None:
                notes.append(f"the count's verdict against the target: {verdict} (a count proves a fail, or a pass only with enough bits)")
    elif a in ("ber", "sensitivity"):
        ber = v.get("ber")
        if kind in ("nrz", "nrz_optical", "pluggable"):
            lead.append(figure("ber", ber, f"the bit error ratio at the design point, simulated by {eng}"))
            lead.append(figure("target", target, "the target bit error ratio, DER_0 (the profile's)"))
        else:                                                             # a link of blocks or a sheet's link, at its settings
            if walk_ber is not None:
                lead.append(figure("ber", walk_ber, f"the bit error ratio at the sampling instant, simulated by {eng} (its walk, "
                                                    "read for two levels)"))
            elif ber is not None:
                lead.append(figure("ber", ber, f"the bit error ratio at the decision, simulated by {eng}"))
            else:
                notes.append("no bit error ratio: the walk gives one for a linear link of two levels, or where the receiver holds "
                             "its levels and thresholds (a level table)")
            if v.get("ser") is not None:
                lead.append(figure("ser", v.get("ser"), "the symbol error ratio at the decision"))
            second += [figure(k, v[k], w) for k, w in (("A_s", "the signal's amplitude at the decision, V"),
                                                        ("A_ni", "the noise and interference's amplitude at the decision, V"))
                       if v.get(k) is not None]
        sens = v.get("sensitivity") if a == "sensitivity" else None
        if sens:
            lead += [figure("rx_oma_at_target_dbm", sens.get("rx_oma_at_target_dbm"),
                            "the receiver sensitivity: the received OMA at which the bit error ratio reaches the target"),
                     figure("power_margin_db", sens.get("power_margin_db"),
                            "the power margin: the extra optical loss before the photodiode at which the bit error ratio reaches the "
                            "target"),
                     figure("rx_power_at_target_dbm", sens.get("rx_power_at_target_dbm"), "the average received power there")]
            second.append(figure("converged", sens.get("converged"), "whether the sensitivity search converged"))
            second.append(figure("trials", [list(t) if isinstance(t, (tuple, list)) else t for t in sens.get("trials", ())],
                                 "the search's trials: the received power's change, dB, and the bit error ratio there"))
        if optical:
            lead += [figure(k, _get(v, "power", k), w) for k, w in _OPTICAL_POWER if _get(v, "power", k) is not None]
            if kind == "pluggable":
                notes.append("TDECQ is the transmitter's own run: analysis='tdecq' on the pluggable's transmitter (options {'part': "
                             "'transmitter'})")
        com = _first(v.get("margin_db")) if kind in ("nrz", "nrz_optical", "pluggable") else None
        if com is not None:                                               # a design's margin, second, under the package's key
            what = {"pluggable": "the slicer margin (at 1e-4): each level's distance to its threshold over the reach of its tail at "
                                 "1e-4, the worst side",
                    "nrz_optical": "the slicer margin at the target: the worst side of the eye",
                    "nrz": "the slicer margin at the target"}[kind]
            second.append(figure("margin_db", com, what))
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
                   if k not in ("tdecq_db", "oma_outer_dbm", "extinction_ratio_db", "average_power_dbm")]
        if rep is not None:
            verdict = "every limit met" if rep.passed else "a limit not met"
            notes.append(f"the corner of the largest TDECQ: {rep.worst}; {len(rep.checks)} limit(s) checked")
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
    return {"lead": lead, "second": second, "verdict": verdict, "target": plain(target) if target is not None else None, "ctle": ctle,
            "notes": notes}


def result_text(summary: dict) -> str:
    """A few lines of a result's summary for a client that reads only text: the lead figures, the verdict, the CTLE, the warnings."""
    def show(f):
        val = f["value"]
        if isinstance(val, float):
            val = f"{val:.4g}"
        return f"{f['name']} {val}{(' ' + f['unit']) if f['unit'] and not isinstance(f['value'], (list, dict, bool)) else ''}"

    lines = [f"{summary['job']}: {summary['analysis']} in the {summary['engine'].replace('_', '-')} engine, simulated "
             f"({summary['provenance']['function']})"]
    lines.append("; ".join(show(f) for f in summary["lead"] if f["value"] is not None))
    if summary.get("verdict"):
        lines.append(f"verdict: {summary['verdict']}")
    if summary.get("second"):
        lines.append("then: " + "; ".join(show(f) for f in summary["second"] if not isinstance(f["value"], (list, dict))))
    if summary.get("ctle"):
        c = summary["ctle"]
        lines.append(f"CTLE {c['block']}: {c['peaking_db']:.2f} dB of peaking (g_DC {c['g_dc_db']:g} dB)" if c.get("g_dc_db") is not None
                     else f"CTLE {c['block']}: {c['peaking_db']:.2f} dB of peaking")
    lines += [f"warning: {w}" for w in summary["warnings"]]
    if summary.get("data"):
        lines.append("data: " + ", ".join(d["name"] for d in summary["data"]))
    if summary.get("plots"):
        lines.append("plots: " + ", ".join(summary["plots"]))
    return "\n".join(x for x in lines if x)
