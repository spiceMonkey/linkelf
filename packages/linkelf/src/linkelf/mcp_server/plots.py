"""A run's plots, drawn by its worker with :mod:`linkelf.viz` when the run ends.

The worker holds the whole result, so it draws each plot the result has data for and keeps it as ``plots/<kind>.png`` in the job's
folder; ``plot`` gives the kept image. The kinds (:data:`KINDS`):

- ``eye``: the statistical eye's contour at the target (:func:`~linkelf.viz.eye.eye_contour`), where the run gives one (the NRZ
  reference link's walk);
- ``bathtub``: the vertical bathtub of the distribution at the slicer against the target (:func:`~linkelf.viz.curves.bathtub`), where
  the run gives that distribution (a walk);
- ``pulse``: the equalized pulse of each path (:func:`~linkelf.viz.curves.pulse_response`), where a walk gives them;
- ``budget``: the noise terms at the slicer (:func:`~linkelf.viz.budget.noise_budget`), where the run gives a budget;
- ``taps``: each equalizer's taps at the run's settings (:func:`~linkelf.viz.taps.tap_weights`);
- ``frequency_response``: the CTLE's response at the run's setting, or the clock recovery's jitter transfer
  (:func:`~linkelf.viz.curves.frequency_response`);
- ``sweep``: a sweep's leading figure against the values swept, a bit error ratio on a logarithmic axis with its target.

matplotlib is the extra ``viz``; the extra ``mcp`` installs it too, since ``plot`` is one of the server's tools. Where it is not
installed the worker draws nothing and says so (:data:`VIZ_MISSING`), and ``plot`` refuses with the line that installs it. Nothing here
imports matplotlib until a worker draws, so ``import linkelf.mcp_server`` and the server itself never load it.
"""

from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path

import numpy as np

__all__ = ["KINDS", "VIZ_MISSING", "draw", "draw_sweep", "have_matplotlib"]

#: the plots a run may have
KINDS = ("eye", "bathtub", "pulse", "budget", "taps", "frequency_response", "sweep")
#: the figures a sweep's plot shows, the first a sweep has
_SWEPT = ("ber", "rx_oma_at_target_dbm", "tdecq_db", "tdec_db", "bandwidth_hz", "worst_margin_db", "margin_db", "A_ni")
#: what is said when matplotlib is not installed
VIZ_MISSING = 'the plots need matplotlib, the "viz" extra of linkelf (the "mcp" extra brings it): ' \
              'pip install "linkelf[viz] @ git+https://github.com/spiceMonkey/linkelf#subdirectory=packages/linkelf"'
_DPI = 110


def have_matplotlib() -> bool:
    """Whether matplotlib can be imported; it is, when it can (a worker calls this, never the server)."""
    try:
        import matplotlib  # noqa: F401
    except ImportError:
        return False
    return True


def _values(result) -> dict:
    v = getattr(result, "values", None)
    return dict(v) if isinstance(v, Mapping) else {}


def _walk(v: dict):
    w = v.get("walk")
    return w if w is not None and hasattr(w, "pulses") else None


def _timebase(link):
    for b in getattr(link, "blocks", {}).values():
        tb = getattr(b, "timebase", None)
        if tb is not None and hasattr(tb, "samples_per_ui"):
            return tb
    return None


def _target(result, profile):
    t = getattr(result, "target", None)
    if t is None and profile is not None and "DER_0" in getattr(profile, "parameters", {}):
        t = profile.value("DER_0")
    return None if t is None else float(t)


def _at(result, link):
    at = getattr(result, "link", None)
    return getattr(at, "link", at) if at is not None else link


def available(result, plan: dict, *, link=None, profile=None) -> dict:
    """``{kind: draw(ax_factory) }``: the plots ``result`` has data for (module notes), each a function that draws it on a new figure
    and returns the figure."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from linkelf import viz

    v = _values(result)
    walk = _walk(v)
    target = _target(result, profile)
    at = _at(result, link)
    out = {}

    eye = v.get("eye") if isinstance(v.get("eye"), dict) else None
    if eye and "contour_top_v" in eye and "offsets_ui" in eye:
        def _eye():
            fig, ax = plt.subplots(figsize=(6.5, 4.0))
            contour = np.column_stack([np.asarray(eye["contour_top_v"], float), np.asarray(eye["contour_bottom_v"], float)])
            viz.eye_contour(ax, {"statistical": contour}, x_ui=np.asarray(eye["offsets_ui"], float),
                            widths={"statistical": float(eye.get("width_ui", float("nan")))})
            ax.set_title(f"eye contour at {target:g}" if target else "eye contour")
            return fig
        out["eye"] = _eye

    pdf = getattr(walk, "pdf", None) if walk is not None else v.get("pdf")
    if pdf is not None and hasattr(pdf, "y"):
        def _bathtub():
            fig, ax = plt.subplots(figsize=(6.5, 4.0))
            viz.bathtub(ax, {"at the slicer": pdf}, target=target)
            return fig
        out["bathtub"] = _bathtub

    pulses = getattr(walk, "pulses", None) if walk is not None else v.get("pulses")
    cursor = getattr(walk, "cursor", None) if walk is not None else v.get("cursor")
    tb = _timebase(at)
    if isinstance(pulses, Mapping) and pulses and tb is not None:
        def _pulse():
            fig, ax = plt.subplots(figsize=(6.5, 4.0))
            curves = {str(k): np.asarray(getattr(p, "values", p), float) for k, p in pulses.items()}
            viz.pulse_response(ax, curves, samples_per_ui=int(tb.samples_per_ui), cursor=None if cursor is None else int(cursor))
            return fig
        out["pulse"] = _pulse

    budget = {k: float(x) for k, x in (getattr(result, "budget", None) or {}).items() if x is not None}
    if budget:
        def _budget():
            fig, ax = plt.subplots(figsize=(6.5, 4.0))
            viz.noise_budget(ax, {"budget": budget})
            return fig
        out["budget"] = _budget

    settings = dict(getattr(result, "settings", None) or {})
    taps = {k: np.atleast_1d(np.asarray(x, float)) for k, x in settings.items()
            if k.endswith(("taps", "ffe_taps")) and np.size(x) >= 1 and np.asarray(x).dtype != object}
    if taps:
        def _taps():
            fig, axes = plt.subplots(len(taps), 1, figsize=(6.5, 2.6 * len(taps)), squeeze=False)
            for ax, (k, t) in zip(axes[:, 0], taps.items()):
                block = k.partition(".")[0]
                cur = settings.get(f"{block}.cursor")
                is_dfe = type(getattr(at, "blocks", {}).get(block)).__name__ == "DecisionFeedback"
                viz.tap_weights(ax, t, cursor=-1 if is_dfe else (None if cur is None else int(cur)), title=k)
            fig.tight_layout()
            return fig
        out["taps"] = _taps

    from linkelf.blocks.analog import Ctle

    ctle = next((b for b in getattr(at, "blocks", {}).values() if isinstance(b, Ctle)), None)
    if plan.get("analysis") == "jitter_transfer" and hasattr(result, "h"):
        def _jt():
            fig, axes = plt.subplots(3, 1, figsize=(6.5, 7.0), sharex=True)
            viz.frequency_response(list(axes), {f"jitter transfer ({result.engine})": np.asarray(result.h)},
                                   f_hz=np.asarray(result.f_hz, float), logx=True)
            return fig
        out["frequency_response"] = _jt
    elif ctle is not None and tb is not None:
        def _fr():
            f = np.linspace(0.0, 1.0 / tb.ui_s, 801)
            fig, axes = plt.subplots(3, 1, figsize=(6.5, 7.0), sharex=True)
            viz.frequency_response(list(axes), {ctle.name: np.asarray(ctle.linear(f).h)}, f_hz=f)
            return fig
        out["frequency_response"] = _fr
    return out


def draw(folder: Path, result, plan: dict, *, link=None, profile=None) -> tuple[list[str], str | None]:
    """Draw every plot ``result`` has data for into ``folder / "plots"``; ``(kinds drawn, a note on what was not)``."""
    if not have_matplotlib():
        return [], VIZ_MISSING
    out = folder / "plots"
    out.mkdir(exist_ok=True)
    drawn, failed = [], []
    import matplotlib.pyplot as plt

    from linkelf.viz import style

    for kind, make in available(result, plan, link=link, profile=profile).items():
        try:
            with style():
                fig = make()
                fig.savefig(out / f"{kind}.png", dpi=_DPI)
                plt.close(fig)
            drawn.append(kind)
        except Exception as e:                                        # noqa: BLE001  a plot that fails is said, the result stands
            failed.append(f"{kind}: {type(e).__name__}: {e}")
            plt.close("all")
    return drawn, ("plots not drawn: " + "; ".join(failed)) if failed else None


def draw_sweep(folder: Path, name: str, points: list, columns: list, target=None) -> tuple[list[str], str | None]:
    """Draw a sweep's leading figure at each value that ran into ``folder / "plots" / "sweep.png"``; ``(kinds drawn, a note)``. A count
    with no error has no place on a logarithmic axis: it is left out of the curve and said in the title."""
    if not have_matplotlib():
        return [], VIZ_MISSING
    names = [c["name"] for c in columns]
    what = next((k for k in _SWEPT if k in names), None)
    ran = [(pt["value"], pt["figures"].get(what)) for pt in points if "figures" in pt] if what else []
    ran = [(x, y) for x, y in ran if isinstance(y, (int, float)) and not isinstance(y, bool)]
    if len(ran) < 2:
        return [], "no plot: fewer than two points have a figure to draw"
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from linkelf.viz import style

    log = what == "ber"
    drawn = [(x, y) for x, y in ran if not log or y > 0]
    numbers = all(isinstance(x, (int, float)) and not isinstance(x, bool) for x, _ in ran)
    out = folder / "plots"
    out.mkdir(exist_ok=True)
    unit = next(c["unit"] for c in columns if c["name"] == what)
    try:
        with style():
            fig, ax = plt.subplots(figsize=(6.5, 4.0))
            at = [x for x, _ in drawn] if numbers else [i for i, (_, y) in enumerate(ran) if not log or y > 0]
            ax.plot(at, [y for _, y in drawn], marker="o")
            if not numbers:
                ax.set_xticks(range(len(ran)), [str(x)[:16] for x, _ in ran])
            if log:
                ax.set_yscale("log")
                if isinstance(target, float) and target > 0:
                    ax.axhline(target, linestyle="--", linewidth=1.0, color="0.4")
                    ax.annotate(f"target {target:g}", (0.01, target), xycoords=("axes fraction", "data"), va="bottom", fontsize=8)
            ax.set_xlabel(name)
            ax.set_ylabel(what + (f" ({unit})" if unit else ""))
            none = len(ran) - len(drawn)
            ax.set_title(f"{what} against {name}, simulated" + (f" ({none} point(s) with none counted)" if none else ""))
            fig.tight_layout()
            fig.savefig(out / "sweep.png", dpi=_DPI)
            plt.close(fig)
    except Exception as e:                                            # noqa: BLE001  a plot that fails is said, the table stands
        plt.close("all")
        return [], f"plots not drawn: sweep: {type(e).__name__}: {e}"
    return ["sweep"], None
