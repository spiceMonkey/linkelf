"""The shared look of LinkElf's plots: palette, rcParams, per-series line styles, saving.

The palette is a fixed categorical order (identity follows the series, never its rank); a
*reference* series (for example a validated result) is drawn as a wide grey line under the others, so a
series that matches it shows as a coloured line inside a grey band.
"""

from __future__ import annotations

import contextlib
from pathlib import Path

__all__ = ["PALETTE", "INK", "INK2", "GRID", "SURFACE", "REFERENCE_COLOR", "RCPARAMS", "rcparams", "style", "series_styles",
           "new_axes", "save"]

#: categorical palette, light background, in fixed order
PALETTE = ("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948")
INK, INK2, GRID, SURFACE = "#0b0b0b", "#52514e", "#d9d8d4", "#fcfcfb"
REFERENCE_COLOR = "#a3a29c"

#: matplotlib rcParams of the shared style
RCPARAMS = {
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "text.color": INK, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "lines.linewidth": 1.5, "axes.spines.top": False, "axes.spines.right": False, "font.size": 9,
    "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "legend.frameon": False, "legend.fontsize": 8.5, "axes.prop_cycle": None,
}


def rcparams() -> dict:
    """:data:`RCPARAMS` with the palette as the colour cycle, ready for ``matplotlib.rcParams.update``.

    Use it to style a whole script; :func:`style` does the same for a block.
    """
    import matplotlib

    rc = dict(RCPARAMS)
    rc["axes.prop_cycle"] = matplotlib.cycler(color=list(PALETTE))
    return rc


@contextlib.contextmanager
def style():
    """Context in which matplotlib uses LinkElf's style.

    Create the figure, draw and save inside the context: matplotlib reads some settings when an
    Axes is created and others when it is drawn.

    Examples
    --------
    >>> import matplotlib
    >>> matplotlib.use("Agg")
    >>> with style():
    ...     matplotlib.rcParams["axes.facecolor"]
    '#fcfcfb'
    """
    import matplotlib

    with matplotlib.rc_context(rcparams()):
        yield


def series_styles(labels, reference=None, colors=None, overrides=None) -> dict:
    """Line keyword arguments per series label.

    Parameters
    ----------
    labels : iterable of str
        Series labels in drawing order.
    reference : str, optional
        The reference series: wide grey line, drawn under the others.
    colors : dict, optional
        Label -> colour, to pin a series' colour across figures; the other series take the palette in
        order, skipping pinned colours.
    overrides : dict, optional
        Label -> extra keyword arguments (``ls``, ``lw``, ``zorder``, ...).

    Returns
    -------
    dict
        Label -> keyword arguments for ``Axes.plot``.

    Examples
    --------
    >>> s = series_styles(["ref", "a", "b"], reference="ref")
    >>> s["ref"]["color"], s["a"]["color"], s["b"]["color"]
    ('#a3a29c', '#2a78d6', '#eb6834')
    """
    labels = list(labels)
    colors = dict(colors or {})
    free = [c for c in PALETTE if c not in colors.values()]
    out, k = {}, 0
    for lb in labels:
        if lb == reference:
            out[lb] = dict(color=REFERENCE_COLOR, lw=4.0, alpha=0.75, zorder=2)
            continue
        if lb in colors:
            col = colors[lb]
        else:
            col = free[k % len(free)]
            k += 1
        out[lb] = dict(color=col, lw=1.3, zorder=3 + len(out))
    for lb, kw in (overrides or {}).items():
        if lb in out:
            out[lb].update(kw)
    return out


def new_axes(ax=None, figsize=(6.5, 4.0)):
    """``ax`` if given, else the Axes of a new figure in LinkElf's style."""
    if ax is not None:
        return ax
    import matplotlib.pyplot as plt

    with style():
        _, ax = plt.subplots(figsize=figsize)
    return ax


def save(fig, path, dpi=150, palette=True) -> Path:
    """Save a figure as PNG and close it.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
    path : str or Path
    dpi : int, default 150
    palette : bool, default True
        Store as a 256-colour palette PNG (same look at about a third of the size; needs Pillow,
        which comes with matplotlib); full colour otherwise or if that fails.

    Returns
    -------
    Path
    """
    import matplotlib.pyplot as plt

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=dpi, bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)
    if palette:
        try:
            from PIL import Image

            with Image.open(path) as im:
                q = im.convert("RGB").quantize(colors=256, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE)
            q.save(path, optimize=True)
        except Exception:  # noqa: BLE001 - keep the full-colour file
            pass
    return path
