"""Eyes: a time-domain eye density and statistical eye contours drawn over it.

Time runs in UI from the eye centre. An eye contour is an array ``(S, 2 (L - 1))`` on
``S`` samples across one UI (sample ``S // 2`` is the centre), with per eye the bottom contour of the
upper symbol level and the top contour of the lower one at a target BER (columns ``2n`` and ``2n + 1``
for eye ``n``), as returned by :func:`linkelf.engines.statistical.eye.eye_width`. A time-domain eye
is a 2D histogram of (time in UI, voltage), from samples or from
:class:`linkelf.core.analysis.measure.EyeHistogram`.
"""

from __future__ import annotations

import numpy as np

from linkelf.viz.theme import INK, INK2, new_axes, series_styles

__all__ = ["contour_time_ui", "eye_density", "eye_contour", "eye_contour_levels"]


def contour_time_ui(n_samples):
    """Time of each contour sample in UI from the eye centre (sample ``n_samples // 2``).

    Examples
    --------
    >>> contour_time_ui(4).tolist()
    [-0.5, -0.25, 0.0, 0.25]
    """
    n = int(n_samples)
    return (np.arange(n) - n // 2) / n


def eye_density(ax, t_ui=None, v=None, *, histogram=None, bins=(64, 160), range=None, log=True, cmap="Greys",
                alpha=0.55, unit="mV", zorder=0):
    """A time-domain eye: sample density over (time in UI, voltage), drawn as a colour mesh.

    Parameters
    ----------
    ax : matplotlib.axes.Axes or None
        Where to draw (a new figure when None).
    t_ui, v : array_like, optional
        Sample times in UI from the eye centre (wrap them into [-0.5, 0.5)) and voltages in V.
    histogram : EyeHistogram, optional
        Counts from :func:`linkelf.core.analysis.measure.eye_histogram_add` instead of samples; its phase 0
        is taken as the start of the UI, so choose ``offset_samples`` to put the eye centre at
        phase ``samples_per_ui // 2``.
    bins : (int, int), default (64, 160)
        Time and voltage bins for samples.
    range : ((float, float), (float, float)), optional
        Time and voltage ranges for samples (default: [-0.5, 0.5] UI and the data's span).
    log : bool, default True
        Colour by log10(1 + count).
    cmap : str, default "Greys"
    alpha : float, default 0.55
        Opacity, light enough for contours drawn over it to stay legible.
    unit : {"mV", "V"}
    zorder : float, default 0
        Under the contours drawn later.

    Returns
    -------
    matplotlib.axes.Axes
    """
    ax = new_axes(ax)
    scale = 1e3 if unit == "mV" else 1.0
    if histogram is not None:
        m = int(histogram.samples_per_ui)
        counts = np.asarray(histogram.counts, float).T  # (voltage, phase)
        t_edges = (np.arange(m + 1) - m // 2 - 0.5) / m
        v_edges = np.asarray(histogram.v_edges, float)
    else:
        t, vv = np.asarray(t_ui, float).ravel(), np.asarray(v, float).ravel()
        rng = range or ((-0.5, 0.5), (float(vv.min()), float(vv.max())))
        counts, t_edges, v_edges = np.histogram2d(t, vv, bins=bins, range=rng)
        counts = counts.T
    shown = np.log10(1 + counts) if log else counts
    ax.pcolormesh(t_edges, v_edges * scale, shown, cmap=cmap, alpha=alpha, shading="flat", zorder=zorder,
                  rasterized=True)
    ax.set_xlabel("time from the eye centre (UI)")
    ax.set_ylabel(f"voltage ({unit})")
    return ax


def eye_contour(ax, contours, *, ax_diff=None, reference=None, x_ui=None, styles=None, colors=None, unit="mV",
                legend="upper right", widths=None):
    """Eye contours at one target BER, several sources overlaid, with their difference below.

    Parameters
    ----------
    ax : matplotlib.axes.Axes or None
        Where to draw (a new figure when None); draw an :func:`eye_density` on it first to overlay.
    contours : dict or array_like
        Label -> contour array ``(S, 2 (L - 1))`` in V (layout in the module's docstring), or one array (label "contour").
    ax_diff : matplotlib.axes.Axes, optional
        Panel for the largest absolute difference over the contour columns against the reference.
    reference : str, optional
    x_ui : array_like, optional
        Time of each row in UI (default :func:`contour_time_ui`).
    styles, colors : dict, optional
        Per-label line overrides and pinned colours (:func:`~linkelf.viz.theme.series_styles`).
    unit : {"mV", "V"}
    legend : str or None
    widths : dict, optional
        Label -> eye width in UI, written in the lower left corner.

    Returns
    -------
    matplotlib.axes.Axes
    """
    if not isinstance(contours, dict):
        contours = {"contour": contours}
    ax = new_axes(ax)
    scale = 1e3 if unit == "mV" else 1.0
    labels = list(contours)
    st = series_styles(labels, reference=reference, colors=colors, overrides=styles)
    arrays = {lb: np.asarray(c, float).reshape(len(c), -1) * scale for lb, c in contours.items()}
    for lb in labels:
        c = arrays[lb]
        x = contour_time_ui(c.shape[0]) if x_ui is None else np.asarray(x_ui, float)
        for j in np.arange(c.shape[1]):
            ax.plot(x, c[:, j], label=lb if j == 0 else None, **st[lb])
    if legend and len(labels) > 1:
        ax.legend(loc=legend, frameon=True, framealpha=0.9, edgecolor="none")
    if widths:
        ax.text(0.01, 0.02, "\n".join(f"EW {lb}: {w:.3f} UI" for lb, w in widths.items() if w is not None),
                transform=ax.transAxes, fontsize=7.5, color=INK2, va="bottom")
    ax.set_ylabel(f"voltage ({unit})")
    if ax_diff is not None and reference in arrays:
        cr = arrays[reference]
        x = contour_time_ui(cr.shape[0]) if x_ui is None else np.asarray(x_ui, float)
        floor = 1e-17 * max(float(np.nanmax(np.abs(cr))), 1e-300)
        for lb in labels:
            if lb == reference or arrays[lb].shape != cr.shape:
                continue
            d = np.nanmax(np.abs(arrays[lb] - cr), axis=1)
            kw = dict(st[lb])
            kw["ls"] = "-"
            ax_diff.semilogy(x, np.where(d >= floor, d, np.nan), **kw)
        ax_diff.set_ylabel(f"max |diff| ({unit})")
        ax_diff.set_xlabel("time from the eye centre (UI)")
    else:
        ax.set_xlabel("time from the eye centre (UI)")
    return ax


def eye_contour_levels(ax, contours_by_ber, *, target=None, x_ui=None, cmap="Blues", unit="mV"):
    """One source's eye contours at several BER levels, darker for lower BER.

    Parameters
    ----------
    ax : matplotlib.axes.Axes or None
    contours_by_ber : dict
        BER -> contour array ``(S, 2 (L - 1))`` in V.
    target : float, optional
        BER drawn dashed in ink (the target), if it is one of the keys.
    x_ui : array_like, optional
    cmap : str, default "Blues"
        Sequential colour map (one hue, light to dark).
    unit : {"mV", "V"}

    Returns
    -------
    matplotlib.axes.Axes
    """
    import matplotlib

    ax = new_axes(ax)
    scale = 1e3 if unit == "mV" else 1.0
    cm = matplotlib.colormaps[cmap]
    levels = sorted((b for b in contours_by_ber if b != target), reverse=True)
    for i, b in enumerate(levels):
        c = np.asarray(contours_by_ber[b], float) * scale
        x = contour_time_ui(c.shape[0]) if x_ui is None else np.asarray(x_ui, float)
        col = cm(0.35 + 0.6 * i / max(1, len(levels) - 1))
        for j in np.arange(c.shape[1]):
            ax.plot(x, c[:, j], color=col, lw=1.1, label=f"{b:g}" if j == 0 else None)
    if target in contours_by_ber:
        c = np.asarray(contours_by_ber[target], float) * scale
        x = contour_time_ui(c.shape[0]) if x_ui is None else np.asarray(x_ui, float)
        for j in np.arange(c.shape[1]):
            ax.plot(x, c[:, j], color=INK, lw=1.4, ls="--", label=f"{target:g} (target)" if j == 0 else None)
    ax.legend(title="BER", loc="upper right", frameon=True, framealpha=0.9, edgecolor="none")
    ax.set_xlabel("time from the eye centre (UI)")
    ax.set_ylabel(f"voltage ({unit})")
    return ax
