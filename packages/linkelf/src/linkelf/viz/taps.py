"""Tap weights: an equalizer's taps against their delay from the cursor, for a Tx FFE, an Rx FFE or a DFE.

A block holds one flat line of taps, tap i being i UI of delay, with its floating banks as ``(start, length)``
(:func:`~linkelf.core.signal.dsp.taps.tap_mask`). :func:`tap_weights` takes those as they are, so a block's fields go straight
in, and one call draws one equalizer. Several calls on several axes draw a whole link.
"""

from __future__ import annotations

import numpy as np

from linkelf.viz.theme import GRID, INK, INK2, SURFACE, new_axes, series_styles

__all__ = ["tap_weights"]

_STEM_WIDTH_UI = 0.7                                             # the room one position gives its stems, side by side


def _mark_limits(ax, x, limits, scale):
    """A short dash at each limit that is a finite number; a limit of NaN or inf is no limit."""
    at = np.tile(x, len(limits))
    y = np.concatenate([np.broadcast_to(np.asarray(v, float), (x.size,)) for v in limits]) * scale
    ok = np.isfinite(y)
    if ok.any():
        ax.hlines(y[ok], at[ok] - _STEM_WIDTH_UI / 2, at[ok] + _STEM_WIDTH_UI / 2, colors=INK2, lw=1.2, zorder=2, label="limit")


def tap_weights(ax, taps, *, cursor=None, banks=(), n_fixed=None, limits=None, relative=False, colors=None, title=None,
                legend="best"):
    """One equalizer's taps as stems, against their delay from the cursor in UI.

    The cursor is marked, floating banks are shaded, the gaps around them are left out, and limits are marked when given.

    Parameters
    ----------
    ax : matplotlib.axes.Axes or None
        Where to draw (a new figure when None).
    taps : array_like or dict
        One line of taps, tap i being i UI of delay, as a block holds it. A dict of label -> line draws lines of one
        equalizer side by side, adapted against solved for example.
    cursor : int, optional
        Index of the cursor tap, as a block's ``cursor``. Default: the largest tap of the first line by magnitude. A DFE has
        no cursor tap, since its tap 0 is post-cursor 1: give -1, and the axis starts at 1.
    banks : iterable of (int, int), default ()
        Floating banks ``(start, length)``, as a block's ``floating_banks``.
    n_fixed : int, optional
        Length of the fixed part, as a block's ``n_fixed``. Default: everything before the first bank.
    limits : (lo, hi), optional
        Each a number or an array over the taps, as :class:`~linkelf.core.signal.dsp.taps.TapLimits` holds them. NaN or inf is no
        limit there.
    relative : bool, default False
        ``limits`` are relative to the magnitude of the cursor tap, as an FFE's are.
    colors : dict, optional
        See :func:`~linkelf.viz.theme.series_styles`.
    title : str, optional
    legend : str or None, default "best"
        Shown when there is something to tell apart: a cursor alone needs none.

    Returns
    -------
    matplotlib.axes.Axes

    Raises
    ------
    ValueError
        Lines of different lengths, or what :func:`~linkelf.core.signal.dsp.taps.tap_mask` refuses.

    Examples
    --------
    >>> import matplotlib
    >>> matplotlib.use("Agg")
    >>> ax = tap_weights(None, [-0.1, 0.9, -0.2, 0.0, 0.05], cursor=1, banks=((4, 1),), n_fixed=3)
    >>> bool(ax.get_xlim()[0] < -1 and ax.get_xlim()[1] > 3)
    True
    """
    from linkelf.core.signal.dsp.taps import tap_mask
    from matplotlib.ticker import MaxNLocator

    lines = {k: np.asarray(v, float).ravel() for k, v in (taps if isinstance(taps, dict) else {"taps": taps}).items()}
    n = next(iter(lines.values())).size
    if any(v.size != n for v in lines.values()):
        raise ValueError(f"taps of one equalizer need one length, not {[v.size for v in lines.values()]}")
    banks = tuple(banks)
    mask = tap_mask(n, banks, n_fixed) if banks else np.ones(n, dtype=bool)
    first = next(iter(lines.values()))
    cursor = int(np.argmax(np.abs(first))) if cursor is None else int(cursor)
    x = np.arange(n, dtype=float) - cursor
    ax = new_axes(ax)
    ax.axhline(0, color=INK2, lw=0.8, zorder=1)
    for k, (start, length) in enumerate(banks):
        ax.axvspan(start - cursor - 0.5, start + length - cursor - 0.5, color=GRID, alpha=0.7, zorder=0, lw=0,
                   label=None if k else "floating bank")
    if limits is not None:
        scale = abs(first[cursor]) if relative and 0 <= cursor < n else 1.0
        _mark_limits(ax, x[mask], [np.broadcast_to(np.asarray(v, float), (n,))[mask] for v in limits], scale)
    st = series_styles(lines, colors=colors)
    step = _STEM_WIDTH_UI / len(lines)
    for i, (label, line) in enumerate(lines.items()):
        at = x + (i - (len(lines) - 1) / 2) * step
        c = st[label]["color"]
        ax.vlines(at[mask], 0, line[mask], colors=c, lw=1.6, zorder=3)
        ax.plot(at[mask], line[mask], "o", color=c, ms=4.5, zorder=4, label=label if len(lines) > 1 else None)
        if 0 <= cursor < n:
            ax.plot([at[cursor]], [line[cursor]], "o", ms=9, mfc=SURFACE, mec=INK, mew=1.2, zorder=3.5,
                    label="cursor" if i == 0 else None)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set_xlabel("delay from the cursor (UI)")
    ax.set_ylabel("tap weight")
    if legend and set(ax.get_legend_handles_labels()[1]) - {"cursor"}:
        ax.legend(loc=legend)
    if title:
        ax.set_title(title, loc="left")
    return ax
