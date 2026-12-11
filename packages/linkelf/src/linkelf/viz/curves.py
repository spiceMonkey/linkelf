"""Curves: overlay with a difference panel, pulse and frequency responses, noise spectra, distributions and bathtubs.

Every function takes one or several curves (a dict keyed by label) and draws on ``ax`` (a new figure
when omitted). A curve is a ``(x, y)`` pair, a :class:`~linkelf.core.types.Response`,
:class:`~linkelf.core.types.Spectrum` or :class:`~linkelf.core.types.Distribution`, a binned PDF with
``x_v`` and ``y`` (:class:`~linkelf.core.operators.distributions.BinnedPdf`), or a plain array on a shared ``x``. With a
``reference`` label and an ``ax_diff``, the absolute difference of every other curve from the
reference is drawn on a log scale below (interpolated onto the reference grid when the grids differ).
"""

from __future__ import annotations

import numpy as np

from linkelf.viz.theme import INK, INK2, new_axes, series_styles, style

__all__ = ["as_xy", "as_response", "compare", "pulse_response", "frequency_response", "noise_psd", "distribution", "bathtub",
           "tail_probability"]


def as_xy(curve, x=None):
    """``(x, y)`` arrays of one curve in any accepted form.

    Parameters
    ----------
    curve : tuple, Response, Spectrum, Distribution, BinnedPdf, dict or array_like
        ``(x, y)``; a time ``Response`` (x in seconds); ``Spectrum`` (Hz, PSD); ``Distribution`` or a
        binned PDF (V, probability per bin); a dict with ``x`` (or ``x_v``) and ``y``; or ``y`` alone on ``x``.
    x : array_like, optional
        Shared abscissa for a bare ``y`` (default: sample index).

    Returns
    -------
    x, y : numpy.ndarray

    Examples
    --------
    >>> from linkelf.core.types import Distribution
    >>> [a.tolist() for a in as_xy(Distribution(np.array([-1.0, 1.0]), np.array([0.5, 0.5])))]
    [[-1.0, 1.0], [0.5, 0.5]]
    """
    from linkelf.core.types import Distribution, Response, Spectrum

    if isinstance(curve, Spectrum):
        return np.asarray(curve.f_hz, float), np.asarray(curve.psd, float)
    if isinstance(curve, Distribution):
        return np.asarray(curve.x, float), np.asarray(curve.p, float)
    if isinstance(curve, Response):
        y = np.asarray(curve.values, float)
        if curve.kind == "frequency":
            return np.asarray(curve.f_hz, float), y
        return np.arange(y.shape[-1]) * curve.timebase.dt_s, y
    if hasattr(curve, "x_v") and hasattr(curve, "y"):
        return np.asarray(curve.x_v, float), np.asarray(curve.y, float)
    if isinstance(curve, dict):
        return np.asarray(curve["x_v" if "x_v" in curve else "x"], float), np.asarray(curve["y"], float)
    if isinstance(curve, tuple) and len(curve) == 2:
        return np.asarray(curve[0], float), np.asarray(curve[1], float)
    y = np.asarray(curve, float)
    return (np.arange(y.size, dtype=float) if x is None else np.asarray(x, float)), y


def as_response(curve, f_hz=None):
    """``(f_hz, h)`` arrays of one complex response in any accepted form.

    Parameters
    ----------
    curve : Response, LinearView, NetworkResponse, tuple or array_like
        A :class:`~linkelf.core.types.Response` of kind ``"frequency"``; anything with ``f_hz`` and ``h``, as a block's
        linear view or a section's response; ``(f_hz, h)``; or ``h`` alone on ``f_hz``.
    f_hz : array_like, optional
        Shared frequencies for a bare ``h``.

    Returns
    -------
    f_hz, h : numpy.ndarray
        Frequencies in Hz and the complex response.

    Raises
    ------
    ValueError
        A time response, or a bare ``h`` with no frequencies.

    Examples
    --------
    >>> from linkelf.core.types import Response
    >>> f, h = as_response(Response("frequency", np.array([1.0, 1j]), f_hz=np.array([0.0, 1e9])))
    >>> f.tolist(), h.tolist()
    ([0.0, 1000000000.0], [(1+0j), 1j])
    """
    from linkelf.core.types import Response

    if isinstance(curve, Response):
        if curve.kind != "frequency":
            raise ValueError(f"a frequency response is needed, not a {curve.kind} response")
        return np.asarray(curve.f_hz, float), np.asarray(curve.values, complex)
    if hasattr(curve, "f_hz") and hasattr(curve, "h"):
        return np.asarray(curve.f_hz, float), np.asarray(curve.h, complex)
    if isinstance(curve, tuple) and len(curve) == 2:
        return np.asarray(curve[0], float), np.asarray(curve[1], complex)
    if f_hz is None:
        raise ValueError("a bare response needs f_hz")
    return np.asarray(f_hz, float), np.asarray(curve, complex)


def _on_grid(x, y, xr):
    if x.size == xr.size and np.allclose(x, xr, rtol=0, atol=1e-12 * max(1.0, float(np.max(np.abs(xr))))):
        return y
    order = np.argsort(x)
    return np.interp(xr, x[order], y[order], left=np.nan, right=np.nan)


def compare(ax_main, ax_diff, x, curves, reference=None, *, styles=None, colors=None, xscale=1.0, yscale=1.0,
            logy=False, main_transform=None, floor=None, diff_label="|diff|", legend="best"):
    """Overlay curves and draw each one's absolute difference from the reference below.

    Parameters
    ----------
    ax_main : matplotlib.axes.Axes or None
        Panel for the curves (a new figure when None).
    ax_diff : matplotlib.axes.Axes or None
        Panel for the differences (none drawn when None).
    x : array_like or None
        Shared abscissa for curves given as bare arrays.
    curves : dict
        Label -> curve (see :func:`as_xy`).
    reference : str, optional
        Label of the reference curve (default: the first).
    styles, colors : dict, optional
        Per-label overrides and pinned colours (see :func:`~linkelf.viz.theme.series_styles`).
    xscale, yscale : float, default 1
        Display scale of x and y (e.g. 1e-9 for GHz, 1e3 for mV); differences use ``yscale`` too.
    logy : bool, default False
        Log scale on the main panel.
    main_transform : callable, optional
        Applied to the scaled y of the main panel only (e.g. dB); differences stay linear.
    floor : float, optional
        Differences below it are left out (default 1e-17 of the reference's peak: double precision).
    diff_label : str
    legend : str or None, default "best"
        Legend location on the main panel (None: no legend).

    Returns
    -------
    (Axes, Axes or None)
        ``(ax_main, ax_diff)``.
    """
    ax_main = new_axes(ax_main)
    labels = list(curves)
    ref = reference if reference in curves else (labels[0] if labels else None)
    st = series_styles(labels, reference=ref if reference is not None else None, colors=colors, overrides=styles)
    data = {}
    for lb in labels:
        cx, cy = as_xy(curves[lb], x)
        cx, cy = cx * xscale, cy * yscale
        data[lb] = (cx, cy)
        y = main_transform(cy) if main_transform else cy
        (ax_main.semilogy if logy else ax_main.plot)(cx, y, label=lb, **st[lb])
    if legend and len(labels) > 1:
        ax_main.legend(loc=legend)
    if ax_diff is not None and ref is not None:
        xr, yr = data[ref]
        if floor is None:
            floor = 1e-17 * max(float(np.nanmax(np.abs(yr))) if yr.size else 0.0, 1e-300)
        notes, shown = [], False
        for lb in labels:
            if lb == ref:
                continue
            cx, cy = data[lb]
            d = np.abs(_on_grid(cx, cy, xr) - yr)
            d = np.where(d >= floor, d, np.nan)
            if not np.any(np.isfinite(d)):
                notes.append(f"{lb}: identical to double precision")
                continue
            kw = dict(st[lb])
            kw["ls"] = "-"
            ax_diff.semilogy(xr, d, **kw)
            shown = True
        if not shown:
            ax_diff.set_yscale("log")
        if notes:
            ax_diff.text(0.01, 0.95, "; ".join(notes), transform=ax_diff.transAxes, va="top", fontsize=7.5, color=INK2)
        ax_diff.set_ylabel(diff_label)
    return ax_main, ax_diff


def pulse_response(ax, curves, *, ax_diff=None, reference=None, samples_per_ui=None, cursor=None,
                   window_ui=(-10, 40), unit="mV", styles=None, colors=None, legend="upper right"):
    """Pulse responses against time from the main cursor in UI, with a UI grid.

    Parameters
    ----------
    ax : matplotlib.axes.Axes or None
        Where to draw (a new figure when None).
    curves : dict or curve
        Label -> ``(x_ui, y_v)`` already cursor-aligned, or a pulse
        :class:`~linkelf.core.types.Response` / array of samples (then ``samples_per_ui`` and
        ``cursor`` are needed). A single curve is labelled "pulse".
    ax_diff : matplotlib.axes.Axes, optional
    reference : str, optional
        Reference label for the difference panel.
    samples_per_ui : int, optional
        For arrays (a Response carries its own).
    cursor : int or dict, optional
        0-based sample index of the main cursor, one for all or per label (default: the peak).
    window_ui : (float, float), default (-10, 40)
        Shown span around the cursor (None: everything).
    unit : {"mV", "V"}
    styles, colors : dict, optional
    legend : str or None

    Returns
    -------
    matplotlib.axes.Axes
    """
    from linkelf.core.types import Response

    if not isinstance(curves, dict):
        curves = {"pulse": curves}
    aligned = {}
    for lb, c in curves.items():
        if isinstance(c, tuple) and len(c) == 2:
            xu, y = np.asarray(c[0], float), np.asarray(c[1], float)
        else:
            m = c.timebase.samples_per_ui if isinstance(c, Response) else samples_per_ui
            y = np.asarray(c.values if isinstance(c, Response) else c, float)
            if m is None:
                raise ValueError(f"samples_per_ui is needed for curve {lb!r}")
            k = cursor.get(lb) if isinstance(cursor, dict) else cursor
            k = int(np.argmax(y)) if k is None else int(k)
            xu = (np.arange(y.size) - k) / m
        if window_ui is not None:
            w = (xu >= window_ui[0]) & (xu <= window_ui[1])
            xu, y = xu[w], y[w]
        aligned[lb] = (xu, y)
    ax = new_axes(ax)
    scale = 1e3 if unit == "mV" else 1.0
    compare(ax, ax_diff, None, aligned, reference=reference, styles=styles, colors=colors, yscale=scale,
            diff_label=f"|diff| ({unit})", legend=legend)
    ax.axvline(0, color=INK2, lw=0.8, ls=":")
    from matplotlib.ticker import MultipleLocator

    span = max((np.ptp(v[0]) for v in aligned.values()), default=1.0)
    ax.xaxis.set_minor_locator(MultipleLocator(1.0 if span <= 80 else 5.0))
    ax.grid(True, which="minor", axis="x", lw=0.3, alpha=0.6)
    ax.set_ylabel(f"amplitude ({unit})")
    (ax_diff if ax_diff is not None else ax).set_xlabel("time from the main cursor (UI)")
    return ax


def _three_panels(axes):
    if axes is None:
        import matplotlib.pyplot as plt

        with style():
            _, axes = plt.subplots(3, 1, sharex=True, figsize=(6.5, 7.0), layout="constrained")
    if len(axes) != 3:
        raise ValueError(f"frequency_response draws three panels, not {len(axes)}")
    return tuple(axes)


def frequency_response(axes, curves, *, f_hz=None, reference=None, logx=False, styles=None, colors=None, title=None,
                       legend="best"):
    """Magnitude, phase and group delay of complex responses, on three panels with one frequency axis.

    Parameters
    ----------
    axes : sequence of three matplotlib.axes.Axes, or None
        The panels for magnitude, phase and group delay (a new figure when None).
    curves : dict or curve
        Label -> curve (see :func:`as_response`). A single curve needs no label.
    f_hz : array_like, optional
        Shared frequencies for curves given as bare arrays.
    reference : str, optional
        Label of a reference curve, drawn as a wide grey line under the others.
    logx : bool, default False
        Log frequency axis, which leaves out f = 0.
    styles, colors : dict, optional
        See :func:`~linkelf.viz.theme.series_styles`.
    title : str, optional
    legend : str or None, default "best"
        Legend location on the magnitude panel.

    Returns
    -------
    (Axes, Axes, Axes)
        Magnitude, phase and group delay.

    Notes
    -----
    Magnitude is 20 log10 of the response, phase is unwrapped along frequency
    (:func:`~linkelf.core.signal.analog.sparams.unwrapped_phase_rad`), and group delay is
    :func:`~linkelf.core.signal.analog.sparams.group_delay_s`. A point where the response is 0 is left out of all three.
    """
    from linkelf.core.signal.analog.sparams import group_delay_s, unwrapped_phase_rad

    if not isinstance(curves, dict):
        curves = {"response": curves}
    ax_mag, ax_phase, ax_delay = _three_panels(axes)
    panels = ({}, {}, {})
    for label, curve in curves.items():
        f, h = as_response(curve, f_hz)
        keep = np.abs(h) > 0
        delay = group_delay_s(f, h)
        keep = keep & (f > 0) if logx else keep
        panels[0][label] = (f[keep], 20 * np.log10(np.abs(h[keep])))
        panels[1][label] = (f[keep], np.degrees(unwrapped_phase_rad(h))[keep])
        panels[2][label] = (f[keep], delay[keep] * 1e12)
    kw = dict(reference=reference, styles=styles, colors=colors, xscale=1e-9)
    compare(ax_mag, None, None, panels[0], legend=legend, **kw)
    compare(ax_phase, None, None, panels[1], legend=None, **kw)
    compare(ax_delay, None, None, panels[2], legend=None, **kw)
    if logx:
        ax_delay.set_xscale("log")
    ax_mag.set_ylabel("magnitude (dB)")
    ax_phase.set_ylabel("phase (degrees)")
    ax_delay.set_ylabel("group delay (ps)")
    ax_delay.set_xlabel("frequency (GHz)")
    if title:
        ax_mag.set_title(title, loc="left")
    return ax_mag, ax_phase, ax_delay


def noise_psd(ax, spectra, *, ax_diff=None, reference=None, db=True, styles=None, colors=None, title=None,
              legend="best", dynamic_range_db=80.0):
    """One noise source's power spectral density, several curves overlaid (V^2/GHz, in dB by default).

    Parameters
    ----------
    ax : matplotlib.axes.Axes or None
        Where to draw (a new figure when None).
    spectra : dict or curve
        Label -> :class:`~linkelf.core.types.Spectrum` or ``(f_hz, psd_v2_per_hz)``.
    ax_diff : matplotlib.axes.Axes, optional
    reference : str, optional
    db : bool, default True
        Main panel in dB V^2/GHz (differences stay linear, V^2/GHz).
    styles, colors : dict, optional
    title : str, optional
    legend : str or None
    dynamic_range_db : float, default 80
        Main panel shows the top ``dynamic_range_db`` of the curves.

    Returns
    -------
    matplotlib.axes.Axes
    """
    if not isinstance(spectra, dict):
        spectra = {"PSD": spectra}
    ax = new_axes(ax)

    def to_db(y):
        with np.errstate(divide="ignore"):
            return 10 * np.log10(np.maximum(y, 1e-300))

    compare(ax, ax_diff, None, spectra, reference=reference, styles=styles, colors=colors, xscale=1e-9, yscale=1e9,
            main_transform=to_db if db else None, diff_label="|diff| (V²/GHz)", legend=legend)
    if db:
        vals = np.concatenate([to_db(as_xy(c)[1] * 1e9) for c in spectra.values()])
        vals = vals[np.isfinite(vals) & (vals > -2900)]
        if vals.size:
            top = float(vals.max())
            ax.set_ylim(max(float(vals.min()), top - dynamic_range_db) - 3, top + 5)
    ax.set_ylabel("PSD (dB V²/GHz)" if db else "PSD (V²/GHz)")
    if title:
        ax.set_title(title)
    (ax_diff if ax_diff is not None else ax).set_xlabel("frequency (GHz)")
    return ax


def distribution(ax, dists, *, ax_diff=None, reference=None, styles=None, colors=None, decades=14,
                 unit="mV", legend="upper left"):
    """Binned probability distributions (probability per bin, log scale).

    Parameters
    ----------
    ax : matplotlib.axes.Axes or None
        Where to draw (a new figure when None).
    dists : dict or curve
        Label -> :class:`~linkelf.core.types.Distribution`, binned PDF or ``(x_v, p)``.
    ax_diff : matplotlib.axes.Axes, optional
    reference : str, optional
    styles, colors : dict, optional
    decades : float, default 14
        Decades shown below the peak.
    unit : {"mV", "V"}
    legend : str or None

    Returns
    -------
    matplotlib.axes.Axes
    """
    if not isinstance(dists, dict):
        dists = {"PDF": dists}
    ax = new_axes(ax)
    scale = 1e3 if unit == "mV" else 1.0
    compare(ax, ax_diff, None, {k: (as_xy(v)[0], np.maximum(as_xy(v)[1], 1e-300)) for k, v in dists.items()},
            reference=reference, styles=styles, colors=colors, xscale=scale, logy=True, legend=legend)
    top = max(float(np.max(as_xy(v)[1])) for v in dists.values())
    ax.set_ylim(top * 10.0 ** -decades, top * 3)
    seen = np.concatenate([as_xy(v)[0][as_xy(v)[1] > top * 10.0 ** -decades] for v in dists.values()]) * scale
    if seen.size:  # x range: where any curve is above the shown floor
        lo, hi = float(seen.min()), float(seen.max())
        pad = 0.08 * (hi - lo) if hi > lo else 1.0
        ax.set_xlim(lo - pad, hi + pad)
    ax.set_ylabel("probability per bin")
    (ax_diff if ax_diff is not None else ax).set_xlabel(f"voltage ({unit})")
    return ax


def tail_probability(x, p):
    """Two-sided tail probability of a binned PDF: the CDF at and below 0, the upper tail above.

    Parameters
    ----------
    x, p : array_like
        Bin centres and probabilities.

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    >>> tail_probability([-1.0, 0.0, 1.0], [0.25, 0.5, 0.25]).tolist()
    [0.25, 0.75, 0.25]
    """
    x, p = np.asarray(x, float), np.asarray(p, float)
    return np.where(x <= 0, np.cumsum(p), np.cumsum(p[::-1])[::-1])


def bathtub(ax, dists, *, ax_diff=None, reference=None, target=None, styles=None, colors=None, unit="mV",
            legend="upper left"):
    """Vertical bathtub of noise-and-interference distributions: tail probability against voltage.

    The lower tail is the CDF the noise amplitude A_ni of 93A.1.7 is read from; the upper tail is ``1 - CDF``.

    Parameters
    ----------
    ax : matplotlib.axes.Axes or None
        Where to draw (a new figure when None).
    dists : dict or curve
        Label -> :class:`~linkelf.core.types.Distribution`, binned PDF or ``(x_v, p)``.
    ax_diff : matplotlib.axes.Axes, optional
    reference : str, optional
    target : float, optional
        Target probability (BER or DER): a dashed line, the y range down to ``target / 30``, the
        reference's crossings marked and the x range set around them.
    styles, colors : dict, optional
    unit : {"mV", "V"}
    legend : str or None

    Returns
    -------
    matplotlib.axes.Axes
    """
    if not isinstance(dists, dict):
        dists = {"PDF": dists}
    ax = new_axes(ax)
    scale = 1e3 if unit == "mV" else 1.0
    tails = {}
    for lb, d in dists.items():
        x, p = as_xy(d)
        tails[lb] = (x, np.maximum(tail_probability(x, p), 1e-300))
    compare(ax, ax_diff, None, tails, reference=reference, styles=styles, colors=colors, xscale=scale, logy=True,
            legend=legend, floor=None)
    ax.set_ylabel("tail probability")
    if target:
        ax.axhline(target, color=INK, lw=0.9, ls="--")
        ax.text(0.99, target, f"target {target:g}", transform=ax.get_yaxis_transform(), ha="right", va="bottom",
                color=INK, fontsize=8)
        ax.set_ylim(target / 30, 1.5)
        xr, tr = tails[reference] if reference in tails else next(iter(tails.values()))
        low = xr <= 0
        i = np.flatnonzero(tr[low] > target)
        if i.size:
            a = abs(xr[low][i[0]]) * scale
            for s in (-1, 1):
                ax.axvline(s * a, color=INK2, lw=0.8, ls=":")
            ax.text(0.99, 0.02, f"{a:.3f} {unit} at the target (dotted)", transform=ax.transAxes, ha="right",
                    color=INK2, fontsize=8)
            ax.set_xlim(-1.8 * a, 1.8 * a)
    (ax_diff if ax_diff is not None else ax).set_xlabel(f"voltage ({unit})")
    return ax
