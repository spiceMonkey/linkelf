"""Observables: what a run recorded of a block, drawn by time or by frequency.

A run keeps a block's output in ``values["outputs"]`` when it is named in ``record``, and when a probe in ``record`` asks, its input in
``values["inputs"]`` and an observable such as a sampler's ``timing`` or ``edges`` in ``values["observed"]``. Its loops' updates are in
``values["loops"]``, the last block's decisions in ``values["decisions"]``, and the ADC and DAC counts in ``values["adc"]`` and
``values["dac"]`` (:meth:`~linkelf.engines.timedomain.engine.TimeDomainEngine.run`). :func:`observable` reads these and nothing
else: it changes no result, and it asks no engine for more. What a run did not keep is refused with what the run does hold, and
so is a probe of a block's response, which is the block's linear view and not a run's: :func:`~linkelf.viz.curves.frequency_response`
draws that.

A probe says what to draw: a :class:`~linkelf.blocks.base.Probe`, as a block's ``probes()`` gives, or plain text, ``"block"`` for
its output and ``"block.name"`` for one of its observables. Plots do not import blocks, so a probe is read by its fields.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.viz.curves import compare, noise_psd
from linkelf.viz.theme import INK2, PALETTE, new_axes

__all__ = ["recorded", "observable", "Recording"]

#: the columns of a loop's ``updates`` after the UI, by what the loop drives, and the one a plot shows by default
_UPDATES = {"cdr": (("error_ui", "phase_ui", "integral_ui"), "phase_ui"),
            "vga": (("level", "error", "requested_db", "gain_db"), "gain_db"),
            "ctle": (("metric", "index"), "index")}
_OUTPUT = (None, "out", "output")


class Recording(NamedTuple):
    """One recorded observable, as :func:`recorded` finds it."""

    x_ui: np.ndarray | None         #: time of each entry in UI; None for one number over the whole run
    y: np.ndarray                   #: entries over time, one row per series; a single number for the whole run
    labels: tuple                   #: one label per row of ``y``
    per_ui: int = 1                 #: entries per UI


def _split(probe) -> tuple[str, str | None]:
    if isinstance(probe, str):
        return probe, None
    if isinstance(probe, tuple):
        return probe[0], probe[1]
    return probe.block, probe.name


def _resolve(values, probe) -> tuple[str, str | None]:
    """A text probe: the whole text if it names a recorded block, otherwise block.name, and a block's name may hold dots."""
    block, name = _split(probe)
    if isinstance(probe, str) and block not in values.get("outputs", {}) and block not in values.get("loops", {}) and "." in block:
        block, _, name = block.rpartition(".")
    return block, name


def _kind(entry) -> str:
    if "vga" in entry:
        return "vga"
    if "ctle" in entry:
        return "ctle"
    return "taps" if "n_ffe" in entry else "cdr"


def _columns(entry, rows) -> tuple[tuple, str | None]:
    """The names of ``updates`` after the UI, and the default: what the loop sets."""
    kind = _kind(entry)
    if kind != "taps":
        return _UPDATES[kind]
    n_ffe = entry["n_ffe"]
    taps = rows.shape[1] - 2
    return ("mse", *(f"ffe{i}" for i in range(n_ffe)), *(f"dfe{i}" for i in range(taps - n_ffe))), None


def _from_updates(entry, chosen) -> Recording:
    rows = np.asarray(entry["updates"], float)
    names, default = _columns(entry, rows)
    if rows.ndim != 2 or rows.shape[0] == 0:
        raise ValueError("the loop made no updates in this run")
    chosen = default if chosen is None else chosen
    if chosen is None:                                            # a tap loop: the taps that moved, which share a scale
        at = [i for i, n in enumerate(names) if n != "mse" and np.any(rows[:, 1 + i] != 0)]
    else:
        wanted = chosen if isinstance(chosen, (list, tuple)) else (chosen,)
        unknown = [c for c in wanted if isinstance(c, str) and c not in names]
        if unknown:
            raise ValueError(f"no column {unknown}: this loop has the columns {list(names)}")
        at = [names.index(c) if isinstance(c, str) else int(c) for c in wanted]
    return Recording(rows[:, 0], rows[:, [1 + i for i in at]].T, tuple(names[i] for i in at))


def _from_output(values, block) -> Recording:
    return _from_signal(values, *values["outputs"][block], block)


def _from_signal(values, start, y, label) -> Recording:
    y = np.asarray(y, float)
    n = y.shape[-1]
    n_symbols = len(values["symbols"]) if "symbols" in values else 0
    per_ui = max(int(round(n / n_symbols)), 1) if n_symbols else 1
    x = (start + np.arange(n)) / per_ui
    return Recording(x, np.atleast_2d(y), tuple(str(i) for i in range(y.shape[0])) if y.ndim == 2 else (label,), per_ui)


def _driven_by(values, block, kind):
    return next((e for e in values.get("loops", {}).values() if e.get(kind) == block), None)


def recorded(result, probe, *, column=None) -> Recording:
    """What a run recorded of one observable.

    Parameters
    ----------
    result : Result
        A run's result.
    probe : Probe, str or tuple
        A :class:`~linkelf.blocks.base.Probe`, ``"block"``, ``"block.name"`` or ``(block, name)``. A block's output has no
        name, or ``"out"``.
    column : str, int or sequence, optional
        For a loop's ``updates``, the columns after the UI, by name or index. The names are those of the run's ``loops``:
        ``error_ui``, ``phase_ui``, ``integral_ui``; ``level``, ``error``, ``requested_db``, ``gain_db``; ``metric``, ``index``; and
        ``mse``, ``ffe0`` on, ``dfe0`` on. Default: what the loop sets, and for a tap loop the taps that moved, so the gaps
        around a floating bank are left out.

    Returns
    -------
    Recording

    Raises
    ------
    ValueError
        The run does not hold it; the message says what it does hold.

    Examples
    --------
    >>> from linkelf.engines.base import Result
    >>> r = Result({"symbols": np.zeros(4), "outputs": {"ctle": (8, np.arange(32.0))}, "adc": {"adc": {"clipped": 3}}})
    >>> a = recorded(r, "ctle")
    >>> a.per_ui, a.x_ui[:2].tolist()
    (8, [1.0, 1.125])
    >>> float(recorded(r, "adc.clipped").y)
    3.0
    """
    values = result.values
    block, name = _resolve(values, probe)
    if getattr(probe, "kind", "") == "response":
        raise ValueError(f"{block}: a response is the block's linear view, not something a run records: draw it with frequency_response")
    if getattr(probe, "point", "out") == "in":
        if block not in values.get("inputs", {}):
            raise ValueError(f"this run did not keep the input of {block}. Give record= a Probe({block!r}, point='in'), or take the output of "
                             f"the block before it; it holds the inputs of {sorted(values.get('inputs', {}))}")
        return _from_signal(values, *values["inputs"][block], block)
    if name in values.get("observed", {}).get(block, {}):
        return _from_signal(values, *values["observed"][block][name], name)
    if name in _OUTPUT and block in values.get("outputs", {}):
        return _from_output(values, block)
    loop = values.get("loops", {}).get(block, {})
    if name == "updates" or (name in _OUTPUT and "updates" in loop):
        if "updates" in loop:
            return _from_updates(loop, column)
    elif name in loop and np.ndim(loop[name]) == 0 and not isinstance(loop[name], str):
        return Recording(None, np.asarray(float(loop[name])), (name,))
    if name == "symbols" and "decisions" in values:
        start, symbols = values["decisions"]
        return Recording(start + np.arange(len(symbols), dtype=float), np.atleast_2d(np.asarray(symbols, float)), (name,))
    for kind, wanted, column_name, key in (("vga", "gain_db", "gain_db", "gain_db"), ("ctle", "setting", "index", "index")):
        entry = _driven_by(values, block, kind) if name == wanted else None
        if entry is not None:
            if "updates" in entry:
                return _from_updates(entry, column_name)
            return Recording(None, np.asarray(float(entry[key])), (name,))
    for table, count in (("adc", "clipped"), ("dac", "clipped")):
        if name in (count, f"{table}_clipped") and block in values.get(table, {}):
            return Recording(None, np.asarray(float(values[table][block]["clipped"])), (name,))
    raise ValueError(f"this run recorded nothing for {block}{'' if name in _OUTPUT else '.' + name}. It holds outputs of "
                     f"{sorted(values.get('outputs', {}))} and the loops {sorted(values.get('loops', {}))}, with "
                     f"{'decisions' if 'decisions' in values else 'no decisions'}, and the counts of "
                     f"{sorted(values.get('adc', {})) + sorted(values.get('dac', {}))}. Name a block in record= to keep its output, or give "
                     "it a Probe for an observable")


def _inside(rec: Recording, window_ui) -> Recording:
    if window_ui is None:
        return rec
    lo, hi = (-np.inf if window_ui[0] is None else window_ui[0], np.inf if window_ui[1] is None else window_ui[1])
    keep = (rec.x_ui >= lo) & (rec.x_ui <= hi)
    return rec._replace(x_ui=rec.x_ui[keep], y=rec.y[:, keep])


def _named(rec, label, legend) -> tuple[list, object]:
    """The series' names, and the legend: past the palette a colour no longer names a series, so there is none."""
    names = [label] if len(rec.labels) == 1 else [str(k) for k in rec.labels]
    return names, legend if len(names) <= len(PALETTE) else None


def _over_time(ax, rec, label, unit, colors, legend):
    names, legend = _named(rec, label, legend)
    compare(ax, None, None, {n: (rec.x_ui, y) for n, y in zip(names, rec.y)}, colors=colors, legend=legend)
    ax.set_xlabel("time (UI)")
    ax.set_ylabel(f"{label} ({unit})" if unit else str(label))


def _over_frequency(ax, rec, label, unit, timebase, n_per_segment, colors, legend):
    from linkelf.core.noise.streams import psd_estimate
    from linkelf.core.types import Spectrum

    if timebase is None:
        raise ValueError("a spectrum needs the run's timebase, for the spacing of the entries")
    names, legend = _named(rec, label, legend)
    spectra = {}
    for n, y in zip(names, rec.y):
        if y.size < 8:
            raise ValueError(f"{y.size} entries are too few for a spectrum")
        f, psd = psd_estimate(y - np.mean(y), rec.per_ui / timebase.ui_s, min(int(n_per_segment), y.size))
        spectra[n] = Spectrum(f, psd)
    noise_psd(ax, spectra, colors=colors, legend=legend)
    if unit:
        ax.set_ylabel(f"PSD of {label} (dB {unit}²/GHz)")
    else:
        ax.set_ylabel(f"PSD of {label} (dB per GHz)")


def observable(ax, result, probe, *, domain=None, column=None, timebase=None, window_ui=None, n_per_segment=4096, unit=None,
               label=None, colors=None, title=None, legend="best"):
    """One recorded observable of a run, by time or by frequency.

    Parameters
    ----------
    ax : matplotlib.axes.Axes or None
        Where to draw (a new figure when None).
    result : Result
        A run's result. Plots change nothing in it.
    probe : Probe, str or tuple
        What to draw, see :func:`recorded`.
    domain : {"time", "frequency"}, optional
        Default: the probe's, otherwise ``"time"``. Time is in UI, read from how many entries the run recorded per symbol.
        Frequency is the power spectral density of the entries, without their mean
        (:func:`~linkelf.core.noise.streams.psd_estimate`).
    column : str, int or sequence, optional
        Which columns of a loop's updates, see :func:`recorded`.
    timebase : TimeBase, optional
        The run's; only a spectrum needs it, for the frequency axis.
    window_ui : (float or None, float or None), optional
        The span to use, in either domain, to leave out a loop's start for example. None on a side leaves it open.
    n_per_segment : int, default 4096
        Length of a spectrum's segments, at most the entries there are.
    unit : str, optional
        Unit of the observable, for the axis. Default: V for a block's output.
    label : str, optional
        Name on the axis and in a legend. Default: ``block`` or ``block.name``.
    colors : dict, optional
        See :func:`~linkelf.viz.theme.series_styles`, to tell apart runs drawn on one axis.
    title : str, optional
    legend : str or None, default "best"
        With more series than the palette has colours there is none: pick them with ``column``.

    Returns
    -------
    matplotlib.axes.Axes

    Raises
    ------
    ValueError
        The run does not hold the observable, a spectrum has no ``timebase``, or a single number is asked for by frequency.
    """
    block, name = _resolve(result.values, probe)
    domain = domain or getattr(probe, "domain", "time")
    if domain not in ("time", "frequency"):
        raise ValueError(f'domain must be "time" or "frequency", not {domain!r}')
    rec = recorded(result, probe, column=column)
    is_output = name in _OUTPUT and "updates" not in result.values.get("loops", {}).get(block, {})
    one_column = name == "updates" and len(rec.labels) == 1
    is_input = getattr(probe, "point", "out") == "in"
    shown = label or (f"{block} input" if is_input else block if name in _OUTPUT else f"{block}.{rec.labels[0] if one_column else name}")
    unit = "V" if unit is None and (is_output or is_input) else unit
    ax = new_axes(ax)
    if rec.x_ui is None:
        if domain == "frequency":
            raise ValueError(f"{shown} is one number for the whole run, so it has no spectrum")
        ax.axhline(float(rec.y), color=INK2, lw=1.5)
        ax.text(0.01, 0.97, f"{shown} = {float(rec.y):g} over the whole run", transform=ax.transAxes, va="top", color=INK2)
        ax.set_ylabel(f"{shown} ({unit})" if unit else shown)
        ax.set_xticks([])
    else:
        rec = _inside(rec, window_ui)
        if domain == "time":
            _over_time(ax, rec, shown, unit, colors, legend)
        else:
            _over_frequency(ax, rec, shown, unit, timebase, n_per_segment, colors, legend)
    if title:
        ax.set_title(title, loc="left")
    return ax
