"""What every circuit block family shares: a system level over a topology contract.

A circuit block (a CTLE, a TIA) keeps one **system level**, its response per setting with its loading, and reaches a circuit only
through its family's **topology contract** (:class:`~linkelf.core.signal.analog.ctle_contract.CtleCircuit`,
:class:`~linkelf.core.signal.analog.tia_contract.TiaCircuit`): the circuit built from the response and the loading, or a refusal
with the reason (:class:`UnrealizableResponse`); the circuit per setting and its transfer; its own noise; its own large-signal law
(:class:`LargeSignalPath`, or none); its figures. The block asks those questions of any topology and never asks which class it
holds, so a new topology is a new class with its own tests and no edit to the block.

This module holds what the families share:

- :class:`UnrealizableResponse`, the refusal of a response no circuit of the topology gives (one class for every
  family), a :class:`ValueError`;
- :class:`SampleGrid`, the grid a large-signal path is built on, and :class:`LargeSignalPath`, the one path a block runs its
  nonlinearity through, supplied by either level: the circuit's own law in its loop, or the system level's stated
  curve after the block's filter. :class:`LinearPath`, :class:`ChainPath` and :class:`OutputCurvePath` build paths from others;
- :class:`Figure` and :class:`CircuitFigures`, what ``figures()`` gives: each derived figure with its unit and whether it was given
  or derived, and beside them the stated figures the circuit replaced, for comparison.

The warnings shared by the families are :class:`~linkelf.warn.LevelDoubleCountWarning` and
:class:`~linkelf.warn.NotFromCircuitWarning`.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from typing import NamedTuple

import numpy as np

from linkelf.core.operators.filters import sos_chunk

__all__ = ["UnrealizableResponse", "SampleGrid", "PathLaw", "LargeSignalPath", "LinearPath", "ChainPath", "OutputCurvePath",
           "Figure", "CircuitFigures", "FIGURE_ORIGINS", "FreeVariable", "check_values"]


class UnrealizableResponse(ValueError):
    """A response, with its loading, that no circuit of the topology gives, refused with the reason:
    a CTLE pair's zero above its first pole, a gain-bandwidth past the devices' transit frequency, a shunt-feedback TIA asked for one
    pole or past its transimpedance limit. A :class:`ValueError`, so a caller that catches that still does.

    Examples
    --------
    >>> issubclass(UnrealizableResponse, ValueError)
    True
    """


class SampleGrid(NamedTuple):
    """The grid a large-signal path runs on: its rate and the rule that discretizes its filters
    (:func:`~linkelf.core.operators.sampled_filters.discretize_zpk`), the same rule as the block's small-signal filter, so that a small
    drive gives that filter's output.

    Attributes
    ----------
    fs_hz : float
    method : {"bilinear", "prewarp"}
    f_match_hz : float or None
        The prewarp frequency, with ``"prewarp"``.
    """

    fs_hz: float
    method: str = "bilinear"
    f_match_hz: float | None = None


class PathLaw(NamedTuple):
    """One memoryless law a path runs, as a block's stages name it (:meth:`LargeSignalPath.describe`).

    Attributes
    ----------
    kind : str
        What it is, as a stage's name begins: ``"differential pair"``.
    curve : callable
        The law, ``curve(x)``.
    takes, gives : str
        What it takes and gives, with units.
    """

    kind: str
    curve: object
    takes: str
    gives: str


class LargeSignalPath(ABC):
    """The one path a block runs its nonlinearity through, whichever level supplies it.

    A block with a path runs, in a time-domain step: its input with its input-referred noise, :meth:`process` (the input node to the
    output node: the circuit's law in its loop and its filters, or the system level's linear filter), its output-referred noise, then
    :meth:`finish` (a curve on the whole output, its noise included: the system level's stated curve; the identity for a circuit's
    law). The block has one branch, and which level supplies the path is the path's detail.

    Attributes
    ----------
    level : {"circuit", "system"}
        Which level supplies it.
    supports_live_setting : bool
        Whether a Live setting (a setting that moves during a run) can run through it: a memoryless curve can; a law in a filter's
        loop, whose state across a change of its sections is not built, cannot.
    """

    level: str = "circuit"
    supports_live_setting: bool = False

    @abstractmethod
    def laws(self) -> tuple:
        """The memoryless laws it runs, in signal order, as :class:`PathLaw`."""

    def describe(self) -> tuple:
        """``((name, law), ...)``: each law named as a block's stages name it, ``"<kind>, large signal"`` for one law and ``"<kind> k
        of n, large signal"`` for each of several."""
        laws = self.laws()
        n = len(laws)
        return tuple((f"{w.kind}, large signal" if n == 1 else f"{w.kind} {k + 1} of {n}, large signal", w) for k, w in enumerate(laws))

    def init_state(self):
        """The state a run starts from: None, rest."""
        return None

    @abstractmethod
    def process(self, x: np.ndarray, state) -> tuple:
        """``(y, state)``: the input node's samples ``x`` (one chunk) to the output node's, before the output-referred noise."""

    def finish(self, y: np.ndarray) -> np.ndarray:
        """The output after its output-referred noise, through what lies after it: the identity here."""
        return y


class LinearPath(LargeSignalPath):
    """A linear part of a path: second-order sections run as a block's filter runs them
    (:func:`~linkelf.core.operators.filters.sos_chunk`). In a :class:`ChainPath` it is a cascade's stage that does not compress.

    Parameters
    ----------
    sos : numpy.ndarray
    level : {"circuit", "system"}, default "circuit"
    """

    supports_live_setting = True

    def __init__(self, sos, level: str = "circuit"):
        self.sos = sos
        self.level = level

    def laws(self) -> tuple:
        return ()

    def process(self, x, state) -> tuple:
        return sos_chunk(self.sos, x, state)


class ChainPath(LargeSignalPath):
    """Paths in cascade, each one's output the next one's input (a cascade's stages, each compressing stage its own loop, in order).

    Parameters
    ----------
    steps : sequence of LargeSignalPath
    """

    def __init__(self, steps):
        self.steps = tuple(steps)
        self.level = "circuit" if any(s.level == "circuit" for s in self.steps) else "system"
        self.supports_live_setting = all(s.supports_live_setting for s in self.steps)

    def laws(self) -> tuple:
        return tuple(w for s in self.steps for w in s.laws())

    def init_state(self):
        return tuple(s.init_state() for s in self.steps)

    def process(self, x, state) -> tuple:
        states = []
        for step, prev in zip(self.steps, state):
            x, nxt = step.process(x, prev)
            states.append(nxt)
        return x, tuple(states)

    def finish(self, y):
        for s in self.steps:
            y = s.finish(y)
        return y


class OutputCurvePath(LargeSignalPath):
    """A path with a memoryless curve on the block's whole output, after its output-referred noise: the system level's stated curve
    (``transfer_curve``), after the block's linear filter (``inner`` a :class:`LinearPath`, the path the system level supplies) or
    after a circuit's own path, where the curve is declared to lie outside the circuit (an output buffer's compression).

    Parameters
    ----------
    inner : LargeSignalPath
    curve : TransferCurve
        Its ``output`` is applied, as a block's curve is.
    """

    def __init__(self, inner: LargeSignalPath, curve):
        self.inner, self.curve = inner, curve
        self.level = inner.level if inner.laws() else "system"
        self.supports_live_setting = inner.supports_live_setting

    def laws(self) -> tuple:
        return self.inner.laws()

    def init_state(self):
        return self.inner.init_state()

    def process(self, x, state) -> tuple:
        return self.inner.process(x, state)

    def finish(self, y):
        return self.curve.output(self.inner.finish(y))


#: what a :class:`Figure` is: ``"given"`` (a device value given to the topology), ``"derived"`` (computed from the response, the
#: loading and what was given), ``"stated"`` (the system level's own figure, kept for comparison)
FIGURE_ORIGINS = ("given", "derived", "stated")


class Figure(NamedTuple):
    """One figure of a block's ``figures()``.

    Attributes
    ----------
    name : str
    value : float or tuple of float
        One value, or one per setting.
    unit : str
    origin : {"given", "derived", "stated"}
    source : FigureSource or str, optional
        A stated figure's source.
    """

    name: str
    value: object
    unit: str
    origin: str
    source: object = None


class CircuitFigures:
    """What a block's ``figures()`` gives: the circuit's figures, each given or derived, and the stated figures the
    circuit took over, for comparison. A family's own class (:class:`~linkelf.core.signal.analog.ctle_contract.CtleFigures`,
    :class:`~linkelf.core.signal.analog.tia_contract.TiaFigures`) names its figures.

    Parameters
    ----------
    figures : sequence of Figure
        The circuit's.
    stated : sequence of Figure, default ()
        The system level's own figures the circuit replaced in the run (origin ``"stated"``), with their sources.

    Examples
    --------
    >>> f = CircuitFigures([Figure("output_swing_v", 0.35, "V", "derived")], [Figure("output_swing_v", 0.36, "V", "stated", "design")])
    >>> f["output_swing_v"].value, f.stated_value("output_swing_v")
    (0.35, 0.36)
    """

    def __init__(self, figures, stated=()):
        self.figures = tuple(figures)
        self.stated = tuple(stated)
        for f in self.figures + self.stated:
            if f.origin not in FIGURE_ORIGINS:
                raise ValueError(f"a figure's origin is one of {FIGURE_ORIGINS}, not {f.origin!r}")

    def __getitem__(self, name: str) -> Figure:
        for f in self.figures:
            if f.name == name:
                return f
        raise KeyError(name)

    def __contains__(self, name: str) -> bool:
        return any(f.name == name for f in self.figures)

    @property
    def names(self) -> tuple:
        """The circuit's figures' names, in order."""
        return tuple(f.name for f in self.figures)

    def stated_value(self, name: str):
        """The stated figure of that name the circuit took over; None when none was stated."""
        return next((f.value for f in self.stated if f.name == name), None)

    def table(self) -> str:
        """Every figure on its own line, the stated ones after with their source."""
        def text(v):
            if isinstance(v, tuple):
                return "(" + ", ".join(f"{x:.6g}" if isinstance(x, float) else str(x) for x in v) + ")"
            return f"{v:.6g}" if isinstance(v, float) else str(v)
        rows = [f"{f.name}: {text(f.value)} {f.unit} ({f.origin})" for f in self.figures]
        rows += [f"{f.name}: {text(f.value)} {f.unit} (stated{', ' + str(f.source) if f.source is not None else ''})"
                 for f in self.stated]
        return "\n".join(rows)

    def __repr__(self) -> str:
        return f"{type(self).__name__}({len(self.figures)} figures, {len(self.stated)} stated)"


class FreeVariable(NamedTuple):
    """One circuit value a realization may choose: what a topology's closed form leaves free below its system level,
    with the bounds it may take, as a topology's ``free_variables()`` gives them. A realization pass gathers them from every member of
    a group, solves for the group's objective and hands each member its values (``realize(values)``); the member's own specification
    is never one of them.

    Attributes
    ----------
    name : str
    value : float
        Its value in the circuit as it stands (the closed form's: the solver's seed).
    low, high : float
        Its bounds (each from a profile row with its source, or the topology's own where it is used alone).
    unit : str
    source : str
        Where the bounds come from.
    integer : bool
        A whole number (a count of sections, of stages).

    Examples
    --------
    >>> v = FreeVariable("damping", 0.866, 0.6, 1.0)
    >>> v.low < v.value < v.high, v.integer
    (True, False)
    """

    name: str
    value: float
    low: float
    high: float
    unit: str = ""
    source: str = ""
    integer: bool = False


def check_values(variables, values) -> dict:
    """``values`` (a mapping of name to value) checked against ``variables`` (FreeVariables): every name one of them, each value within
    its bounds and whole where it must be; returns them as floats (or ints).

    Raises
    ------
    ValueError
        A name that is not a free variable, a value outside its bounds or not whole where it must be.

    Examples
    --------
    >>> check_values((FreeVariable("n", 4, 2, 8, integer=True),), {"n": 6})
    {'n': 6}
    """
    by = {v.name: v for v in variables}
    out = {}
    for k, x in dict(values or {}).items():
        if k not in by:
            raise ValueError(f"{k!r} is not a free variable here; the free variables are {sorted(by) or 'none'}")
        v = by[k]
        x = float(x)
        if not (v.low * (1 - 1e-12) <= x <= v.high * (1 + 1e-12)):
            raise ValueError(f"{k} = {x!r} is outside its bounds [{v.low!r}, {v.high!r}]")
        if v.integer:
            if x != round(x):
                raise ValueError(f"{k} is a whole number, not {x!r}")
            out[k] = int(round(x))
        else:
            out[k] = x
    return out
