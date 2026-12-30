"""Stages: the building pieces of a block.

A stage is one step of a block's signal path. Its kind is generic and its content belongs to the block. An engine
needs to know these four kinds and no block by name, so adding a block means listing its stages. There are three
levels: a numerical tool in :mod:`linkelf.core` works on arrays; a stage holds one block's values and names the tools;
a block is the thing modelled, its settings and an ordered list of stages.

- :class:`Filter`: a response with memory: linear, as poles and zeros, as a table of H(f) or as S-parameters; or a 2D LUT over the
  pattern of symbols in its span (a DPD FFE), linear only when its entries are a linear FFE's;
- :class:`TransferCurve`: output as a function of input: the identity on an analog block unless a characterized curve
  replaces it, a device's own curve on the optical blocks (a modulator's transmission, a photodetector's square law);
- :class:`Source`: symbols, noise, jitter or an optical field, each declared once;
- :class:`Decision`: where the clock and the slicer act: the sampling instant, the sample, the slice, and the loops.

A block lists its stages in :meth:`~linkelf.blocks.base.Block.stages`. A stage with ``forward`` holds code the block
runs. A stage without it declares something: what a :class:`Source` declares is realized by the code of a stage that
runs, or placed in the link by :func:`~linkelf.blocks.noise.place_noise`, and each block says which in its ``stages``.
A block's state is one object, so one stage of a block runs today, and the time-domain engine runs it
(:meth:`Block.walk <linkelf.blocks.base.Block.walk>`).

An S-parameter block has no transfer function of its own, so a :class:`Filter` that holds one cascades with its
neighbours and converts once. Every other :class:`Filter` is one-way and ends a network section, as a
transfer curve does, since a curve has no S-parameters. For that reason the pieces of a
section, linear by construction, list no curve, and every other analog block has one.

Examples
--------
>>> from linkelf.blocks import Ctle, CtleStage
>>> from linkelf.core.types import TimeBase
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
>>> c = Ctle("ctle", tb, CtleStage(10.625e9, 26.5625e9, 53.125e9, -6.0))
>>> [type(s).__name__ for s in c.stages()]
['Filter', 'TransferCurve']
>>> c.stages()[0].form_name, c.stages()[1].is_linear
('analytical', True)
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Literal

import numpy as np

from linkelf.core.operators.filters import Zpk, zpk_response
from linkelf.core.operators.lut import Lut2d
from linkelf.core.operators.numeric import interp_polar
from linkelf.core.operators.transfer_curves import (SATURATION_TOLERANCE, CurvePoints, TanhCompression, TanhSaturation,
                                                   saturation_fit)
from linkelf.core.types import Response

__all__ = ["Stage", "Filter", "TransferCurve", "Source", "Decision"]


@dataclass(frozen=True)
class Stage:
    """One step of a block's path.

    Parameters
    ----------
    name : str
        What this step is, within its block.
    forward : callable, optional
        ``forward(chunk, state, settings) -> ProcessResult``, code the block runs. None: the stage declares.
    """

    name: str = ""
    forward: Callable | None = field(default=None, repr=False, compare=False)


@dataclass(frozen=True)
class Filter(Stage):
    """A response with memory: a linear one in one of three forms, or a 2D LUT over a pattern of symbols.

    Parameters
    ----------
    form : Zpk, sequence of Zpk, Response, two-port block or Lut2d
        Poles and zeros (analytical), a table of H(f) (a :class:`~linkelf.core.types.Response` of kind
        ``"frequency"``), or a block with S-parameters. None: the response is only ``h``, computed for a grid. A
        :class:`~linkelf.core.operators.lut.Lut2d` (``"lut"``) is the DPD FFE's table: linear only when its entries
        are a linear FFE's (:attr:`is_linear`); one that is not is refused by the statistical engine, as a curve that is not
        linear is, and runs in the time domain.
    h : callable, optional
        ``h(f_hz)``, the response the block's code applies, on any grid. It wins over ``form``, since an analog
        response run on the sample grid is the discretized one.
    slow : bool, default False
        A corner far below anything a pulse holds: a time-domain run filters with it, and a statistical run carries it as noise.
    """

    form: object = field(default=None, compare=False)
    h: Callable | None = field(default=None, repr=False, compare=False)
    slow: bool = False

    @property
    def form_name(self) -> Literal["analytical", "table", "sparams", "computed", "lut"]:
        """Which form this filter takes."""
        if isinstance(self.form, Zpk) or (isinstance(self.form, tuple) and self.form
                                          and all(isinstance(z, Zpk) for z in self.form)):
            return "analytical"
        if isinstance(self.form, Response):
            return "table"
        if isinstance(self.form, Lut2d):
            return "lut"
        return "computed" if self.form is None else "sparams"

    @property
    def is_linear(self) -> bool:
        """False only for a 2D LUT whose entries are not a linear FFE's."""
        return not isinstance(self.form, Lut2d) or self.form.is_linear

    @property
    def ends_section(self) -> bool:
        """False for S-parameters, which cascade with their neighbours."""
        return self.form_name != "sparams"

    def response(self, f_hz) -> np.ndarray:
        """H(f) on ``f_hz``.

        Raises
        ------
        ValueError
            The filter holds S-parameters: their transfer function belongs to the section they cascade into; or a 2D LUT with no
            ``h``, which has no frequency response unless it is linear.
        """
        f_hz = np.asarray(f_hz, dtype=float)
        if self.h is not None:
            return self.h(f_hz)
        name = self.form_name
        if name == "analytical":
            zpks = (self.form,) if isinstance(self.form, Zpk) else self.form
            return np.prod([zpk_response(f_hz, z) for z in zpks], axis=0)
        if name == "table":
            return interp_polar(f_hz, self.form.f_hz, self.form.values)
        if name == "lut":
            raise ValueError(f"{self.name or 'this filter'}: a 2D LUT has a frequency response only as the linear FFE its block gives")
        raise ValueError(f"{self.name or 'this filter'}: S-parameters have no transfer function by themselves; "
                         "the section they cascade into has one")


@dataclass(frozen=True)
class TransferCurve(Stage):
    """Output as a function of input, y = curve(x), static: the curve of the filter, curve, filter.

    Every block on a signal path supplies one but the pieces of a network section, linear by construction (rule 9), in one of three forms:

    - ``"linear"``: y = x, an analog block's default (:meth:`linear`); the block's gain stays in its filter;
    - ``"analytic"``: a callable from the device's physics: a modulator's transmission, a photodetector's square law;
    - ``"characterized"``: measured or simulated points (:meth:`from_points`) or the fitted saturation model, y = L (tanh(u) + b
      tanh(u)^2), u = g x / L, from whichever figures are stated: the output swing, the 1 dB point, the third-order intercept, a
      THD and an HD2 (:meth:`saturation`; :meth:`compression` and :meth:`compression_from_thd` are its forms of one figure), with
      its ``source`` recorded.

    A characterization tool can replace a block's linear curve by another without changing the block
    (:meth:`Block.with_curve <linkelf.blocks.base.Block.with_curve>`). DSP blocks, which carry no physical curve, list no
    curve. The statistical engine walks the pulse while every curve of a link is linear and refuses a link with any
    other, which the time-domain engine runs, the block's filter first and then its curve, sample by sample. A
    curve ends a network section, since it has no S-parameters.

    Parameters
    ----------
    name : str
    forward : callable, optional
        As :class:`Stage`: on the optical blocks the curve's stage holds the block's code.
    curve : callable, optional
        ``curve(x) -> y`` on arrays, elementwise. None: the identity, with ``form`` "linear".
    takes, gives : str
        What ``x`` and ``y`` are, with their units, as the block says.
    form : {"linear", "analytic", "characterized"}, optional
        Default: "linear" with no ``curve``, else "analytic".
    source : str or FigureSource, default ""
        Where a characterized curve comes from (a measurement, a simulation, a data sheet): free text, or a
        :class:`~linkelf.core.types.FigureSource`.

    Raises
    ------
    ValueError
        A linear form with a curve, another form without one, or a characterized curve with no source.

    Examples
    --------
    >>> c = TransferCurve("square law", curve=lambda e: 0.8 * abs(e) ** 2, takes="field, sqrt(W)", gives="current, A")
    >>> c.form, c.is_linear, round(float(c.output(0.1)), 12), round(float(c.slope(0.1)), 9)
    ('analytic', False, 0.008, 0.16)
    >>> TransferCurve.linear().is_linear, float(TransferCurve.linear().output(0.3))
    (True, 0.3)
    >>> k = TransferCurve.compression(gain=1.0, input_1db_v=0.5, source="data sheet")
    >>> k.form, round(float(20 * np.log10(k.output(0.5) / 0.5)), 6)
    ('characterized', -1.0)
    """

    curve: Callable | None = field(default=None, repr=False, compare=False)
    takes: str = ""
    gives: str = ""
    form: Literal["linear", "analytic", "characterized"] | None = None
    source: object = ""

    def __post_init__(self):
        form = self.form or ("linear" if self.curve is None else "analytic")
        if form not in ("linear", "analytic", "characterized"):
            raise ValueError(f"{self.name or 'a transfer curve'}: form is 'linear', 'analytic' or 'characterized', not {form!r}")
        if (form == "linear") != (self.curve is None):
            raise ValueError(f"{self.name or 'a transfer curve'}: a linear curve is y = x and holds no callable; any other form holds one")
        if form == "characterized" and not self.source:
            raise ValueError(f"{self.name or 'a transfer curve'}: a characterized curve records its source")
        object.__setattr__(self, "form", form)

    @classmethod
    def linear(cls, name: str = "linear", *, takes: str = "", gives: str = "") -> "TransferCurve":
        """The identity, y = x: what an analog block supplies by default."""
        return cls(name, takes=takes, gives=gives)

    @classmethod
    def from_points(cls, x, y, *, source: str, name: str = "measured", takes: str = "", gives: str = "") -> "TransferCurve":
        """A characterized curve through measured or simulated points
        (:class:`~linkelf.core.operators.transfer_curves.CurvePoints`)."""
        return cls(name, curve=CurvePoints(x, y), takes=takes, gives=gives, form="characterized", source=source)

    @classmethod
    def compression(cls, *, gain: float = 1.0, input_1db_v: float | None = None, input_ip3_v: float | None = None,
                    source: str, name: str = "compression", takes: str = "", gives: str = "") -> "TransferCurve":
        """A characterized compression, y = L tanh(g x / L) (:class:`~linkelf.core.operators.transfer_curves.TanhCompression`),
        its limit fitted to the input amplitude of the 1 dB compression point or of the third-order intercept, one of them.

        ``input_1db_v`` is the static curve's point: the input at which the curve itself is 1 dB under g x (g x / L = 0.6125).
        A tone's fundamental is 1 dB down at 1.164 times that amplitude, which is what a data sheet's P1dB usually states:
        divide a tone's figure by 1.164 before giving it here, or the curve compresses 16 % later than the part.

        The time domain applies a curve sample by sample at the grid's rate, with no oversampling
        (:meth:`~linkelf.blocks.base.Block.process`): the harmonics it makes above half the sample rate fold back into the band
        (:meth:`~linkelf.blocks.base.Block.walk` states the size on a driver's tanh: 5e-6 of the outer level at 8 samples per
        UI).

        Raises
        ------
        ValueError
            Neither or both of ``input_1db_v`` and ``input_ip3_v``.
        """
        if (input_1db_v is None) == (input_ip3_v is None):
            raise ValueError("give input_1db_v or input_ip3_v, one of them")
        return cls.saturation(gain=gain, input_1db_v=input_1db_v, input_ip3_v=input_ip3_v, source=source, name=name, takes=takes,
                              gives=gives)

    @classmethod
    def compression_from_thd(cls, *, thd: float, amplitude_v: float, gain: float = 1.0, source: str, name: str = "compression",
                             takes: str = "", gives: str = "") -> "TransferCurve":
        """A characterized compression, y = L tanh(g x / L), its limit fitted to a data sheet's total harmonic distortion at a
        swing (:func:`~linkelf.core.operators.transfer_curves.tanh_limit_from_thd`).

        Parameters
        ----------
        thd : float
            The THD as a ratio, 0.02 for 2 %: the RMS of the harmonics over the fundamental's
            (:func:`~linkelf.core.operators.transfer_curves.tanh_thd`), in (0, 0.4834).
        amplitude_v : float
            The peak of the tone at the curve's input at which the data sheet states it: on a driver, whose curve sits on its
            output, the full swing's peak before the compression.
        gain : float, default 1
            The small-signal gain g.
        source, name, takes, gives
            As :meth:`compression`.

        Raises
        ------
        ValueError
            A gain or an amplitude not above 0, or a THD outside (0, sqrt(pi^2 / 8 - 1)).

        Examples
        --------
        >>> k = TransferCurve.compression_from_thd(thd=0.02, amplitude_v=0.6, source="driver data sheet: 2 % THD at full swing")
        >>> k.form, round(0.6 / k.curve.limit, 3)                     # the full swing at about half the limit
        ('characterized', 0.505)
        """
        return cls.saturation(gain=gain, thd=thd, amplitude_v=amplitude_v, source=source, name=name, takes=takes, gives=gives)

    @classmethod
    def saturation(cls, *, gain: float = 1.0, output_swing_v: float | None = None, input_1db_v: float | None = None,
                   input_ip3_v: float | None = None, thd: float | None = None, hd2: float | None = None,
                   amplitude_v: float | None = None, source, name: str = "saturation", takes: str = "", gives: str = "",
                   tolerance: float = SATURATION_TOLERANCE) -> "TransferCurve":
        """The system level's one memoryless model, y = L (tanh(u) + b tanh(u)^2), u = g x / L, fitted from whichever figures are
        stated (:func:`~linkelf.core.operators.transfer_curves.saturation_fit`).

        The output swing L, the 1 dB point, the third-order intercept or a THD at an amplitude each fix L; an HD2 at an amplitude fixes
        the even term b at that L. Two or more figures for L must agree within ``tolerance`` (5 %): the one with the
        least rounding is used (the swing, the intercept, the 1 dB point, the THD, in that order) and the others are kept as checks on
        the curve (:class:`~linkelf.core.operators.transfer_curves.TanhSaturation`'s ``figures``). One figure of L and no HD2 gives
        :class:`~linkelf.core.operators.transfer_curves.TanhCompression` itself, the curve :meth:`compression` and
        :meth:`compression_from_thd` have always given, to the bit.

        On a block the curve sits on its output, after its filter (a CTLE's or a TIA's, as ``with_curve``): its input is the block's
        output before the curve, so a figure stated at the block's input is first carried through the block's gain
        (:meth:`Ctle.curve_from_input <linkelf.blocks.analog.Ctle.curve_from_input>`).

        Parameters
        ----------
        gain : float, default 1
            The small-signal gain g.
        output_swing_v : float, optional
            L, the output's limit, V (the natural figure of a CTLE).
        input_1db_v, input_ip3_v : float, optional
            The static curve's 1 dB point and the third-order intercept at the curve's input, V (as :meth:`compression`).
        thd, hd2 : float, optional
            Ratios at ``amplitude_v``: a THD in (0, 0.4834); an HD2 0 or more. A THD stated beside an HD2 is the total, every
            harmonic from the second up with HD2's among them, not the odd harmonics alone
            (:func:`~linkelf.core.operators.transfer_curves.saturation_fit`).
        amplitude_v : float, optional
            The tone's peak at the curve's input at which ``thd`` and ``hd2`` are stated.
        source : str or FigureSource
            Where the figures come from (required: a characterized curve records it).
        name, takes, gives : str
        tolerance : float, default :data:`~linkelf.core.operators.transfer_curves.SATURATION_TOLERANCE`

        Raises
        ------
        ValueError
            No figure that fixes L (an HD2 alone), two that disagree by more than ``tolerance`` (both values of L printed with the
            tolerance), a figure out of its range, a gain or an amplitude not above 0 (:func:`~linkelf.core.operators.transfer_curves.saturation_fit`).

        Examples
        --------
        >>> from linkelf.core.types import FigureSource
        >>> k = TransferCurve.saturation(output_swing_v=0.35, source=FigureSource("design", "CTLE output swing"))
        >>> k.form, k.curve.limit, round(float(k.output(10.0)), 6)
        ('characterized', 0.35, 0.35)
        >>> e = TransferCurve.saturation(output_swing_v=0.35, hd2=0.01, amplitude_v=0.2, source="simulation")
        >>> round(e.curve.even, 4), [f[0] for f in e.curve.figures]
        (0.0398, ['output_swing_v'])
        """
        fit = saturation_fit(gain=gain, output_swing_v=output_swing_v, input_1db_v=input_1db_v, input_ip3_v=input_ip3_v, thd=thd,
                             hd2=hd2, amplitude_v=amplitude_v, tolerance=tolerance)
        if fit.even == 0.0 and len(fit.figures) == 1 and hd2 is None:
            curve = TanhCompression(float(gain), fit.limit)
        else:
            curve = TanhSaturation(float(gain), fit.limit, fit.even, figures=fit.figures)
        return cls(name, curve=curve, takes=takes, gives=gives, form="characterized", source=source)

    @property
    def is_linear(self) -> bool:
        """Whether this is the identity."""
        return self.form == "linear"

    def output(self, x) -> np.ndarray:
        """y = curve(x); x itself for a linear curve."""
        x = np.asarray(x)
        return x if self.curve is None else self.curve(x)

    def slope(self, x, dx: float | None = None) -> np.ndarray:
        """dy/dx at ``x``, by a central difference of step ``dx`` (default: 1e-6 of the largest |x|, at least 1e-6); 1 for a
        linear curve."""
        x = np.asarray(x, dtype=float)
        if self.curve is None:
            return np.ones_like(x)
        h = float(dx) if dx is not None else 1e-6 * max(float(np.max(np.abs(x), initial=0.0)), 1.0)
        return (self.output(x + h) - self.output(x - h)) / (2.0 * h)


@dataclass(frozen=True)
class Source(Stage):
    """Something that enters the path, declared once.

    Parameters
    ----------
    what : {"noise", "jitter", "interference", "symbols", "field"}
        ``"field"``: an optical source, a laser, whose field enters the path. ``"interference"``: copies of the signal itself that
        the block adds, a reflection's (rule 8). It is no noise, so no engine reads it as one; it is declared
        because :meth:`~linkelf.blocks.base.Block.quiet` takes it away with the noise.
    declares : tuple
        For noise and jitter, the block's declarations (:class:`~linkelf.core.types.NoiseSource`,
        :class:`~linkelf.core.noise.declarations.NoiseDeclaration` or
        :class:`~linkelf.core.noise.declarations.BlockNoise`); for an optical block, its optical noise
        (:class:`~linkelf.blocks.optical.OpticalNoise`). Each engine realizes them its own way. For interference, the pairs of
        reflections whose copies are applied (:class:`~linkelf.blocks.optical.ReflectionPair`).
    """

    what: Literal["noise", "jitter", "interference", "symbols", "field"] = "noise"
    declares: tuple = field(default=(), compare=False)


@dataclass(frozen=True)
class Decision(Stage):
    """Where the clock and the slicer act.

    Parameters
    ----------
    acts : {"sample", "quantize", "slice", "clock"}
        ``"sample"`` takes the value at the sampling instant, ``"quantize"`` an ADC or DAC, ``"slice"`` a decision on a
        symbol, and ``"clock"`` the recovered clock.
    """

    acts: Literal["sample", "quantize", "slice", "clock"] = "slice"
