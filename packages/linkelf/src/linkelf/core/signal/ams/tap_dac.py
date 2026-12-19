"""A tap DAC: the taps an equalizer's hardware applies for the taps it is asked for.

An analog or mixed-signal equalizer (a DFE's feedback, an analog FFE's tap weights, a driver's segment groups) sets each tap by an
integer code of a DAC: a step (its resolution) and a range of codes. The taps it applies are the codes times the step, and a request
outside the range saturates. An adaptation keeps updating the taps it asks for, as a hardware loop updates its codes, and the block
realizes them (:meth:`~linkelf.blocks.equalizer.TapEqualizer.realized_taps`); the solve (:func:`~linkelf.core.signal.dsp.adapt.solve_taps`)
is unchanged.

- :func:`tap_dac` builds a DAC from its bits and full scale in one of three codings: ``"sign-magnitude"`` (codes -(2^(N-1) - 1) to
  2^(N-1) - 1, the full scale reached both ways), ``"twos-complement"`` (codes -2^(N-1) to 2^(N-1) - 1, the full scale reached below
  only) and ``"unsigned"`` (codes 0 to 2^N - 1); a :class:`TapDac` may also be written by hand, per tap.
- :func:`tap_dac_realize` rounds each tap to its nearest code, half away from zero (so a tap and its negative realize to negatives
  of each other), clips the code to its range, and reports the codes, the taps applied and which requests saturated.

The taps are in the block's own units (a DFE tap relative to the slicer's outer level, an FFE tap in V/V), and so are ``lsb`` and the
full scale. The DAC's nonlinearity (INL, DNL), its settling and its noise are not here: a block that has them adds them where its
hardware puts them.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

__all__ = ["TapDac", "RealizedTaps", "TAP_DAC_CODINGS", "tap_dac", "tap_dac_realize"]

#: the codings :func:`tap_dac` builds
TAP_DAC_CODINGS = ("sign-magnitude", "twos-complement", "unsigned")


class TapDac(NamedTuple):
    """A tap DAC: each tap's step and its range of codes, one value for every tap or one per tap.

    Attributes
    ----------
    lsb : float or tuple of float
        The step, in the taps' units, above 0.
    code_min, code_max : int or tuple of int
        The lowest and highest code.
    """

    lsb: object
    code_min: object
    code_max: object


class RealizedTaps(NamedTuple):
    """What a tap DAC applies for the taps asked (:func:`tap_dac_realize`).

    Attributes
    ----------
    taps : numpy.ndarray
        The taps applied: ``codes * lsb``.
    codes : numpy.ndarray of int64
    requested : numpy.ndarray
        The taps asked for.
    clipped : numpy.ndarray of bool
        The requests outside the range, saturated at its end.
    """

    taps: np.ndarray
    codes: np.ndarray
    requested: np.ndarray
    clipped: np.ndarray


def tap_dac(bits, full_scale, *, coding: str = "sign-magnitude") -> TapDac:
    """A tap DAC of ``bits`` over a full scale, in one coding.

    Parameters
    ----------
    bits : int or sequence of int
        The DAC's bits, per tap or one for all: 1 or more (2 or more for a signed coding).
    full_scale : float or sequence of float
        The largest magnitude, in the taps' units, above 0.
    coding : {"sign-magnitude", "twos-complement", "unsigned"}, default "sign-magnitude"
        ``"sign-magnitude"``: codes -(2^(N-1) - 1) to 2^(N-1) - 1, ``lsb = full_scale / (2^(N-1) - 1)``; ``"twos-complement"``: codes
        -2^(N-1) to 2^(N-1) - 1, ``lsb = full_scale / 2^(N-1)``; ``"unsigned"``: codes 0 to 2^N - 1, ``lsb = full_scale / (2^N - 1)``.

    Returns
    -------
    TapDac

    Raises
    ------
    ValueError
        An unknown coding, bits below what the coding needs, or a full scale that is not above 0.

    Examples
    --------
    >>> d = tap_dac(4, 0.7)
    >>> round(d.lsb, 12), d.code_min, d.code_max
    (0.1, -7, 7)
    >>> tap_dac(4, 0.8, coding="twos-complement")[1:], tap_dac((2, 3), 1.0, coding="unsigned").code_max
    ((-8, 7), (3, 7))
    """
    if coding not in TAP_DAC_CODINGS:
        raise ValueError(f"a tap DAC's coding is one of {TAP_DAC_CODINGS}, not {coding!r}")
    n = np.atleast_1d(np.asarray(bits))
    fs = np.atleast_1d(np.asarray(full_scale, dtype=float))
    if not (np.issubdtype(n.dtype, np.integer) and np.all(n >= (1 if coding == "unsigned" else 2))):
        raise ValueError(f"a {coding} tap DAC has whole bits, {1 if coding == 'unsigned' else 2} or more, not {bits!r}")
    if not np.all(np.isfinite(fs) & (fs > 0)):
        raise ValueError(f"a tap DAC's full scale is above 0, not {full_scale!r}")
    n = n.astype(np.int64)
    if coding == "sign-magnitude":
        top = 2 ** (n - 1) - 1
        lo, hi, lsb = -top, top, fs / top
    elif coding == "twos-complement":
        half = 2 ** (n - 1)
        lo, hi, lsb = -half, half - 1, fs / half
    else:
        top = 2 ** n - 1
        lo, hi, lsb = np.zeros_like(top), top, fs / top
    scalar = np.ndim(bits) == 0 and np.ndim(full_scale) == 0

    def out(v, kind):
        v = np.broadcast_to(v, np.broadcast_shapes(n.shape, fs.shape))
        return kind(v[0]) if scalar else tuple(kind(x) for x in v)

    return TapDac(out(lsb, float), out(lo, int), out(hi, int))


def tap_dac_realize(dac: TapDac, taps) -> RealizedTaps:
    """The taps a tap DAC applies for ``taps``: each rounded to its nearest code, half away from zero, the code clipped to its range.

    Parameters
    ----------
    dac : TapDac
    taps : array_like
        The taps asked for; ``dac``'s per-tap values, where given, are one per tap.

    Returns
    -------
    RealizedTaps

    Raises
    ------
    ValueError
        Per-tap values not one per tap; a step not above 0; a range with its lowest code above its highest.

    Examples
    --------
    >>> r = tap_dac_realize(tap_dac(4, 0.7), [0.26, -0.25, 0.04, 0.9])
    >>> r.codes.tolist(), [round(float(t), 12) for t in r.taps], r.clipped.tolist()
    ([3, -3, 0, 7], [0.3, -0.3, 0.0, 0.7], [False, False, False, True])
    """
    x = np.asarray(taps, dtype=float)
    lsb, lo, hi = (np.asarray(v) for v in dac)
    for name, v in (("lsb", lsb), ("code_min", lo), ("code_max", hi)):
        if v.ndim and v.shape != x.shape[-1:]:
            raise ValueError(f"the tap DAC's {name} has {v.size} values, the taps {x.shape[-1] if x.ndim else 1}")
    if not np.all(lsb > 0):
        raise ValueError(f"a tap DAC's step is above 0, not {dac.lsb!r}")
    if np.any(lo > hi):
        raise ValueError(f"a tap DAC's lowest code is at or below its highest, not {dac.code_min!r} to {dac.code_max!r}")
    q = x / lsb
    code = np.sign(q) * np.floor(np.abs(q) + 0.5)
    clipped = (code < lo) | (code > hi)
    codes = np.clip(code, lo, hi).astype(np.int64)
    return RealizedTaps(codes * lsb, codes, x, clipped)
