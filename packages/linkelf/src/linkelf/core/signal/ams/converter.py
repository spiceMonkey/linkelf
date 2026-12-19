"""The static errors of a data converter, a DAC's or an ADC's: the errors of its levels and the mismatch of its interleaved lanes.

A converter's grid comes from :func:`~linkelf.core.signal.ams.adc.adc_new`, which is ideal. What a real part adds to it and keeps from
sample to sample is here, in one form for both converters:

- **Level errors** (INL). One error per level of a DAC, or per decision threshold of an ADC, in LSB from the straight line through the end
  points. They are given, or drawn as the mismatch of the unit elements that make the levels (:func:`unit_element_inl`).
- **Interleaved lanes.** M converters take the samples in turn, the sample k by lane k mod M (:func:`lane_index`), each with its own
  offset o and gain g: the lane gives g x + o (:func:`lane_transform`), at an ADC's input and at a DAC's output.

A part's errors are the part's, not the run's: a drawn one is the same for the same seed, whatever the run's own seed. The lanes' timing
errors are a clock's and belong to the clock's jitter levels (:mod:`linkelf.core.noise.jitter`).

What the errors cost a sine of amplitude A at frequency f, over M lanes (the usual closed forms): offsets leave tones at the multiples of
f_s / M that hold the offsets' variance about their mean, whatever A; gains leave images of the sine at +-f + m f_s / M that hold A^2 / 2
times the gains' variance about their mean, so the SNDR is (mean g)^2 / var(g).
:mod:`linkelf.core.analysis.converter_test` measures them.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

__all__ = ["ConverterErrors", "lane_index", "lane_transform", "drawn_lanes", "unit_element_inl"]


def _stream(seed: int, what: int) -> np.random.Generator:
    """The random stream of one kind of error of a part: the lanes' and the levels' do not share theirs, so one seed may serve both."""
    return np.random.default_rng([int(seed), what])


def _row(name, values) -> tuple:
    v = np.asarray(values, dtype=float)
    if v.ndim != 1 or not np.all(np.isfinite(v)):
        raise ValueError(f"{name} must be a row of finite numbers")
    return tuple(v.tolist())


@dataclass(frozen=True)
class ConverterErrors:
    """A converter part's static errors, none by default.

    Parameters
    ----------
    lanes : int, default 1
        Interleaved converters M, the sample k taken by lane k mod M.
    offset_v : sequence of float, optional
        Each lane's offset, V (at an ADC's input, at a DAC's output). Empty: none.
    gain : sequence of float, optional
        Each lane's gain, 1 for an ideal one. Empty: 1 on every lane.
    inl_lsb : sequence of float, or of rows, optional
        The level errors in LSB: one per level of a DAC (2^N), one per threshold of an ADC (2^N - 1), the same on every lane, or a row per
        lane. Empty: none.

    Examples
    --------
    >>> e = ConverterErrors(lanes=2, offset_v=(0.001, -0.001))
    >>> e.none, ConverterErrors(lanes=4).none, e.gains.tolist()
    (False, True, [1.0, 1.0])
    """

    lanes: int = 1
    offset_v: tuple = ()
    gain: tuple = ()
    inl_lsb: tuple = ()

    def __post_init__(self):
        if int(self.lanes) != self.lanes or self.lanes < 1:
            raise ValueError("lanes must be a whole number, at least 1")
        object.__setattr__(self, "lanes", int(self.lanes))
        for name in ("offset_v", "gain"):
            row = _row(name, getattr(self, name))
            if row and len(row) != self.lanes:
                raise ValueError(f"{name} holds {len(row)} values for {self.lanes} lanes: give one per lane")
            object.__setattr__(self, name, row)
        if any(not g > 0 for g in self.gain):
            raise ValueError("gain must be positive on every lane")
        rows = tuple(self.inl_lsb)
        if rows and np.ndim(rows[0]):
            rows = tuple(_row("inl_lsb", r) for r in rows)
            if len(rows) != self.lanes or len({len(r) for r in rows}) != 1:
                raise ValueError(f"inl_lsb holds rows {[len(r) for r in rows]} for {self.lanes} lanes: give one row, or one of the same "
                                 "length per lane")
        else:
            rows = _row("inl_lsb", rows)
        object.__setattr__(self, "inl_lsb", rows)

    @property
    def offsets_v(self) -> np.ndarray:
        """Each lane's offset, V."""
        return np.asarray(self.offset_v) if self.offset_v else np.zeros(self.lanes)

    @property
    def gains(self) -> np.ndarray:
        """Each lane's gain."""
        return np.asarray(self.gain) if self.gain else np.ones(self.lanes)

    @property
    def none(self) -> bool:
        """Whether the part is ideal: every offset 0, every gain 1 and every level error 0."""
        return not (np.any(self.offsets_v) or np.any(self.gains != 1.0) or (len(self.inl_lsb) and np.any(np.asarray(self.inl_lsb))))

    def inl_rows(self, n: int) -> np.ndarray:
        """The level errors in LSB, shape (lanes, n), refused where the part holds another number of them than ``n``."""
        if not self.inl_lsb:
            return np.zeros((self.lanes, n))
        rows = np.atleast_2d(np.asarray(self.inl_lsb))
        if rows.shape[1] != n:
            raise ValueError(f"inl_lsb holds {rows.shape[1]} level errors where the converter has {n} levels or thresholds")
        return np.broadcast_to(rows, (self.lanes, n))


def lane_index(start: int, n: int, lanes: int) -> np.ndarray:
    """The lane that takes each of the samples ``start`` to ``start + n - 1``: k mod M, by the sample's own index, so any cutting into
    chunks gives the same lanes.

    Examples
    --------
    >>> lane_index(5, 4, 4).tolist()
    [1, 2, 3, 0]
    """
    return (int(start) + np.arange(int(n))) % int(lanes)


def lane_transform(x, start: int, errors: ConverterErrors) -> np.ndarray:
    """Each sample through its lane's gain and offset, g x + o; the samples themselves where every lane is ideal.

    Examples
    --------
    >>> lane_transform([1.0, 1.0, 1.0], 1, ConverterErrors(lanes=2, offset_v=(0.0, 0.1), gain=(1.0, 2.0))).tolist()
    [2.1, 1.0, 2.1]
    """
    x = np.asarray(x, dtype=float)
    if not (np.any(errors.offsets_v) or np.any(errors.gains != 1.0)):
        return x
    k = lane_index(start, x.size, errors.lanes)
    return errors.gains[k] * x + errors.offsets_v[k]


def drawn_lanes(lanes: int, *, offset_rms_v: float = 0.0, gain_rms: float = 0.0, seed: int = 0, inl_lsb=()) -> ConverterErrors:
    """A part whose lanes' offsets and gains are drawn: independent normal values about 0 and about 1, the same for the same seed. The
    offsets do not change with ``gain_rms``, nor the gains with ``offset_rms_v``. Their means stay in: a common offset and a common gain.

    Examples
    --------
    >>> a, b = drawn_lanes(4, offset_rms_v=1e-3, seed=3), drawn_lanes(4, offset_rms_v=1e-3, gain_rms=0.01, seed=3)
    >>> a.offset_v == b.offset_v, a.gain, len(b.gain)
    (True, (), 4)
    """
    if offset_rms_v < 0 or gain_rms < 0:
        raise ValueError("offset_rms_v and gain_rms must be at least 0")
    z = _stream(seed, 1).normal(size=(2, int(lanes)))
    return ConverterErrors(lanes, tuple(offset_rms_v * z[0]) if offset_rms_v else (), tuple(1.0 + gain_rms * z[1]) if gain_rms else (),
                           inl_lsb)


def unit_element_inl(n_bits: int, mismatch_rms: float, *, thermometer_bits: int = 0, seed: int = 0) -> np.ndarray:
    """The level errors of a converter made of 2^N - 1 unit elements whose values spread by ``mismatch_rms`` (relative, independent,
    normal), in LSB from the straight line through the end points; the same for the same seed.

    The T = ``thermometer_bits`` most significant bits switch 2^T - 1 equal segments of 2^(N - T) units one after the other; the others are
    binary, bit b holding 2^b units. To first order in the mismatch s the error of level k has the variance s^2 k (1 - k / (2^N - 1))
    whatever the segmentation, at most s sqrt(2^N - 1) / 2 at mid-scale; the segmentation sets the steps: the largest, where the
    binary bits all switch off and one segment on (or, with no segment, at mid-scale), has the standard deviation
    s sqrt(2^(N - T + 1) - 1), or s sqrt(2^N - 1) with none.

    Parameters
    ----------
    n_bits : int
        Whole bits N.
    mismatch_rms : float
        Standard deviation of one unit over its value.
    thermometer_bits : int, default 0
        T, 0 to N.
    seed : int

    Returns
    -------
    numpy.ndarray
        2^N errors, the first and the last 0. They are a DAC's. An ADC that compares with such levels (a successive-approximation ADC's
        capacitor array) has the thresholds' errors ``[1:]``, the threshold between codes k - 1 and k being the level k.

    Examples
    --------
    >>> e = unit_element_inl(6, 0.02, thermometer_bits=2, seed=1)
    >>> e.size, float(e[0]), abs(float(e[-1])) < 1e-12, bool(np.abs(e).max() < 4 * 0.02 * np.sqrt(63) / 2)
    (64, 0.0, True, True)
    """
    if int(n_bits) != n_bits or n_bits < 1:
        raise ValueError("a converter's level errors need a whole number of bits")
    if int(thermometer_bits) != thermometer_bits or not 0 <= thermometer_bits <= n_bits:
        raise ValueError(f"thermometer_bits must be a whole number from 0 to {n_bits}")
    if not mismatch_rms >= 0:
        raise ValueError("mismatch_rms must be at least 0")
    binary = int(n_bits) - int(thermometer_bits)
    rng = _stream(seed, 2)
    segments = mismatch_rms * np.sqrt(2.0**binary) * rng.normal(size=2 ** int(thermometer_bits) - 1)
    bits = mismatch_rms * np.sqrt(2.0 ** np.arange(binary)) * rng.normal(size=binary)
    k = np.arange(2 ** int(n_bits))
    on = (k[:, None] >> np.arange(binary)) & 1
    level = k + np.concatenate(([0.0], np.cumsum(segments)))[k >> binary] + on @ bits
    return level * (k[-1] / level[-1]) - k
