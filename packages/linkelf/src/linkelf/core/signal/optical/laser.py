"""CW laser: a field realization with average power, Wiener phase noise and relative intensity noise.

The field of a continuous-wave laser (convention: :mod:`linkelf.core.signal.optical.field`) is

    E(t) = sqrt(P_0 (1 + n(t))) exp(j phi(t)),

- phi a Wiener process: independent Gaussian increments whose variance over a time tau is
  2 pi Delta_nu |tau|, Delta_nu the full width at half maximum of the Lorentzian line (C. H. Henry,
  "Theory of the linewidth of semiconductor lasers", IEEE J. Quantum Electron. 18(2), 1982; Agrawal,
  *Fiber-Optic Communication Systems*, 4th ed., chapter 3, "Spectral linewidth");
- n the relative intensity noise (RIN): a zero-mean Gaussian process whose one-sided PSD, in 1/Hz
  (dB/Hz as 10 log10), is the RIN spectrum, so its variance is the integral of the RIN from 0 to
  fs / 2 (Agrawal, chapter 3, "Relative intensity noise"). A flat RIN is white; a shaped one (a
  relaxation-oscillation peak) goes through the shaping filter of
  :func:`linkelf.core.noise.streams.gaussian_noise_new`.

RIN is applied to the power, so the average power stays P_0; where 1 + n would fall below 0 the power is
held at 0 (it never does at the RIN of a transmitter laser). The coherence time of the line is
tau_c = 1 / (pi Delta_nu) (:func:`~linkelf.core.noise.optical.laser.coherence_time_s`), the time over which the phase variance reaches 2.

Realizations come from a ``numpy.random.Generator``: the same generator state gives the same field. A run that
takes the field in pieces reads it from a stream (:func:`cw_laser_new`, :func:`cw_laser_read`), which carries the phase
and the generators' state from one read to the next, so the pieces join into the field one read would give, whatever
their lengths; :func:`cw_laser_field` is one read of a new stream.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.core.noise.streams import gaussian_noise_new, noise_read, white_noise_new
from linkelf.core.noise.optical.laser import _rin_psd, rin_variance

__all__ = ["CwLaserStream", "cw_laser_new", "cw_laser_read", "cw_laser_field"]


class CwLaserStream(NamedTuple):
    """State of a CW laser's field between reads (:func:`cw_laser_new`, :func:`cw_laser_read`).

    The phase generator is held as its bit generator's state, so a stream is data: reading it does not change it.
    """

    power_w: float
    phase_step_rad: float          # standard deviation of the phase change from one sample to the next
    phase_rad: float               # phase of the last sample read; of the first sample before any read
    started: bool                  # whether a sample has been read
    phase_generator: object        # (bit generator type, its state), None without phase noise
    rin: object                    # the RIN's noise stream (linkelf.core.noise.streams), None without RIN


def _generator(held) -> np.random.Generator:
    kind, state = held
    g = np.random.Generator(kind())
    g.bit_generator.state = state
    return g


def cw_laser_new(fs_hz, power_w, rng, *, linewidth_hz=0.0, rin_db_per_hz=None, phase0_rad=0.0, n_fft=4096) -> CwLaserStream:
    """A stream of a CW laser's field: average power, Wiener phase noise and RIN, read in pieces by :func:`cw_laser_read`.

    Parameters
    ----------
    fs_hz : float
        Sample rate in Hz.
    power_w : float
        Average power P_0 in W.
    rng : numpy.random.Generator
        Source of the randomness: phase noise and RIN come from two generators spawned from it, so each
        stays the same whether or not the other is on.
    linewidth_hz : float, default 0
        Lorentzian full width at half maximum Delta_nu in Hz; the phase increment from one sample to the
        next has variance 2 pi Delta_nu / fs. 0 keeps the phase at ``phase0_rad``.
    rin_db_per_hz : float, (array_like, array_like) or callable, optional
        One-sided RIN: a flat level in dB/Hz (white noise of variance 10^(RIN / 10) fs / 2); a pair
        ``(f_hz, rin_db_per_hz)`` interpolated in dB and held beyond its ends; or a callable
        ``f_hz -> dB/Hz``. ``None``: no RIN.
    phase0_rad : float, default 0
        Phase of the first sample.
    n_fft : int, default 4096
        Frequency resolution of a shaped RIN's filter (:func:`linkelf.core.noise.streams.gaussian_noise_new`);
        the filter's start-up is discarded, so the record is stationary from its first sample.

    Returns
    -------
    CwLaserStream

    See Also
    --------
    cw_laser_read, cw_laser_field

    Examples
    --------
    >>> s = cw_laser_new(100e9, 1e-3, np.random.default_rng(1), linewidth_hz=1e6, rin_db_per_hz=-140.0)
    >>> a, s = cw_laser_read(s, 300)
    >>> b, s = cw_laser_read(s, 700)
    >>> one = cw_laser_field(1000, 100e9, 1e-3, np.random.default_rng(1), linewidth_hz=1e6, rin_db_per_hz=-140.0)
    >>> bool(np.allclose(np.r_[a, b], one, rtol=0, atol=1e-15))
    True
    """
    p0, fs, lw = float(power_w), float(fs_hz), float(linewidth_hz)
    if p0 < 0 or lw < 0:
        raise ValueError("power_w and linewidth_hz cannot be negative")
    phase_rng, rin_rng = rng.spawn(2)
    held = (type(phase_rng.bit_generator), phase_rng.bit_generator.state) if lw > 0 else None
    rin = None
    if rin_db_per_hz is not None:
        if np.isscalar(rin_db_per_hz):
            rin = white_noise_new(np.sqrt(rin_variance(rin_db_per_hz, fs)), rin_rng)
        else:
            f = np.arange(int(n_fft) // 2 + 1) * fs / int(n_fft)
            rin = gaussian_noise_new(f, _rin_psd(rin_db_per_hz, f), fs, rin_rng, n_fft=int(n_fft))
            rin, _ = noise_read(rin, rin.fir.size - 1)                # the filter's start-up
    return CwLaserStream(p0, float(np.sqrt(2.0 * np.pi * lw / fs)), float(phase0_rad), False, held, rin)


def cw_laser_read(stream: CwLaserStream, n_samples) -> tuple[np.ndarray, CwLaserStream]:
    """The next ``n_samples`` of a CW laser's field, and the stream after them.

    Parameters
    ----------
    stream : CwLaserStream
        From :func:`cw_laser_new`, or the stream a read returned.
    n_samples : int
        At least 0.

    Returns
    -------
    numpy.ndarray
        Complex envelope in sqrt(W), shape (n_samples,).
    CwLaserStream
        The stream after these samples; ``stream`` itself does not change.

    Notes
    -----
    The phase is the running sum of its steps, so reads of any lengths give the same phases, sum for sum, as one read;
    the RIN comes from a noise stream, which is the same whatever its reads. The samples join exactly.

    Examples
    --------
    >>> s = cw_laser_new(100e9, 2e-3, np.random.default_rng(3))
    >>> e, s = cw_laser_read(s, 3)
    >>> np.round(np.abs(e) ** 2 * 1e3, 12).tolist()
    [2.0, 2.0, 2.0]
    """
    n = int(n_samples)
    if n < 0:
        raise ValueError("n_samples cannot be negative")
    phase, held = np.full(n, stream.phase_rad), stream.phase_generator
    if held is not None and n:
        g = _generator(held)
        steps = g.standard_normal(n - 1 if not stream.started else n) * stream.phase_step_rad
        phase = np.cumsum(np.r_[stream.phase_rad, steps])[0 if not stream.started else 1:]
        held = (held[0], g.bit_generator.state)
    power, rin = np.full(n, stream.power_w), stream.rin
    if rin is not None:
        got = noise_read(rin, n)
        rin = got.stream
        power = stream.power_w * np.clip(1.0 + got.samples, 0.0, None)
    last = float(phase[-1]) if n else stream.phase_rad
    return np.sqrt(power) * np.exp(1j * phase), stream._replace(phase_rad=last, started=stream.started or n > 0,
                                                              phase_generator=held, rin=rin)


def cw_laser_field(n_samples, fs_hz, power_w, rng, *, linewidth_hz=0.0, rin_db_per_hz=None, phase0_rad=0.0,
                   n_fft=4096):
    """A realization of a CW laser's field: average power, Wiener phase noise and RIN.

    Parameters
    ----------
    n_samples : int
        Number of samples.
    fs_hz : float
        Sample rate in Hz.
    power_w : float
        Average power P_0 in W.
    rng : numpy.random.Generator
        Source of the randomness: phase noise and RIN come from two generators spawned from it, so each
        stays the same whether or not the other is on.
    linewidth_hz : float, default 0
        Lorentzian full width at half maximum Delta_nu in Hz; the phase increment from one sample to the
        next has variance 2 pi Delta_nu / fs. 0 keeps the phase at ``phase0_rad``.
    rin_db_per_hz : float, (array_like, array_like) or callable, optional
        One-sided RIN: a flat level in dB/Hz (white noise of variance 10^(RIN / 10) fs / 2); a pair
        ``(f_hz, rin_db_per_hz)`` interpolated in dB and held beyond its ends; or a callable
        ``f_hz -> dB/Hz``. ``None``: no RIN.
    phase0_rad : float, default 0
        Phase of the first sample.
    n_fft : int, default 4096
        Frequency resolution of a shaped RIN's filter (:func:`linkelf.core.noise.streams.gaussian_noise_new`);
        the filter's start-up is discarded, so the record is stationary from its first sample.

    Returns
    -------
    numpy.ndarray
        Complex envelope in sqrt(W), shape (n_samples,).

    See Also
    --------
    linkelf.core.noise.optical.laser.coherence_time_s, linkelf.core.noise.optical.laser.rin_variance, cw_laser_new, linkelf.core.signal.optical.reflections.reflection_pair

    Notes
    -----
    One read of a new stream: ``cw_laser_read(cw_laser_new(...), n_samples)``.

    Examples
    --------
    >>> e = cw_laser_field(4, 100e9, 1e-3, np.random.default_rng(1))        # no noise: a constant field
    >>> np.round(np.abs(e) ** 2 * 1e3, 12).tolist()
    [1.0, 1.0, 1.0, 1.0]
    >>> e = cw_laser_field(200000, 100e9, 1e-3, np.random.default_rng(1), linewidth_hz=1e6, rin_db_per_hz=-140.0)
    >>> round(float(np.mean(np.abs(e) ** 2)) * 1e3, 3), round(float(np.std(np.abs(e) ** 2 / 1e-3)) ** 2, 5)
    (1.0, 0.0005)
    """
    n = int(n_samples)
    if n < 1:
        raise ValueError("n_samples must be at least 1")
    stream = cw_laser_new(fs_hz, power_w, rng, linewidth_hz=linewidth_hz, rin_db_per_hz=rin_db_per_hz, phase0_rad=phase0_rad,
                          n_fft=n_fft)
    return cw_laser_read(stream, n)[0]
