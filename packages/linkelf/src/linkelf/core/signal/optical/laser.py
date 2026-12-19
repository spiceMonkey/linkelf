"""CW laser: a field realization with average power, Wiener phase noise and relative intensity noise.

The field of a continuous-wave laser (convention: :mod:`linkelf.core.signal.optical.field`) is

    E(t) = sqrt(P_0 (1 + n(t))) exp(j phi(t)),

- phi a Wiener process: independent Gaussian increments whose variance over a time tau is
  2 pi Delta_nu |tau|, Delta_nu the full width at half maximum of the Lorentzian line (C. H. Henry,
  "Theory of the linewidth of semiconductor lasers", IEEE J. Quantum Electron. 18(2), 1982; Agrawal,
  *Fiber-Optic Communication Systems*, 4th ed., chapter 3, "Spectral linewidth"); or, from a phase-noise profile
  (:class:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile` on the optical carrier), the integral of its
  frequency noise delta_nu(t) = phi'(t) / (2 pi): a Gaussian stream of the one-sided density S_nu(f) = f^2 S_phi(f), drawn
  at several rates so its shape far below the sample rate is kept (:func:`linkelf.core.noise.streams.multirate_noise_new`),
  summed sample by sample, phi[k] = phi[k - 1] + 2 pi delta_nu[k] / fs, as the Wiener phase sums its steps. A profile
  that is white frequency noise at every offset draws the linewidth's Wiener phase;
- n the relative intensity noise (RIN): a zero-mean Gaussian process whose one-sided PSD, in 1/Hz
  (dB/Hz as 10 log10), is the RIN spectrum, so its variance is the integral of the RIN from 0 to
  fs / 2 (Agrawal, chapter 3, "Relative intensity noise"). A flat RIN is white; a shaped one (a
  relaxation-oscillation peak: a pair, a callable or a :class:`~linkelf.core.noise.optical.laser.RinProfile`) goes through the shaping filter of :func:`linkelf.core.noise.streams.gaussian_noise_new`.

**The band of a profile's frequency noise.** The stream realizes S_nu from f_min to fs / 2, f_min = fs / 2^24 by
default (the multirate stream's lowest frequency: 101 kHz at 1.7 THz, 32 samples per UI of 53.125 GBd), and leaves out the
frequency noise below it, a slow wander of the carrier's frequency that a run of fs / f_min samples cannot tell from a fixed
frequency offset; the stream says what it left out (``frequency.f_min_hz``, ``frequency.omitted_variance`` in Hz^2). That
matters where the frequency noise rises toward low offsets (flicker frequency noise, 1/f): the phase's change over a delay tau
then grows with the band's reach, log(1 / (f_min tau)), and :func:`~linkelf.core.noise.optical.laser.phase_noise_variance_rad2`
gives it over a stated band. A run warns (:class:`~linkelf.core.noise.optical.laser.FrequencyNoiseBandWarning`) when the part
below f_min holds more than a tenth of the phase's change over the line's coherence delay, the delay over which that change
reaches 1 rad^2, and ``f_min_hz`` (a laser block's ``phase_noise_f_min_hz``) moves f_min down, to f_s / 2^48 at the lowest; it
warns too (:class:`~linkelf.core.noise.optical.laser.FrequencyNoiseTableRangeWarning`) when the profile's table, held as white
frequency noise beyond its points, ends inside the band or starts above f_min and that held part holds more than a tenth. A
linewidth (white frequency noise) has no such limit: its Wiener phase is exact at every offset.

The RIN and the phase noise are drawn independently: a semiconductor laser's are correlated through its
linewidth enhancement factor, and where dispersion, a ring or a reflection turns the phase noise into intensity noise, the cross
term a real laser's correlated noise gives is missing.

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

import warnings

import numpy as np

from linkelf.core.noise.streams import gaussian_noise_new, multirate_noise_new, noise_read, white_noise_new
from linkelf.core.noise.optical.laser import (FrequencyNoiseBandWarning, FrequencyNoiseTableRangeWarning, RinTableRangeWarning,
                                              _check_laser_profile, _check_rin, _frequency_noise_table, _rin_psd,
                                              frequency_noise_band_note, frequency_noise_table_note, rin_table_note, rin_variance)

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
    frequency: object = None       # a phase-noise profile's frequency noise in Hz (a MultirateStream), None otherwise
    rad_per_hz: float = 0.0        # 2 pi / fs: the phase step per Hz of frequency noise held over one sample


def _generator(held) -> np.random.Generator:
    kind, state = held
    g = np.random.Generator(kind())
    g.bit_generator.state = state
    return g


def cw_laser_new(fs_hz, power_w, rng, *, linewidth_hz=0.0, rin_db_per_hz=None, phase0_rad=0.0, n_fft=4096, phase_noise=None,
                 f_min_hz=None, name="a laser") -> CwLaserStream:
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
    rin_db_per_hz : float, (array_like, array_like), callable or RinProfile, optional
        One-sided RIN: a flat level in dB/Hz (white noise of variance 10^(RIN / 10) fs / 2); a pair
        ``(f_hz, rin_db_per_hz)`` interpolated in dB and held beyond its ends, its frequencies increasing; a callable
        ``f_hz -> dB/Hz``; or a :class:`~linkelf.core.noise.optical.laser.RinProfile`, interpolated in dB against log
        frequency and held beyond its ends. ``None``: no RIN. A shaped RIN is sampled at k fs / n_fft, so
        nothing below fs / n_fft is resolved (the density there is its value at 0 Hz). A string is refused, one that reads as
        a number too.
    phase0_rad : float, default 0
        Phase of the first sample.
    n_fft : int, default 4096
        Frequency resolution of a shaped RIN's filter (:func:`linkelf.core.noise.streams.gaussian_noise_new`), and of each
        band of a phase-noise profile's frequency-noise stream; the filters' start-up is discarded, so the record is
        stationary from its first sample.
    phase_noise : PhaseNoiseProfile, optional
        The phase noise as a profile on the optical carrier, in place of ``linewidth_hz``: its frequency noise
        S_nu = f^2 S_phi drawn from ``f_min_hz`` to fs / 2 and summed into the phase (module notes). A profile that is white
        frequency noise at every offset (:attr:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile.white_fm_linewidth_hz`)
        draws the linewidth's Wiener phase. Its rule beyond its points is white frequency noise (``beyond="white_fm"``).
    f_min_hz : float, optional
        The lowest frequency of a shaped profile's frequency noise the stream draws
        (:func:`~linkelf.core.noise.streams.multirate_noise_new`), fs / 2^48 to fs / ``n_fft``; default fs / 2^24. Read only
        for a profile that is not white at every offset: with none, or a white one (a Wiener phase), it is refused.
    name : str, default "a laser"
        Who the messages and the warnings name (a block passes its own name).

    Returns
    -------
    CwLaserStream

    Raises
    ------
    ValueError
        A negative power or linewidth; a linewidth and a profile both; a profile that is not a
        :class:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile`, whose rule beyond its points is not white frequency noise, or
        that carries spurs; an ``f_min_hz`` with no profile, with a white one, or out of its range; a RIN that is none of its four
        forms (a string among them), or a pair whose frequencies do not increase or whose two arrays differ in length.

    Warns
    -----
    RinTableRangeWarning
        A RIN table (a pair or a profile) held flat beyond its ends inside the band, 0 to fs / 2, where that held part, above its
        last point or below its first, holds more than a tenth of the RIN's variance: the warning says how much
        (:func:`~linkelf.core.noise.optical.laser.rin_table_note`).
    FrequencyNoiseTableRangeWarning
        A shaped profile's table held as white frequency noise beyond its points inside the band drawn, where that held part holds
        more than a tenth (:func:`~linkelf.core.noise.optical.laser.frequency_noise_table_note`).
    FrequencyNoiseBandWarning
        A shaped profile whose frequency noise below f_min holds more than a tenth of the phase's change over the line's coherence
        delay, which the stream leaves out (:func:`~linkelf.core.noise.optical.laser.frequency_noise_band_note`).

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
    _check_rin(rin_db_per_hz, name)
    frequency = None
    if phase_noise is not None:
        if lw > 0:
            raise ValueError(f"{name}: give the phase noise once, linewidth_hz (a number) or phase_noise (a profile), not both")
        profile = _check_laser_profile(phase_noise, name)
        white = profile.white_fm_linewidth_hz
        lw = 0.0 if white is None else white
    if f_min_hz is not None and (phase_noise is None or lw > 0):
        raise ValueError(f"{name}: f_min_hz is the lowest frequency of a shaped phase-noise profile's frequency noise, and "
                         + ("there is no profile" if phase_noise is None else "this profile is white frequency noise at every "
                            "offset, drawn exactly as a Wiener phase") + ", so it is not read: leave it None")
    phase_rng, rin_rng = rng.spawn(2)
    held = (type(phase_rng.bit_generator), phase_rng.bit_generator.state) if lw > 0 else None
    if phase_noise is not None and held is None:
        f, s_nu = _frequency_noise_table(profile, fs)
        frequency = multirate_noise_new(f, s_nu, fs, phase_rng, n_fft=int(n_fft), f_min_hz=f_min_hz)
        note = frequency_noise_table_note(profile, fs, f_min_hz=f_min_hz)
        if note is not None:
            warnings.warn(f"{name}: {note}", FrequencyNoiseTableRangeWarning, stacklevel=2)
        note = frequency_noise_band_note(profile, fs, f_min_hz=f_min_hz)
        if note is not None:
            warnings.warn(f"{name}: {note}", FrequencyNoiseBandWarning, stacklevel=2)
    rin = None
    if rin_db_per_hz is not None:
        if np.isscalar(rin_db_per_hz):
            rin = white_noise_new(np.sqrt(rin_variance(rin_db_per_hz, fs)), rin_rng)
        else:
            note = rin_table_note(rin_db_per_hz, fs, n_fft=int(n_fft))
            if note is not None:
                warnings.warn(f"{name}: {note}", RinTableRangeWarning, stacklevel=2)
            f = np.arange(int(n_fft) // 2 + 1) * fs / int(n_fft)
            rin = gaussian_noise_new(f, _rin_psd(rin_db_per_hz, f), fs, rin_rng, n_fft=int(n_fft))
            rin, _ = noise_read(rin, rin.fir.size - 1)                # the filter's start-up
    return CwLaserStream(p0, float(np.sqrt(2.0 * np.pi * lw / fs)), float(phase0_rad), False, held, rin, frequency,
                         2.0 * np.pi / fs)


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
    the RIN and a profile's frequency noise come from noise streams, which are the same whatever their reads. The samples join
    exactly.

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
    phase, held, frequency = np.full(n, stream.phase_rad), stream.phase_generator, stream.frequency
    if held is not None and n:
        g = _generator(held)
        steps = g.standard_normal(n - 1 if not stream.started else n) * stream.phase_step_rad
        phase = np.cumsum(np.r_[stream.phase_rad, steps])[0 if not stream.started else 1:]
        held = (held[0], g.bit_generator.state)
    elif frequency is not None and n:
        got = noise_read(frequency, n - 1 if not stream.started else n)   # Hz, one value per sample
        frequency = got.stream
        phase = np.cumsum(np.r_[stream.phase_rad, got.samples * stream.rad_per_hz])[0 if not stream.started else 1:]
    power, rin = np.full(n, stream.power_w), stream.rin
    if rin is not None:
        got = noise_read(rin, n)
        rin = got.stream
        power = stream.power_w * np.clip(1.0 + got.samples, 0.0, None)
    last = float(phase[-1]) if n else stream.phase_rad
    return np.sqrt(power) * np.exp(1j * phase), stream._replace(phase_rad=last, started=stream.started or n > 0,
                                                              phase_generator=held, rin=rin, frequency=frequency)


def cw_laser_field(n_samples, fs_hz, power_w, rng, *, linewidth_hz=0.0, rin_db_per_hz=None, phase0_rad=0.0,
                   n_fft=4096, phase_noise=None, f_min_hz=None):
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
    rin_db_per_hz : float, (array_like, array_like), callable or RinProfile, optional
        One-sided RIN, as :func:`cw_laser_new` takes it. ``None``: no RIN.
    phase0_rad : float, default 0
        Phase of the first sample.
    n_fft : int, default 4096
        Frequency resolution of a shaped RIN's filter (:func:`linkelf.core.noise.streams.gaussian_noise_new`);
        the filter's start-up is discarded, so the record is stationary from its first sample.
    phase_noise : PhaseNoiseProfile, optional
        The phase noise as a profile, in place of ``linewidth_hz``, as :func:`cw_laser_new` takes it.
    f_min_hz : float, optional
        As :func:`cw_laser_new`.

    Returns
    -------
    numpy.ndarray
        Complex envelope in sqrt(W), shape (n_samples,).

    Raises
    ------
    ValueError
        Fewer than 1 sample, or what :func:`cw_laser_new` refuses.

    Warns
    -----
    RinTableRangeWarning, FrequencyNoiseTableRangeWarning, FrequencyNoiseBandWarning
        As :func:`cw_laser_new`.

    See Also
    --------
    linkelf.core.noise.optical.laser.coherence_time_s, linkelf.core.noise.optical.laser.rin_variance, cw_laser_new, linkelf.core.signal.optical.reflections.reflection_pair

    Notes
    -----
    One read of a new stream: ``cw_laser_read(cw_laser_new(...), n_samples)``.

    Not modelled: the RIN and the phase noise are drawn independently, so where dispersion, a ring or a reflection
    turns the phase noise into intensity noise, the cross term of a real laser's correlated noise is missing.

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
                          n_fft=n_fft, phase_noise=phase_noise, f_min_hz=f_min_hz)
    return cw_laser_read(stream, n)[0]
