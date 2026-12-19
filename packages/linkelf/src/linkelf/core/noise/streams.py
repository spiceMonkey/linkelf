"""Time-domain noise and jitter: seeded streams from one-sided spectra, distributions and tones.

A noise source of the contracts (:class:`~linkelf.core.types.NoiseSource`) becomes a stream of
samples in the time domain, voltage noise at the engine's sample rate and timing jitter at one
value per UI (an offset in UI added to each sampling instant, see
:func:`linkelf.core.signal.ams.sampler.sampler_chunk`):

- coloured Gaussian noise from a one-sided PSD (:func:`gaussian_noise_new`, :func:`white_noise_new`), and, for a
  timing PSD with structure far below the single-rate shaper's first bin fs / n_fft (a clock's phase noise),
  synthesized at several rates and interpolated to one value per sample (:func:`multirate_noise_new`);
- noise at its physical origin: transmitter noise per symbol from SNR_TX (:func:`~linkelf.core.noise.devices.tx_noise_rms_v`) and a
  source carried through the paths to where it joins the signal (:func:`filtered_noise_source`), so
  that the receiver's filters and sampler shape and fold it as they do the signal;
- independent draws from a binned distribution, for bounded noise such as dual-Dirac jitter
  (:func:`iid_noise_new`);
- a sinusoid, for sinusoidal jitter or a tone (:func:`sine_noise_new`);
- a periodic sequence by absolute index, e.g. duty-cycle distortion or lane skew (:func:`pattern_noise_new`);
- bounded uncorrelated noise, uniform or driven by its own PRBS, through a normalized FIR
  (:func:`bounded_noise_new`);
- a ramp, the phase of a frequency offset (:func:`ramp_noise_new`);
- the phase of a spread-spectrum clock, the integral of its swept frequency (:func:`spread_spectrum_new`);
- any of these from a ``NoiseSource`` (:func:`noise_source_stream`), and clock jitter at UI rate
  (:func:`jitter_new`: random, dual-Dirac, duty-cycle distortion, bounded uncorrelated, periodic with
  several tones, a frequency offset, spread spectrum);
- Gaussian sources correlated through a coherence matrix (:func:`correlated_noise_new`);
- a slicer's comparator offsets as they are left after calibration, one draw per comparator for a whole run
  (:func:`slicer_offset_draw`; the comparators that use them are
  :func:`linkelf.core.signal.ams.sampler.offset_dfe_chunk`'s).

Every stream is data (a NamedTuple); :func:`noise_read` returns the next samples and the advanced
stream, so a run is reproducible from its generator and independent of how it is cut into reads:
random numbers come in numbered fixed-size blocks seeded by (key, block number), and tones are
evaluated at absolute sample indices. A tuple of streams reads as their sum.

Gaussian streams shape keyed white noise with a zero-phase FIR, |H|^2 = PSD * fs, as
:func:`linkelf.core.noise.streams.noise_stream_new` does, but draw white noise in blocks of at least 8,192
samples (that function draws blocks one FIR length long, slow for short filters).
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np
from scipy import signal

from scipy.fft import irfft, next_fast_len, rfft

from linkelf.core.noise.jitter import _check_ssc, fold_to_band, past_band
from linkelf.core.types import NoiseSource
from linkelf.warn import LinkElfWarning

__all__ = ["StreamRampWarning", "ramp_left", "shaped_streams",
           "GaussianStream", "gaussian_noise_new", "MultirateStream", "multirate_noise_new", "stream_psd",
           "white_noise_new", "filtered_noise_source",
           "CorrelatedGaussianStream", "correlated_noise_new", "IidStream", "iid_noise_new", "SineStream",
           "sine_noise_new", "PatternStream", "pattern_noise_new", "BoundedStream", "bounded_noise_new", "RampStream",
           "ramp_noise_new", "SpreadSpectrumStream", "spread_spectrum_new", "noise_source_stream", "jitter_new", "NoiseChunk",
           "noise_read", "psd_estimate", "NoiseStream", "NoiseRead", "noise_stream_new", "noise_stream_read", "noise_stream_read_ui",
           "slicer_offset_draw"]

_IID_BLOCK = 4096
_MIN_GAUSS_BLOCK = 8192


class StreamRampWarning(LinkElfWarning):
    """A time-domain run was told to count decisions while a shaped stream was still filling its filter.

    A Gaussian stream shaped by an FIR of F taps starts from an empty filter, so its first F - 1 values hold less than its variance
    (a flat spectrum's first half none at all: its FIR is one tap at the centre): a ``jitter_sources`` table's jitter, read once per
    UI, over its first 4,096 UIs at the default filter, a waveform-rate noise source's over 4,096 samples. A run's default
    ``skip_ui`` covers the longest such ramp (:func:`ramp_left`); a ``skip_ui`` given shorter than it counts decisions the ramp
    holds, and the run raises this, once, naming the block and the ramp. Raised only: ``provenance.warnings`` is as before."""


class GaussianStream(NamedTuple):
    """State of a Gaussian stream: white noise block ``j`` comes from ``default_rng((*key, j))`` and is
    shaped by ``fir`` (overlap-add), so the samples depend on the key only."""

    fir: np.ndarray
    fir_fft: np.ndarray
    nfft: int
    block: int
    key: tuple
    next_block: int
    tail: np.ndarray
    ready: np.ndarray


def _gaussian_from_fir(fir, rng):
    return _gaussian_keyed(fir, tuple(int(k) for k in rng.integers(0, 2**63, size=2)))


def _gaussian_keyed(fir, key):
    fir = np.asarray(fir, dtype=float)
    block = max(_MIN_GAUSS_BLOCK, 1 << int(np.ceil(np.log2(2 * fir.size))))
    nfft = next_fast_len(block + fir.size - 1, real=True)
    return GaussianStream(fir, rfft(fir, nfft) if fir.size > 1 else fir, nfft, block, key, 0,
                          np.zeros(fir.size - 1), np.zeros(0))


def ramp_left(stream) -> int:
    """The values a shaped Gaussian stream still gives before it is stationary: its filter's size less one, less
    what it has given already; 0 for a stream of one tap (white), for one read past its filter first (a multirate band) and for
    one that gives only zeros. A :class:`BoundedStream` shaped by more than one tap ramps the same way over its taps; any other
    stream, 0.

    Examples
    --------
    >>> f = np.linspace(0.0, 16e9, 9)
    >>> s = gaussian_noise_new(f, np.full(9, 1e-20), 32e9, np.random.default_rng(1), n_fft=64)
    >>> ramp_left(s), ramp_left(noise_read(s, 40).stream), ramp_left(noise_read(s, 100).stream)
    (64, 24, 0)
    >>> ramp_left(white_noise_new(1e-3, np.random.default_rng(1)))
    0
    >>> ramp_left(gaussian_noise_new(f, np.zeros(9), 32e9, np.random.default_rng(1), n_fft=64))
    0
    """
    if isinstance(stream, GaussianStream):
        given = int(stream.next_block) * int(stream.block) - int(np.asarray(stream.ready).size)
    elif isinstance(stream, CorrelatedGaussianStream):
        if not np.any(stream.weights):
            return 0
        given = int(stream.next_index)
    elif isinstance(stream, BoundedStream):                  # a bounded jitter shaped by its taps (buj_fir)
        return max(int(stream.weights.size) - 1 - int(stream.next_index), 0) if stream.amplitude else 0
    else:
        return 0
    if not np.any(stream.fir):                               # a stream of zeros is stationary from its start
        return 0
    return max(int(np.asarray(stream.fir).size) - 1 - given, 0)


def shaped_streams(state, path: tuple = ()):
    """Every Gaussian stream (a white one, of one tap, among them) and every bounded stream in a block's state, walked through its
    dicts, tuples and lists, with the keys (or field names, or indices) that lead to it: ``(path, stream)`` pairs, the streams
    :func:`ramp_left` reads.

    Examples
    --------
    >>> f = np.linspace(0.0, 16e9, 9)
    >>> s = gaussian_noise_new(f, np.full(9, 1e-20), 32e9, np.random.default_rng(1), n_fft=64)
    >>> [(p, ramp_left(x)) for p, x in shaped_streams({"jitter": (s,), "held": np.zeros(3)})]
    [(('jitter', 0), 64)]
    """
    if isinstance(state, (GaussianStream, CorrelatedGaussianStream, BoundedStream)):
        yield path, state
    elif isinstance(state, dict):
        for k, v in state.items():
            yield from shaped_streams(v, (*path, k))
    elif isinstance(state, tuple) and hasattr(state, "_fields"):
        for k, v in zip(state._fields, state):
            yield from shaped_streams(v, (*path, k))
    elif isinstance(state, (tuple, list)):
        for i, v in enumerate(state):
            yield from shaped_streams(v, (*path, i))


def _gaussian_read(s, n):
    while s.ready.size < n:
        white = np.random.default_rng((*s.key, s.next_block)).standard_normal(s.block)
        if s.fir.size == 1:
            shaped, tail = s.fir[0] * white, s.tail
        else:
            full = irfft(rfft(white, s.nfft) * s.fir_fft, s.nfft)[: s.block + s.fir.size - 1]
            full[: s.tail.size] += s.tail
            shaped, tail = full[: s.block], full[s.block:]
        s = s._replace(next_block=s.next_block + 1, tail=tail, ready=np.concatenate([s.ready, shaped]))
    return s._replace(ready=s.ready[n:]), s.ready[:n]


def _shaping_fir(f_hz, psd_one_sided, fs_hz, n_fft):
    f_hz, psd = np.asarray(f_hz, dtype=float), np.asarray(psd_one_sided, dtype=float)
    if n_fft < 2 or n_fft % 2:
        raise ValueError("n_fft must be an even number >= 2")
    if np.any(psd < 0):
        raise ValueError("a PSD cannot be negative")
    grid = np.arange(n_fft // 2 + 1) * fs_hz / n_fft
    s2 = np.interp(grid, f_hz, psd, left=psd[0], right=0.0) / 2
    fir = np.fft.fftshift(irfft(np.sqrt(s2 * fs_hz), n_fft))
    return np.r_[fir[0] / 2, fir[1:], fir[0] / 2]


def gaussian_noise_new(f_hz, psd_one_sided, fs_hz, rng, *, n_fft=4096):
    """Stationary Gaussian noise with a given one-sided PSD, sampled at ``fs_hz``.

    Parameters
    ----------
    f_hz : array_like
        Frequencies of the PSD in Hz, increasing.
    psd_one_sided : array_like
        One-sided PSD on ``f_hz`` (V^2/Hz for voltage, UI^2/Hz for timing), so the variance is the
        integral of the PSD from 0 to fs / 2.
    fs_hz : float
        Sample rate of the stream.
    rng : numpy.random.Generator
        Draws the stream's key once.
    n_fft : int, default 4096
        Frequency resolution of the shaping filter: the PSD is linearly interpolated onto
        k fs / n_fft, k = 0 .. n_fft / 2 (held below ``f_hz[0]``, zero above ``f_hz[-1]``); the FIR
        has n_fft + 1 taps.

    Returns
    -------
    GaussianStream
        Read with :func:`noise_read`.

    Notes
    -----
    The shaping FIR is zero-phase with |H(f_k)|^2 = S2(f_k) fs, where S2 = S1 / 2 is the two-sided
    density, made causal by a delay of n_fft / 2 samples (irrelevant for stationary noise); its
    Nyquist-lag tap is split over both ends, as in :func:`linkelf.core.noise.streams.noise_stream_new`. The
    variance of the stream is sum_k S2(f_k) fs / n_fft over all n_fft bins: the integral of S1 from
    0 to fs / 2 on the grid.

    Examples
    --------
    >>> s = gaussian_noise_new([0.0, 1e12], [1e-24, 1e-24], 2e12, np.random.default_rng(1), n_fft=64)
    >>> s, x = noise_read(s, 200000)
    >>> round(float(np.std(x)) / 1e-6, 2)                  # sqrt(1e-24 V^2/Hz * 1e12 Hz) = 1 uV rms
    1.0
    """
    return _gaussian_from_fir(_shaping_fir(f_hz, psd_one_sided, fs_hz, n_fft), rng)


# ------------------------------------------------------------------ multirate

_MR_DECIMATION = 32           # default rate ratio between two bands
_MR_RUN_UI = 2**24            # the default lowest frequency is fs / 2^24: a run of up to 2^24 samples
_MR_TAPER_BINS = 16           # the slowest band has at least this many bins below f_min / 2
_MR_STOPBAND_DB = 200.0       # the interpolator's stopband attenuation
_MR_FRAME = 256               # samples of the slower rate per interpolation frame
_MR_LOWEST = 2.0**-48         # f_min_hz / fs_hz at least this (ten bands at D = 32)
_MR_MAX_FOLD = 1024           # a table may extend to this many times fs (folded)


class MultirateStream(NamedTuple):
    """A Gaussian stream synthesized at several rates and summed at the fastest (:func:`multirate_noise_new`).

    ``bands[k]`` is a :class:`GaussianStream` at ``fs_hz / decimation**k`` holding the share of the spectrum that rate
    resolves. Each slower rate is interpolated to the next faster one by the polyphase FIR ``phases`` (taps per phase x
    ``decimation``, rows oldest input first); ``histories[k]`` holds the last taps - 1 samples of rate k + 1 and
    ``pending[k]`` the samples interpolated to rate k and not yet used. The report: ``f_min_hz``, the lowest
    frequency synthesized; ``variance``, the stream's variance; ``omitted_variance``, the source's variance below
    ``f_min_hz`` that the stream leaves out (unit^2 of the source)."""

    bands: tuple
    phases: np.ndarray
    histories: tuple
    pending: tuple
    fs_hz: float
    decimation: int
    f_min_hz: float
    variance: float
    omitted_variance: float


def _smooth_step(t):
    """0 at and below 0, 1 at and above 1, and a step between whose every derivative is 0 at both ends."""
    t = np.clip(np.asarray(t, dtype=float), 0.0, 1.0)
    with np.errstate(divide="ignore"):
        a, b = np.exp(-1.0 / t), np.exp(-1.0 / (1.0 - t))
    return a / (a + b)


def _rising(f_hz, lo_hz, hi_hz):
    """A power share rising from 0 at ``lo_hz`` to 1 at ``hi_hz``, smooth in log f; its square root and that of its
    complement are smooth too, so a band shaped by either has a short impulse response."""
    with np.errstate(divide="ignore"):
        t = np.log(np.asarray(f_hz, dtype=float) / lo_hz) / np.log(hi_hz / lo_hz)
    return np.sin(np.pi / 2 * _smooth_step(t)) ** 2


def _table_psd(f, f_hz, psd):
    return np.interp(f, f_hz, psd, left=psd[0], right=0.0)


def _folded_psd(f, f_hz, psd, fs_hz):
    """The table's one-sided PSD at ``f`` (0 .. fs / 2), with the part above fs / 2 folded back as sampling folds it:
    S(f) + sum over m >= 1 of S(m fs - f) + S(m fs + f)."""
    s = _table_psd(f, f_hz, psd)
    m = 1
    while (m - 0.5) * fs_hz < f_hz[-1]:
        s = s + _table_psd(m * fs_hz - f, f_hz, psd) + _table_psd(m * fs_hz + f, f_hz, psd)
        m += 1
    return s


def _interpolator(decimation):
    """Polyphase interpolation by ``decimation``: a Kaiser-window lowpass (Kaiser 1974) cut off at half the slower
    rate, gain ``decimation``, flat over the slower rate's band (0 .. 1/4 of its rate) and 200 dB down from 3/4 of it,
    where the first image of that band starts; as (taps per phase, decimation), rows oldest input first."""
    d = int(decimation)
    n, beta = signal.kaiserord(_MR_STOPBAND_DB, 1.0 / d)          # transition 1/4 .. 3/4 of the slower rate
    taps = -(-n // d)
    h = signal.firwin(taps * d, 1.0 / d, window=("kaiser", beta)) * d
    return h.reshape(taps, d)[::-1].copy()


def multirate_noise_new(f_hz, psd_one_sided, fs_hz, rng, *, n_fft=4096, f_min_hz=None, decimation=None):
    """Stationary Gaussian noise with a one-sided PSD that has structure far below fs / n_fft, at one value per sample.

    A timing source sampled once per UI with :func:`gaussian_noise_new` cannot show anything below its first bin,
    fs / n_fft (26 MHz at 106.25 GBd with n_fft = 4096), where a clock's phase noise has most of its shape. This
    stream synthesizes the slow part at decimated rates and interpolates it to fs, so the sequence's PSD follows the
    source's from ``f_min_hz`` up to fs / 2.

    Parameters
    ----------
    f_hz : array_like
        Frequencies of the PSD in Hz, strictly increasing, from 0 or above. A table from a phase-noise profile is
        log-spaced; any table works (a measured trace, a PLL's peaking).
    psd_one_sided : array_like
        One-sided PSD on ``f_hz`` (UI^2/Hz for timing), >= 0. Between points it is linearly interpolated (as in
        :func:`gaussian_noise_new`), held at its first value below ``f_hz[0]`` and zero above ``f_hz[-1]``; a table
        that goes beyond fs / 2 is folded back (a sampled phase keeps the variance of the whole spectrum).
    fs_hz : float
        Sample rate: f_baud for jitter at one value per UI.
    rng : numpy.random.Generator
        Draws the stream's key once, as :func:`gaussian_noise_new` does, so the streams drawn after it from the same
        generator are those they would be after a single-rate stream; each band's key is derived from it.
    n_fft : int, default 4096
        Bins of every band's shaping FIR (as :func:`gaussian_noise_new`); at least 128 x ``decimation``, so at
        least 256.
    f_min_hz : float, optional
        The lowest frequency synthesized; default fs / 2^24 (3.2 kHz at 53.125 GBd). A run of N samples cannot show
        offsets much below fs / N: over the run they are a near-constant offset, not jitter. Above ``f_min_hz`` the PSD
        is the source's; below, it falls smoothly to zero at ``f_min_hz / 2``, and the source's variance it leaves
        out is reported as ``omitted_variance``. At most fs / n_fft (the single-rate shaper's first bin) and at
        least fs 2^-48.
    decimation : int, optional
        Rate ratio between two bands; default n_fft / 128 up to 32 (32 for n_fft = 4096).

    Returns
    -------
    MultirateStream
        Read with :func:`noise_read`; reads of any sizes give the same samples. ``f_min_hz``, ``variance`` and
        ``omitted_variance`` report what it synthesizes.

    Raises
    ------
    ValueError
        Frequencies not strictly increasing or below 0, a negative or non-finite PSD, ``f_min_hz`` above fs / n_fft
        or below fs 2^-48, ``n_fft`` odd or below 128 x ``decimation``, ``decimation`` below 2, a table beyond
        1024 fs.

    Notes
    -----
    Bands. Band k runs at r_k = fs / D^k (D = ``decimation``), k = 0 .. K, with K the first rate whose bin
    r_K / n_fft is at most f_min / 32. Band k shapes keyed white noise with the zero-phase FIR of
    :func:`gaussian_noise_new` (|H|^2 = S2 r_k on k r_k / n_fft), applied to the source's PSD times power shares: the
    share of band k rises from 0 at r_(k+1) / 16 to 1 at r_(k+1) / 4 (two octaves, smooth in log f, with every
    derivative zero at its ends), band k + 1 takes the complement, and every band takes a smooth one-octave taper
    from f_min / 2 to f_min. The shares sum to 1 at every frequency, so the bands, independent, add up to the
    source's PSD. Band 0 is the single-rate shaper of :func:`gaussian_noise_new` on the source above r_1 / 4 = fs /
    (4 D); each band is started in its stationary state (its FIR and interpolator filled from earlier noise), so
    the stream is stationary from its first sample.

    Interpolation. Band k + 1, whose content ends at r_(k+1) / 4, is upsampled by D (zero insertion) and filtered by a
    Kaiser-window lowpass of gain D (Kaiser 1974; polyphase form, Crochiere and Rabiner 1983): the PSD it adds at rate
    r_k is |G(f)|^2 / D^2 times band k + 1's, which is band k + 1's in the passband (flat to 1e-10) and 200 dB down on
    its images (around m r_(k+1)), enough for a 1/f^3 slope with no floor over seven decades. With the defaults
    (D = 32, n_fft = 4096) the PSD the filters realize (:func:`stream_psd` gives it exactly) is the source's within
    0.2 % from f_min to fs / 2, images included, on 1/f^3 + 1/f^2 + floor, 1/f^2, flat and PLL profiles tabulated at
    100 points per decade, and within 0.25 % on a pure 1/f^3 with no floor; a sparser table's corners between points
    are rounded by the bands' FIRs (0.6 % at 40 points per decade).

    Variance. ``variance`` is the sum of the bands' FIR energies (unit white input): the integral of the source's
    PSD times the taper, on each band's grid (each band's sum (r_k / n_fft) sum S2(f_j), the identity of FFT
    synthesis with the lowest bin as the effective cut-off). ``omitted_variance`` is the integral of the source's PSD
    times (1 - taper) from 0 to f_min, left out rather than held: it is an offset a run of fs / f_min samples cannot
    tell from a fixed sampling phase, and as a random constant per run it would only scatter the results of short
    runs. It is reported so that a budget can show it.

    Why filters and not recursions. A random walk reproduces h2 / f^2 exactly, an AR(1) recursion an
    Ornstein-Uhlenbeck process, and Kasdin's fractional filter (Kasdin 1995) any power law; but a clock's profile is
    a table (a PLL's peaking, a measured trace with its bumps), which none of them takes. The bands' FIRs take any
    table; the recursions are the references the tests check the stream against.

    Cost and state. One band at fs (the single-rate shaper's FFT overlap-add) plus the first interpolator (27
    multiply-adds per sample); the slower bands cost 1/D of that each: 1.1 to 1.25 times the single-rate shaper's time
    per UI, about 20 ns per UI (a 10^6-UI run in reads of 4096 and 10^5 UI). The state is
    one :class:`GaussianStream` per band (about 0.36 MB each with n_fft = 4096, its buffers included; five bands,
    1.8 MB, for the default f_min) and the interpolators' histories; creating it takes about 3 ms.

    References: N. J. Kasdin, "Discrete simulation of colored noise and stochastic processes and 1/f^alpha power law
    noise generation", Proc. IEEE 83(5), 1995; J. F. Kaiser, "Nonrecursive digital filter design using the I0-sinh
    window function", Proc. IEEE ISCAS, 1974; R. E. Crochiere and L. R. Rabiner, Multirate Digital Signal
    Processing, 1983.

    Examples
    --------
    A random-walk phase, h2 / f^2 from 1 kHz up (flat below), at 53.125 GBd, far below the single-rate shaper's
    13 MHz bin; the variance synthesized above 10 kHz and the variance left out below it add up to the PSD's integral:

    >>> fs = 53.125e9
    >>> f = np.r_[0.0, np.geomspace(1e3, fs / 2, 200)]
    >>> psd = 1e-14 / np.maximum(f, 1e3) ** 2
    >>> s = multirate_noise_new(f, psd, fs, np.random.default_rng(1), f_min_hz=1e4)
    >>> len(s.bands), s.f_min_hz
    (5, 10000.0)
    >>> round((s.variance + s.omitted_variance) / float(np.trapezoid(psd, f)), 4)
    1.0
    >>> s, x = noise_read(s, 4096)
    >>> x.shape
    (4096,)
    """
    f_hz, psd = np.asarray(f_hz, dtype=float), np.asarray(psd_one_sided, dtype=float)
    fs_hz, n_fft = float(fs_hz), int(n_fft)
    d = min(_MR_DECIMATION, n_fft // 128) if decimation is None else int(decimation)
    if f_hz.ndim != 1 or f_hz.shape != psd.shape or f_hz.size < 1:
        raise ValueError("f_hz and psd_one_sided must be 1-D arrays of the same length")
    if not (np.all(np.isfinite(f_hz)) and f_hz[0] >= 0 and np.all(np.diff(f_hz) > 0)):
        raise ValueError("frequencies must be finite, from 0 or above, and strictly increasing")
    if not np.all(np.isfinite(psd)) or np.any(psd < 0):
        raise ValueError("a PSD must be finite and cannot be negative")
    if not fs_hz > 0:
        raise ValueError("fs_hz must be positive")
    if decimation is not None and d < 2:
        raise ValueError("decimation must be an integer >= 2")
    if n_fft % 2 or n_fft < 128 * max(d, 2):
        raise ValueError(f"n_fft = {n_fft} must be even and at least 128 x decimation ({128 * max(d, 2)})")
    f_min = fs_hz / _MR_RUN_UI if f_min_hz is None else float(f_min_hz)
    if not f_min <= fs_hz / n_fft:
        raise ValueError(f"f_min_hz = {f_min:g} Hz is above fs / n_fft = {fs_hz / n_fft:g} Hz, the single-rate shaper's "
                         "first bin: use gaussian_noise_new")
    if not f_min >= fs_hz * _MR_LOWEST:
        raise ValueError(f"f_min_hz must be at least fs x 2^-48 = {fs_hz * _MR_LOWEST:g} Hz")
    if f_hz[-1] > _MR_MAX_FOLD * fs_hz:
        raise ValueError(f"the table extends beyond {_MR_MAX_FOLD} x fs")
    rates = [fs_hz]
    while rates[-1] / n_fft > f_min / (2 * _MR_TAPER_BINS):
        rates.append(rates[-1] / d)
    key = tuple(int(k) for k in rng.integers(0, 2**63, size=2))
    bands, variance = [], 0.0
    for k, r in enumerate(rates):
        grid = np.arange(n_fft // 2 + 1) * r / n_fft
        share = _rising(grid, f_min / 2, f_min)
        if k + 1 < len(rates):
            share = share * _rising(grid, rates[k + 1] / 16, rates[k + 1] / 4)
        if k > 0:
            share = share * (1.0 - _rising(grid, r / 16, r / 4))
        fir = _shaping_fir(grid, _folded_psd(grid, f_hz, psd, fs_hz) * share, r, n_fft)
        variance += float(np.sum(fir**2))
        band, _ = _gaussian_read(_gaussian_keyed(fir, (*key, k + 1)), fir.size - 1)    # filled: stationary from now
        bands.append(band)
    phases = _interpolator(d)
    n_hist = len(rates) - 1
    bands, hists, pend = list(bands), [np.zeros(0)] * n_hist, [np.zeros(0)] * n_hist
    for k in range(n_hist - 1, -1, -1):                                            # each interpolator filled
        hists[k] = _multirate_level(bands, hists, pend, phases, k + 1, phases.shape[0] - 1)
    lo = np.union1d(np.linspace(0.0, f_min, 4097), f_hz[f_hz < f_min])
    omitted = float(np.trapezoid(_folded_psd(lo, f_hz, psd, fs_hz) * (1.0 - _rising(lo, f_min / 2, f_min)), lo))
    return MultirateStream(tuple(bands), phases, tuple(hists), tuple(pend), fs_hz, d, f_min, variance, omitted)


def _multirate_level(bands, hists, pend, phases, k, n):
    """The next ``n`` samples at band k's rate: band k plus the interpolated slower bands (lists updated in place).
    The interpolator works in frames of a fixed size, so its arithmetic is the same however the reads are cut."""
    bands[k], x = _gaussian_read(bands[k], n)
    if k == len(bands) - 1:
        return x
    taps, d = phases.shape
    p = pend[k]
    if p.size < n:
        frames = -(-(n - p.size) // (_MR_FRAME * d))
        full = np.concatenate([hists[k], _multirate_level(bands, hists, pend, phases, k + 1, frames * _MR_FRAME)])
        parts = [p]
        for j in range(frames):
            w = np.lib.stride_tricks.sliding_window_view(full[j * _MR_FRAME: (j + 1) * _MR_FRAME + taps - 1], taps)
            parts.append((np.ascontiguousarray(w) @ phases).ravel())
        hists[k] = full[full.size - (taps - 1):].copy()
        p = np.concatenate(parts)
    pend[k] = p[n:].copy()
    return x + p[:n]


def _multirate_read(s, n):
    bands, hists, pend = list(s.bands), list(s.histories), list(s.pending)
    x = _multirate_level(bands, hists, pend, s.phases, 0, n)
    return s._replace(bands=tuple(bands), histories=tuple(hists), pending=tuple(pend)), x


def stream_psd(stream, f_hz, fs_hz=None):
    """The one-sided PSD a Gaussian or multirate stream realizes, exactly, from its filters.

    Parameters
    ----------
    stream : GaussianStream or MultirateStream
    f_hz : array_like
        Frequencies, 0 .. fs / 2.
    fs_hz : float, optional
        The stream's sample rate: needed for a :class:`GaussianStream` (it does not hold it); a
        :class:`MultirateStream` holds its own.

    Returns
    -------
    numpy.ndarray
        The density at ``f_hz`` (unit^2/Hz): 2 |H(f)|^2 / fs for a shaping FIR H on unit white noise, and for a
        multirate stream the bands' densities summed, each slower one times |G(f)|^2 / D^2 of the interpolators it
        crosses (evaluated at f itself, so their images are included).

    Examples
    --------
    >>> s = gaussian_noise_new([0.0, 1.0], [2.0, 2.0], 2.0, np.random.default_rng(0), n_fft=8)
    >>> stream_psd(s, [0.1, 0.5], 2.0).round(12).tolist()
    [2.0, 2.0]
    """
    f = np.asarray(f_hz, dtype=float)

    def dens(fir, rate):
        return 2 * np.abs(signal.freqz(fir, worN=f, fs=rate)[1]) ** 2 / rate

    if isinstance(stream, GaussianStream):
        if fs_hz is None:
            raise ValueError("a GaussianStream needs fs_hz")
        return dens(stream.fir, float(fs_hz))
    if not isinstance(stream, MultirateStream):
        raise TypeError(f"not a Gaussian or multirate stream: {type(stream).__name__}")
    if fs_hz is not None and float(fs_hz) != stream.fs_hz:
        raise ValueError(f"the stream runs at {stream.fs_hz} Hz, not {fs_hz} Hz")
    d = stream.decimation
    proto = stream.phases[::-1].ravel()
    rates = [stream.fs_hz / d**k for k in range(len(stream.bands))]
    acc = dens(stream.bands[-1].fir, rates[-1])
    for k in range(len(rates) - 2, -1, -1):
        acc = dens(stream.bands[k].fir, rates[k]) + np.abs(signal.freqz(proto, worN=f, fs=rates[k])[1]) ** 2 / d**2 * acc
    return acc


class CorrelatedGaussianStream(NamedTuple):
    """One of several Gaussian streams correlated through a coherence matrix: its white input is
    ``sum_j weights[j] w_j`` with w_j the shared white sequences (sample n of w_j comes from
    ``default_rng((*keys[j], n // 8192))``, by absolute index), shaped by ``fir`` (overlap-add)."""

    fir: np.ndarray
    keys: tuple
    weights: np.ndarray
    next_index: int
    tail: np.ndarray


_WHITE_BLOCK = 8192


def _white_at(key, start, n):
    out = np.empty(n)
    stop = start + n
    for b in range(start // _WHITE_BLOCK, (stop - 1) // _WHITE_BLOCK + 1 if n else start // _WHITE_BLOCK):
        w = np.random.default_rng((*key, b)).standard_normal(_WHITE_BLOCK)
        a, z = max(start, b * _WHITE_BLOCK), min(stop, (b + 1) * _WHITE_BLOCK)
        out[a - start: z - start] = w[a - b * _WHITE_BLOCK: z - b * _WHITE_BLOCK]
    return out


def correlated_noise_new(spectra, coherence, fs_hz, rng, *, n_fft=4096):
    """Gaussian streams with given one-sided PSDs and a frequency-flat coherence matrix.

    Parameters
    ----------
    spectra : sequence of (f_hz, psd)
        One-sided PSD of each stream (as :func:`gaussian_noise_new`).
    coherence : array_like
        Symmetric positive semidefinite, unit diagonal, one row per stream: the correlation of the
        streams' white inputs. Identity gives independent streams.
    fs_hz : float
    rng : numpy.random.Generator
        Draws the shared white sequences' keys once.
    n_fft : int, default 4096

    Returns
    -------
    tuple of CorrelatedGaussianStream
        Read each with :func:`noise_read`; reads of any sizes give the same sequences.

    Notes
    -----
    The white inputs are x = L w with L L^T = coherence (L = V sqrt(Lambda) from the eigen
    decomposition, so a singular matrix works) and w independent; each x_i is then shaped by its own
    zero-phase FIR. Two streams with the same PSD keep the declared correlation; with different
    shapes the correlation of the outputs is the coherence weighted by the overlap of the shapes.

    Examples
    --------
    >>> s = correlated_noise_new([([0.0, 1.0], [1.0, 1.0])] * 2, [[1.0, 0.8], [0.8, 1.0]], 2.0,
    ...                          np.random.default_rng(1), n_fft=4)
    >>> (a, x), (b, y) = noise_read(s[0], 100000), noise_read(s[1], 100000)
    >>> round(float(np.corrcoef(x, y)[0, 1]), 2), round(float(np.std(x)), 2)
    (0.8, 1.0)
    """
    c = np.asarray(coherence, dtype=float)
    n = len(spectra)
    if c.shape != (n, n):
        raise ValueError(f"coherence must be {n} x {n}")
    lam, v = np.linalg.eigh(c)
    if lam.min() < -1e-12:
        raise ValueError("coherence must be positive semidefinite")
    L = v * np.sqrt(np.clip(lam, 0.0, None))
    keys = tuple(tuple(int(k) for k in rng.integers(0, 2**63, size=2)) for _ in range(n))
    out = []
    for i, (f, psd) in enumerate(spectra):
        fir = _shaping_fir(f, psd, fs_hz, n_fft)
        out.append(CorrelatedGaussianStream(fir, keys, L[i].copy(), 0, np.zeros(fir.size - 1)))
    return tuple(out)


def _correlated_read(s, n):
    x = np.zeros(n)
    for k, w in zip(s.keys, s.weights):
        if w != 0:
            x += w * _white_at(k, s.next_index, n)
    full = signal.oaconvolve(x, s.fir) if s.fir.size > 1 else s.fir[0] * x
    full = np.r_[full, np.zeros(max(0, n + s.fir.size - 1 - full.size))]
    full[: s.tail.size] += s.tail
    return s._replace(next_index=s.next_index + n, tail=full[n: n + s.fir.size - 1].copy()), full[:n]


def white_noise_new(sigma, rng):
    """White Gaussian noise of standard deviation ``sigma`` (any unit), one draw per sample.

    Parameters
    ----------
    sigma : float
        Standard deviation.
    rng : numpy.random.Generator

    Returns
    -------
    GaussianStream

    Examples
    --------
    >>> s, x = noise_read(white_noise_new(0.5, np.random.default_rng(3)), 100000)
    >>> round(float(np.std(x)), 2)
    0.5
    """
    return _gaussian_from_fir([float(sigma)], rng)


def filtered_noise_source(source_id, f_hz, psd_one_sided, *responses):
    """A voltage noise source given at its physical origin, carried to where it joins the signal.

    The one-sided density ``psd_one_sided`` (V^2/Hz) is multiplied by |H|^2 of every response in
    ``responses`` (the paths between the origin and the join point). A receiver's input noise eta_0
    joins before the CTLE as ``filtered_noise_source("rx", f, eta0 * ones, H_r)``: the CTLE then filters
    it like the signal, and sampling folds it to the UI rate, which gives S_rn (178A-19) and
    sigma_N (93A-35) without either being formed here.

    Parameters
    ----------
    source_id : str
    f_hz : array_like
        Frequencies, increasing, 0 to at least the band of interest (zero above the last).
    psd_one_sided : array_like
        Density at the origin on ``f_hz`` (or a scalar: flat).
    *responses : array_like
        Complex or magnitude responses on ``f_hz``.

    Returns
    -------
    NoiseSource

    Examples
    --------
    >>> s = filtered_noise_source("rx", [0.0, 1e9], 2e-18, [1.0, 0.5])
    >>> s.spectrum.psd.tolist()
    [2e-18, 5e-19]
    """
    f_hz = np.asarray(f_hz, dtype=float)
    psd = np.broadcast_to(np.asarray(psd_one_sided, dtype=float), f_hz.shape).copy()
    for h in responses:
        psd = psd * np.abs(np.asarray(h)) ** 2
    return NoiseSource.voltage(source_id, f_hz=f_hz, psd_v2_per_hz=psd)


class IidStream(NamedTuple):
    """Independent draws from a binned distribution: values ``x`` with cumulative probability ``cdf``."""

    x: np.ndarray
    cdf: np.ndarray
    key: tuple
    next_index: int


def iid_noise_new(x, p, rng):
    """Independent, identically distributed draws from a discrete distribution.

    Parameters
    ----------
    x : array_like
        Values (bin centres), e.g. ``[-a_dd, a_dd]`` for dual-Dirac jitter.
    p : array_like
        Probabilities of ``x`` (normalized here).
    rng : numpy.random.Generator
        Draws the stream's key once.

    Returns
    -------
    IidStream

    Examples
    --------
    >>> s, x = noise_read(iid_noise_new([-0.02, 0.02], [0.5, 0.5], np.random.default_rng(0)), 6)
    >>> sorted(set(x.tolist()))
    [-0.02, 0.02]
    """
    p = np.asarray(p, dtype=float)
    if np.any(p < 0) or not p.sum() > 0:
        raise ValueError("probabilities must be non-negative with a positive sum")
    cdf = np.cumsum(p) / p.sum()
    key = tuple(int(k) for k in rng.integers(0, 2**63, size=2))
    return IidStream(np.asarray(x, dtype=float), cdf, key, 0)


class SineStream(NamedTuple):
    """A tone ``amplitude * sin(2 pi cycles_per_sample * n + phase_rad)`` at absolute sample ``n``."""

    amplitude: float
    cycles_per_sample: float
    phase_rad: float
    next_index: int


def sine_noise_new(amplitude, f_hz, fs_hz, phase_rad=0.0):
    """A sinusoid (sinusoidal jitter, a tone), evaluated at absolute sample indices.

    Parameters
    ----------
    amplitude : float
        Peak value (UI for jitter, V for a voltage tone).
    f_hz : float
        Frequency in Hz.
    fs_hz : float
        Sample rate of the stream (f_baud for jitter at one value per UI).
    phase_rad : float, default 0

    Returns
    -------
    SineStream

    Examples
    --------
    >>> s, x = noise_read(sine_noise_new(1.0, 1.0, 4.0), 5)
    >>> x.round(12).tolist()
    [0.0, 1.0, 0.0, -1.0, -0.0]
    """
    return SineStream(float(amplitude), float(f_hz) / float(fs_hz), float(phase_rad), 0)


class PatternStream(NamedTuple):
    """A periodic sequence: sample ``n`` (absolute index) is ``values[n % len(values)]``."""

    values: np.ndarray
    next_index: int


def pattern_noise_new(values):
    """A periodic sequence evaluated at absolute sample indices, e.g. duty-cycle distortion.

    Parameters
    ----------
    values : array_like
        One period; sample ``n`` of the stream is ``values[n % len(values)]``. Duty-cycle distortion
        of a clock at one value per UI is ``[+dcd / 2, -dcd / 2]``: even UIs late, odd UIs early.

    Returns
    -------
    PatternStream

    Examples
    --------
    >>> s, x = noise_read(pattern_noise_new([0.01, -0.01]), 5)
    >>> x.tolist()
    [0.01, -0.01, 0.01, -0.01, 0.01]
    """
    v = np.atleast_1d(np.asarray(values, dtype=float)).ravel()
    if v.size == 0:
        raise ValueError("a pattern needs at least one value")
    return PatternStream(v, 0)


class BoundedStream(NamedTuple):
    """Bounded noise ``amplitude * sum_i weights[i] s[n - i]``, ``sum |weights| = 1``, from a source
    ``s`` in [-1, 1]: independent uniform draws (block ``j`` from ``default_rng((*key, j))``) or the
    +-1 symbols of a PRBS (``prbs``, a :class:`~linkelf.core.signal.sources.stimulus.SymbolStream`)."""

    amplitude: float
    kind: str
    key: tuple
    prbs: object
    weights: np.ndarray
    history: np.ndarray
    next_index: int


def bounded_noise_new(amplitude, rng, *, kind="uniform", prbs_order=7, fir=(1.0,)):
    """Bounded uncorrelated noise (BUJ for jitter): a source in [-1, 1] through a normalized FIR.

    Parameters
    ----------
    amplitude : float
        Bound: every value lies in [-amplitude, amplitude] (reached when the FIR's taps all line up
        with the source's extremes).
    rng : numpy.random.Generator
        Draws the stream's key (``"uniform"``) or the PRBS start state (``"prbs"``) once.
    kind : {"uniform", "prbs"}, default "uniform"
        ``"uniform"``: independent draws, uniform in [-1, 1]. ``"prbs"``: the +-1 bits of a PRBS of
        ``prbs_order`` (:data:`~linkelf.core.signal.sources.stimulus.PRBS_TAPS`) from a random non-zero start
        state: uncorrelated with the data but periodic (lines at multiples of fs / (2^order - 1)).
    prbs_order : int, default 7
    fir : array_like, default (1.0,)
        Shaping taps, normalized here to ``sum |fir| = 1`` so the bound stays ``amplitude``; a longer
        FIR makes the spectrum |FIR|^2 and the distribution many-valued (crosstalk-like).

    Returns
    -------
    BoundedStream

    Notes
    -----
    For a source without correlation the variance is amplitude^2 E[s^2] sum w_i^2 (w the normalized
    taps): uniform draws through one tap give amplitude^2 / 3; a PRBS through one tap is +-amplitude
    (each period has one more 1 than 0s).

    Examples
    --------
    >>> s, x = noise_read(bounded_noise_new(0.05, np.random.default_rng(0)), 100000)
    >>> bool(np.max(np.abs(x)) <= 0.05), round(float(np.std(x) / (0.05 / np.sqrt(3))), 2)
    (True, 1.0)
    >>> s, x = noise_read(bounded_noise_new(0.05, np.random.default_rng(0), kind="prbs", fir=[1, 1]), 8)
    >>> x.round(12).tolist()                       # the FIR starts from rest
    [-0.025, -0.05, -0.05, -0.05, 0.0, 0.05, 0.05, 0.0]
    """
    from linkelf.core.signal.sources.stimulus import prbs_symbols_new

    w = np.atleast_1d(np.asarray(fir, dtype=float)).ravel()
    if not np.sum(np.abs(w)) > 0:
        raise ValueError("fir needs a non-zero tap")
    if not amplitude >= 0:
        raise ValueError("amplitude must be >= 0")
    w = w / np.sum(np.abs(w))
    if kind == "uniform":
        key, prbs = tuple(int(k) for k in rng.integers(0, 2**63, size=2)), None
    elif kind == "prbs":
        seed = rng.integers(0, 2, int(prbs_order))
        if not seed.any():
            seed[0] = 1
        key, prbs = (), prbs_symbols_new(int(prbs_order), 2, seed)
    else:
        raise ValueError('kind must be "uniform" or "prbs"')
    return BoundedStream(float(amplitude), kind, key, prbs, w, np.zeros(w.size - 1), 0)


def _bounded_read(s, n):
    from linkelf.core.signal.sources.stimulus import prbs_symbols_read

    if s.kind == "uniform":
        src = np.empty(n)
        first, stop = s.next_index, s.next_index + n
        for block in range(first // _IID_BLOCK, (stop - 1) // _IID_BLOCK + 1 if n else first // _IID_BLOCK):
            u = np.random.default_rng((*s.key, block)).random(_IID_BLOCK)
            a, b = max(first, block * _IID_BLOCK), min(stop, (block + 1) * _IID_BLOCK)
            src[a - first: b - first] = 2 * u[a - block * _IID_BLOCK: b - block * _IID_BLOCK] - 1
        prbs = s.prbs
    else:
        prbs, bits = prbs_symbols_read(s.prbs, n)
        src = 2.0 * bits - 1
    if s.weights.size == 1:
        return s._replace(prbs=prbs, next_index=s.next_index + n), s.amplitude * s.weights[0] * src
    full = np.r_[s.history, src]
    x = np.convolve(full, s.weights, mode="valid")
    return (s._replace(prbs=prbs, history=full[full.size - (s.weights.size - 1):], next_index=s.next_index + n),
            s.amplitude * x)


class RampStream(NamedTuple):
    """A ramp ``slope * n`` at absolute sample ``n``: the phase of a frequency offset."""

    slope: float
    next_index: int


def ramp_noise_new(slope):
    """A ramp, ``slope * n`` at absolute sample index ``n`` (unbounded).

    Parameters
    ----------
    slope : float
        Increase per sample. A clock whose frequency is ``ppm`` parts per million low has, against
        the nominal clock, a phase of ``ppm * 1e-6`` UI more per UI.

    Returns
    -------
    RampStream

    Examples
    --------
    >>> noise_read(ramp_noise_new(1e-4), 4).samples.round(12).tolist()
    [0.0, 0.0001, 0.0002, 0.0003]
    """
    return RampStream(float(slope), 0)


class SpreadSpectrumStream(NamedTuple):
    """The phase of a spread-spectrum clock at absolute sample ``n`` (:func:`spread_spectrum_new`): ``deviation`` the
    frequency's extreme deviation (fractional, signed as the frequency), ``cycles_per_sample`` the modulation rate over
    the sample rate, ``phase_cycles`` the profile's place at sample 0."""

    deviation: float
    cycles_per_sample: float
    spread: str
    shape: str
    phase_cycles: float
    next_index: int


def _triangle_integral(v):
    """W(v), the integral from 0 to v of the unit triangle (1 - 4 v on [0, 1/2], 4 v - 3 on [1/2, 1)), v in [0, 1):
    periodic, zero mean over a period, between -1/8 and 1/8."""
    return np.where(v <= 0.5, v - 2.0 * v * v, 2.0 * v * v - 3.0 * v + 1.0)


#: each profile's W, the integral of its unit shape over one period (zero mean), by name
_SSC_INTEGRALS = {"triangular": _triangle_integral}


def spread_spectrum_new(deviation_ppm, rate_hz, fs_hz, *, spread="down", shape="triangular", phase_cycles=0.0):
    """The phase of a spread-spectrum clock against the nominal grid, evaluated at absolute sample indices.

    Parameters
    ----------
    deviation_ppm, rate_hz, spread, shape, phase_cycles
        The profile, as :class:`linkelf.core.noise.jitter.SpreadSpectrum` (illustrative values: IEEE 802.3 uses no spread
        spectrum): the frequency's extreme deviation, ppm, signed as the frequency (a down-spread negative, a
        centre-spread its +- size, positive), the modulation rate, the spread, the profile's shape and its place at
        sample 0 in cycles (0: the top of the sweep).
    fs_hz : float
        Sample rate of the stream (f_baud for jitter at one value per UI).

    Returns
    -------
    SpreadSpectrumStream
        Read with :func:`noise_read`: the phase in UI, positive later (a slow clock samples later and later), 0 at sample 0.

    Raises
    ------
    ValueError
        The refusals of :class:`~linkelf.core.noise.jitter.SpreadSpectrum` (an unknown spread or shape, a rate that is not
        positive, a deviation whose sign disagrees with the spread or of 1e6 ppm or more), and a modulation rate at or above
        half the sample rate.

    Notes
    -----
    The phase is the integral of the frequency, exact at each sample: with c = ``rate_hz`` / ``fs_hz``, u_n = u_0 + n c
    and W the integral of the unit triangle (zero mean, W(v) = v - 2 v^2 on [0, 1/2] and 2 v^2 - 3 v + 1 on [1/2, 1)),

    - centre-spread: tau_n = -(d / c) (W(u_n) - W(u_0));
    - down-spread: tau_n = -(d / 2) n + (d / (2 c)) (W(u_n) - W(u_0)),

    d the deviation as a fraction, the integral taken over the nominal time (the clock's own time differs from it by d, a
    second-order change). Its first difference over a UI that holds no corner of the triangle is minus the frequency at
    the UI's middle; each sample is a function of its absolute index, so reads of any sizes concatenate to the same
    sequence.

    Examples
    --------
    A down-spread of -5000 ppm modulated at 1/4000 of the sample rate (illustrative):

    >>> s = spread_spectrum_new(-5000.0, 250.0, 1e6)                   # 4000 samples per modulation period
    >>> s, tau = noise_read(s, 4001)
    >>> [round(float(tau[k]), 9) for k in (1000, 2000, 4000)]           # the mean frequency is -2500 ppm
    [1.25, 5.0, 10.0]
    """
    _check_ssc(deviation_ppm, rate_hz, spread, shape, phase_cycles)
    c = float(rate_hz) / float(fs_hz)
    if not c < 0.5:
        raise ValueError(f"the modulation rate {float(rate_hz):g} Hz must be below half the sample rate {float(fs_hz):g} Hz")
    p = float(phase_cycles)
    return SpreadSpectrumStream(float(deviation_ppm) * 1e-6, c, spread, shape, p - np.floor(p), 0)


def _ssc_read(s, n):
    k = s.next_index + np.arange(n, dtype=float)
    u = s.phase_cycles + k * s.cycles_per_sample
    big_w = _SSC_INTEGRALS[s.shape]
    dw = big_w(u - np.floor(u)) - big_w(np.asarray(s.phase_cycles))
    if s.spread == "centre":
        x = -(s.deviation / s.cycles_per_sample) * dw
    else:
        x = -(s.deviation / 2.0) * k + (s.deviation / (2.0 * s.cycles_per_sample)) * dw
    return s._replace(next_index=s.next_index + n), x + 0.0


def noise_source_stream(source, fs_hz, rng, *, n_fft=4096, f_min_hz=None):
    """The stream of a :class:`~linkelf.core.types.NoiseSource`, in the source's own unit.

    Parameters
    ----------
    source : NoiseSource
        Voltage (V^2/Hz, V) or timing (UI^2/Hz, UI) source. A spectrum gives Gaussian noise with
        that one-sided PSD (:func:`gaussian_noise_new`); a distribution alone gives independent
        draws per sample (:func:`iid_noise_new`), e.g. dual-Dirac jitter. A timing spectrum with a
        point between 0 and fs / n_fft (a clock's phase noise, whose shape lies below the single-rate
        shaper's first bin) gives the multirate stream (:func:`multirate_noise_new`); every other
        source gives the stream it gave before. A timing table that runs past fs / 2 is folded into 0 to fs / 2 by both
        (:func:`~linkelf.core.noise.jitter.fold_to_band`, the band rule: a clock read once per UI keeps the
        whole table's variance), where the single-rate shaper cut it before.
    fs_hz : float
        Sample rate: the engine grid for voltage, f_baud for jitter at one value per UI.
    rng : numpy.random.Generator
    n_fft : int, default 4096
        See :func:`gaussian_noise_new`.
    f_min_hz : float, optional
        The multirate stream's lowest frequency (see :func:`multirate_noise_new`); other streams ignore it.

    Returns
    -------
    GaussianStream, MultirateStream or IidStream

    Examples
    --------
    >>> from linkelf.core.types import NoiseSource
    >>> rj = NoiseSource.timing("rj", f_hz=[0.0, 26.5e9], psd_ui2_per_hz=[0.01**2 / 26.5e9] * 2)
    >>> s, tau = noise_read(noise_source_stream(rj, 53e9, np.random.default_rng(2), n_fft=16), 100000)
    >>> round(float(np.std(tau)), 3)
    0.01
    """
    if not isinstance(source, NoiseSource):
        raise TypeError("source must be a NoiseSource")
    if source.spectrum is not None:
        f = np.asarray(source.spectrum.f_hz, dtype=float)
        if source.quantity == "timing" and np.any((f > 0) & (f < fs_hz / n_fft)):
            return multirate_noise_new(f, source.spectrum.psd, fs_hz, rng, n_fft=n_fft, f_min_hz=f_min_hz)
        if source.quantity == "timing" and past_band(f[-1], fs_hz / 2):       # the band rule: folded, as the multirate is
            return gaussian_noise_new(*fold_to_band(f, source.spectrum.psd, fs_hz / 2), fs_hz, rng, n_fft=n_fft)
        return gaussian_noise_new(source.spectrum.f_hz, source.spectrum.psd, fs_hz, rng, n_fft=n_fft)
    return iid_noise_new(source.distribution.x, source.distribution.p, rng)


def jitter_new(f_baud_hz, rng, *, rj_rms_ui=0.0, dd_ui=0.0, sj_amplitude_ui=0.0, sj_freq_hz=0.0,
               sj_phase_rad=0.0, sources=(), dcd_ui=0.0, buj_ui=0.0, buj_kind="uniform", buj_prbs_order=7,
               buj_fir=(1.0,), pj=(), freq_offset_ppm=0.0, f_min_hz=None, ssc=(), lane_skew_ui=()):
    """Clock jitter at one value per UI: random, dual-Dirac, sinusoidal, duty-cycle, lane skew, bounded, periodic, drifts.

    Parameters
    ----------
    f_baud_hz : float
        Symbol rate (the stream's sample rate).
    rng : numpy.random.Generator
        Draws each random component's key, in this order: RJ, DD, BUJ, then ``sources`` (a component
        that is off draws nothing, so adding DCD, lane skew, PJ or a frequency offset leaves every random stream
        as it was).
    rj_rms_ui : float, default 0
        Random jitter, white Gaussian, rms in UI.
    dd_ui : float, default 0
        Dual-Dirac jitter: +-``dd_ui`` with probability 1/2 each, independent per UI (the standard's A_DD).
    sj_amplitude_ui, sj_freq_hz, sj_phase_rad : float
        Sinusoidal jitter: peak in UI, frequency, phase.
    sources : sequence of NoiseSource
        More timing sources (UI^2/Hz or UI), e.g. PLL phase noise (:func:`noise_source_stream`: one with a
        point below f_baud / 4096 is synthesized at several rates, :func:`multirate_noise_new`).
    dcd_ui : float, default 0
        Duty-cycle distortion, peak to peak: +``dcd_ui`` / 2 at even UIs (absolute index), -``dcd_ui``
        / 2 at odd UIs (:func:`pattern_noise_new`), so the time interval error has two lines
        ``dcd_ui`` apart and the UIs are alternately ``dcd_ui`` shorter and longer.
    buj_ui, buj_kind, buj_prbs_order, buj_fir
        Bounded uncorrelated jitter of bound ``buj_ui`` (:func:`bounded_noise_new`).
    pj : sequence of (amplitude_ui, f_hz) or (amplitude_ui, f_hz, phase_rad)
        Periodic jitter: one tone per entry (:func:`sine_noise_new`), summed.
    freq_offset_ppm : float, default 0
        A frequency offset of the clock, as its phase against the nominal UI grid: ``ppm * 1e-6`` UI
        more per UI (a clock ``ppm`` low samples later and later; :func:`ramp_noise_new`). Unbounded:
        only a clock recovery loop keeps the sampling instant near the data.
    f_min_hz : float, optional
        The lowest frequency a multirate source synthesizes (:func:`multirate_noise_new`; default f_baud / 2^24).
    ssc : sequence of (deviation_ppm, rate_hz[, spread[, shape[, phase_cycles]]])
        Spread-spectrum clocking: one phase per entry, the integral of its swept frequency (:func:`spread_spectrum_new`;
        :class:`~linkelf.core.noise.jitter.SpreadSpectrum` gives the entries through
        :func:`~linkelf.core.noise.jitter.jitter_keywords`), summed. Draws nothing.
    lane_skew_ui : sequence of sequences of float, default ()
        Interleaved lanes' timing offsets: each row's value k mod its length at UI k (absolute index; :func:`pattern_noise_new`), summed,
        applied as given (:class:`~linkelf.core.noise.jitter.LaneSkew` takes the lanes' mean out). Draws nothing.

    Returns
    -------
    tuple
        Streams; :func:`noise_read` returns their sum, the sampling-instant offsets in UI.

    Notes
    -----
    Random and dual-Dirac components are independent per UI, as in the standard's model of jitter
    (eq. 178A-24 uses sigma^2 = A_DD^2 + sigma_RJ^2). For one sample the voltage error then has that
    model's variance, sigma_X^2 sigma^2 sum h_J^2; its spectrum is white rather than the model's
    sigma_X^2 sigma^2 |H_J|^2, which describes each transmitted pulse moving on its own (Tx jitter).

    Examples
    --------
    >>> j = jitter_new(53.125e9, np.random.default_rng(4), rj_rms_ui=0.01, dd_ui=0.02)
    >>> j, tau = noise_read(j, 200000)
    >>> round(float(np.std(tau)), 3), round(float(np.hypot(0.01, 0.02)), 3)
    (0.022, 0.022)

    Duty-cycle distortion and two periodic tones (a tone at f_baud / 4 is 0, +A, 0, -A, ...):

    >>> j = jitter_new(4.0, np.random.default_rng(0), dcd_ui=0.02, pj=[(0.1, 1.0), (0.05, 2.0, np.pi / 2)])
    >>> noise_read(j, 4).samples.round(12).tolist()
    [0.06, 0.04, 0.06, -0.16]
    """
    streams = []
    if rj_rms_ui:
        streams.append(white_noise_new(rj_rms_ui, rng))
    if dd_ui:
        streams.append(iid_noise_new([-dd_ui, dd_ui], [0.5, 0.5], rng))
    if buj_ui:
        streams.append(bounded_noise_new(buj_ui, rng, kind=buj_kind, prbs_order=buj_prbs_order, fir=buj_fir))
    if sj_amplitude_ui:
        streams.append(sine_noise_new(sj_amplitude_ui, sj_freq_hz, f_baud_hz, sj_phase_rad))
    for tone in pj:
        amp, f, *ph = tone
        if amp:
            streams.append(sine_noise_new(amp, f, f_baud_hz, ph[0] if ph else 0.0))
    if dcd_ui:
        streams.append(pattern_noise_new([dcd_ui / 2, -dcd_ui / 2]))
    for row in lane_skew_ui:
        if np.any(row):
            streams.append(pattern_noise_new(row))
    if freq_offset_ppm:
        streams.append(ramp_noise_new(freq_offset_ppm * 1e-6))
    for entry in ssc:
        dev, rate, *rest = entry
        kw = dict(zip(("spread", "shape", "phase_cycles"), rest))
        if len(rest) > 3:
            raise ValueError("an ssc entry is (deviation_ppm, rate_hz[, spread[, shape[, phase_cycles]]])")
        streams.append(spread_spectrum_new(dev, rate, f_baud_hz, **kw))
    for src in sources:
        if src.quantity != "timing":
            raise ValueError(f"{src.source_id}: jitter sources must be timing sources")
        streams.append(noise_source_stream(src, f_baud_hz, rng, f_min_hz=f_min_hz))
    return tuple(streams)


class NoiseChunk(NamedTuple):
    stream: object
    samples: np.ndarray


def _iid_read(s, n):
    first, stop = s.next_index, s.next_index + n
    out = np.empty(n)
    for block in range(first // _IID_BLOCK, (stop - 1) // _IID_BLOCK + 1 if n else first // _IID_BLOCK):
        u = np.random.default_rng((*s.key, block)).random(_IID_BLOCK)
        a, b = max(first, block * _IID_BLOCK), min(stop, (block + 1) * _IID_BLOCK)
        out[a - first: b - first] = s.x[np.minimum(np.searchsorted(s.cdf, u[a - block * _IID_BLOCK:
                                                                          b - block * _IID_BLOCK], "right"),
                                                   s.x.size - 1)]
    return s._replace(next_index=stop), out


def noise_read(stream, n_samples):
    """The next ``n_samples`` of a noise stream (or the sum of a tuple of streams), and the advanced stream.

    Parameters
    ----------
    stream : GaussianStream, MultirateStream, IidStream, SineStream, PatternStream, BoundedStream, RampStream,
        SpreadSpectrumStream or a tuple
        From the ``*_new`` functions or the previous read.
    n_samples : int

    Returns
    -------
    NoiseChunk
        ``stream`` for the next read and ``samples``. Reads of any sizes concatenate to the same
        sequence.

    Examples
    --------
    >>> s = (sine_noise_new(1.0, 1.0, 4.0), white_noise_new(0.0, np.random.default_rng(0)))
    >>> a = noise_read(s, 3)
    >>> b = noise_read(a.stream, 2)
    >>> np.r_[a.samples, b.samples].round(12).tolist()
    [0.0, 1.0, 0.0, -1.0, -0.0]
    """
    n = int(n_samples)
    if isinstance(stream, tuple) and not hasattr(stream, "_fields"):
        total, out = np.zeros(n), []
        for s in stream:
            s, x = noise_read(s, n)
            out.append(s)
            total += x
        return NoiseChunk(tuple(out), total)
    if isinstance(stream, GaussianStream):
        return NoiseChunk(*_gaussian_read(stream, n))
    if isinstance(stream, MultirateStream):
        return NoiseChunk(*_multirate_read(stream, n))
    if isinstance(stream, IidStream):
        return NoiseChunk(*_iid_read(stream, n))
    if isinstance(stream, CorrelatedGaussianStream):
        return NoiseChunk(*_correlated_read(stream, n))
    if isinstance(stream, PatternStream):
        k = (stream.next_index + np.arange(n)) % stream.values.size
        return NoiseChunk(stream._replace(next_index=stream.next_index + n), stream.values[k])
    if isinstance(stream, BoundedStream):
        return NoiseChunk(*_bounded_read(stream, n))
    if isinstance(stream, RampStream):
        x = stream.slope * (stream.next_index + np.arange(n, dtype=float))
        return NoiseChunk(stream._replace(next_index=stream.next_index + n), x)
    if isinstance(stream, SpreadSpectrumStream):
        return NoiseChunk(*_ssc_read(stream, n))
    if isinstance(stream, SineStream):
        k = stream.next_index + np.arange(n)
        x = stream.amplitude * np.sin(2 * np.pi * stream.cycles_per_sample * k + stream.phase_rad)
        return NoiseChunk(stream._replace(next_index=stream.next_index + n), x)
    raise TypeError(f"not a noise stream: {type(stream).__name__}")


def psd_estimate(x, fs_hz, n_per_segment=1024):
    """One-sided PSD estimate of a record (Welch, Hann window, 50 % overlap), to check a stream.

    Parameters
    ----------
    x : array_like
        Samples.
    fs_hz : float
        Sample rate.
    n_per_segment : int, default 1024

    Returns
    -------
    tuple of numpy.ndarray
        ``(f_hz, psd)``: frequencies 0 .. fs / 2 and the one-sided density (unit^2/Hz). Each bin's
        relative standard error is about 1 / sqrt(0.53 n_segments) for a Gaussian stream.

    Examples
    --------
    >>> s, x = noise_read(white_noise_new(1.0, np.random.default_rng(5)), 2**18)
    >>> f, p = psd_estimate(x, 2.0, 256)
    >>> round(float(np.mean(p[1:-1])), 2)                  # 2 sigma^2 / fs
    1.0
    """
    return signal.welch(np.asarray(x, dtype=float), fs=fs_hz, window="hann", nperseg=int(n_per_segment),
                        noverlap=int(n_per_segment) // 2, detrend=False, return_onesided=True, scaling="density")


# ------------------------------------------------------------------ streaming

class NoiseStream(NamedTuple):
    """State of a Gaussian noise stream; all of it is data, so a read has no hidden effects."""

    fir_spectrum: np.ndarray
    fir_length: int
    key: tuple
    next_block: int
    tail_v: np.ndarray
    ready_v: np.ndarray
    skip: int


class NoiseRead(NamedTuple):
    stream: NoiseStream
    samples_v: np.ndarray


def noise_stream_new(psd_fine_v2_per_hz, delta_f_hz, rng):
    """Stationary Gaussian source from a continuous two-sided density on f = 0, delta_f, ..., fs/2.

    A zero-phase FIR with |H|^2 = psd * fs shapes unit white noise. The stream draws a key from
    ``rng`` once; white noise then comes in numbered fixed blocks seeded by (key, block), so the
    output depends on ``rng`` only, never on how reads are chunked.

    Parameters
    ----------
    psd_fine_v2_per_hz : array_like
        Density from DC to fs/2 (n/2 + 1 values), e.g. :func:`~linkelf.core.analysis.slicer_noise.rx_noise_psd`.
    delta_f_hz : float
        Frequency step; fs = n * delta_f.
    rng : numpy.random.Generator

    Returns
    -------
    NoiseStream

    Examples
    --------
    >>> s = noise_stream_new(np.full(33, 1e-20), 1e9, np.random.default_rng(1))
    >>> a = noise_stream_read(s, 10).samples_v
    >>> r = noise_stream_read(s, 4)
    >>> bool(np.allclose(np.r_[r.samples_v, noise_stream_read(r.stream, 6).samples_v], a))
    True
    """
    psd = np.asarray(psd_fine_v2_per_hz, dtype=float)
    n = (psd.size - 1) * 2
    fs_hz = n * delta_f_hz
    fir = np.fft.fftshift(np.fft.irfft(np.sqrt(psd * fs_hz), n))
    fir = np.concatenate([[fir[0] / 2], fir[1:], [fir[0] / 2]])
    key = tuple(int(k) for k in rng.integers(0, 2**63, size=2))
    return NoiseStream(np.fft.rfft(fir, 2 * fir.size), fir.size, key, 0, np.zeros(fir.size - 1), np.zeros(0), n)


def _noise_block(s):
    size = s.fir_length + 1
    white = np.random.default_rng((*s.key, s.next_block)).standard_normal(size)
    shaped = np.fft.irfft(np.fft.rfft(white, 2 * s.fir_length) * s.fir_spectrum, 2 * s.fir_length)
    shaped[: s.tail_v.size] += s.tail_v
    return s._replace(next_block=s.next_block + 1, tail_v=shaped[size: size + s.tail_v.size],
                      ready_v=np.concatenate([s.ready_v, shaped[:size]]))


def noise_stream_read(stream, n_samples):
    """The next n_samples at the fine rate, and the advanced stream.

    Returns
    -------
    NoiseRead
    """
    s = stream
    while s.ready_v.size < s.skip + n_samples:
        s = _noise_block(s)
    stop = s.skip + n_samples
    return NoiseRead(s._replace(ready_v=s.ready_v[stop:], skip=0), s.ready_v[s.skip: stop])


def noise_stream_read_ui(stream, n_ui, samples_per_ui, phase=0):
    """The next n_ui samples at UI rate, one per UI at 0-based ``phase``.

    Returns
    -------
    NoiseRead
    """
    next_stream, fine_v = noise_stream_read(stream, n_ui * int(samples_per_ui))
    return NoiseRead(next_stream, fine_v[phase:: int(samples_per_ui)])


def slicer_offset_draw(n_interleave, n_thresholds, rms_v, rng, *, trim_lsb_v=None) -> np.ndarray:
    """The input-referred offset of each comparator of a slicer, as calibration leaves it: one draw per comparator for a run.

    Each comparator, one per threshold in each of ``n_interleave`` interleaved slicer groups, gets an offset drawn from a
    Gaussian of RMS ``rms_v``, its mismatch before calibration. With ``trim_lsb_v`` a calibration trims each to the nearest
    step of an offset DAC of that LSB, so what is left, the calibration residual, is the draw less its nearest multiple of the
    LSB: within half an LSB, about uniform there when ``rms_v`` is several LSB (its RMS then LSB / sqrt(12)). Without it the
    draw stays, a slicer that is not calibrated.

    Parameters
    ----------
    n_interleave, n_thresholds : int
    rms_v : float
        Before calibration; 0 draws nothing (every offset 0).
    rng : numpy.random.Generator
    trim_lsb_v : float, optional
        The trim DAC's step.

    Returns
    -------
    numpy.ndarray
        Shape (n_interleave, n_thresholds), V.

    Examples
    --------
    >>> o = slicer_offset_draw(4, 1, 10e-3, np.random.default_rng(1), trim_lsb_v=1e-3)
    >>> o.shape, bool(np.all(np.abs(o) <= 0.5e-3))
    ((4, 1), True)
    """
    shape = (int(n_interleave), int(n_thresholds))
    if shape[0] < 1 or shape[1] < 1:
        raise ValueError("a slicer has at least one group and one threshold")
    if not float(rms_v) >= 0.0:
        raise ValueError(f"rms_v must be 0 or more, not {rms_v!r}")
    if float(rms_v) == 0.0:
        return np.zeros(shape)
    raw = rng.normal(0.0, float(rms_v), size=shape)
    if trim_lsb_v is None:
        return raw
    lsb = float(trim_lsb_v)
    if not lsb > 0.0:
        raise ValueError(f"trim_lsb_v must be above 0, not {trim_lsb_v!r}")
    return raw - lsb * np.round(raw / lsb)
