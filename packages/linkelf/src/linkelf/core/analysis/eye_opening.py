"""The eye opening of IEEE Std 802.3ck-2022 Annex 120G (the 100 Gb/s per lane chip-to-module interfaces): eye height and vertical eye
closure (VEC) of a captured PRBS13Q waveform through a reference receiver, by 120G.5.2.

The reference receiver of 120G.5.2 (Table 120G-11; :class:`EyeReceiver`) has a receiver noise filter (93A.1.4.1, Equation (93A-20):
a fourth-order Butterworth low-pass at f_r), a continuous-time filter (93A.1.4.3, Equation (93A-22): its two DC gains g_DC and
g_DC2 taken from a table of permitted combinations per test point), a decision feedback equalizer (93A.1.6) and an input-referred
noise of one-sided density eta_0. The measurement (:func:`eye_opening`):

a) the capture y1(k) through the receiver noise filter (in place of the test system's response of 120G.3.1) and on the clock of a
   first-order clock recovery unit with a 4 MHz corner (:func:`prepare_capture`). The capture is whole repetitions of the pattern,
   so the filter is applied over it as one period (in frequency; exact for a periodic waveform, and for noise that does not repeat
   the record's two ends meet); the capture is aligned with its pattern by correlation (85.8.3.3.4: sample 0 the first of the
   pattern's first UI) and read on the recovered clock as the transmitter measurements read theirs
   (:func:`~linkelf.core.analysis.tx_characterization.capture_clock`,
   :func:`~linkelf.core.analysis.tx_characterization.on_recovered_clock`).

   For each permitted combination of g_DC and g_DC2 (:func:`eye_at_gains`):

b) y2(k), y1(k) through the continuous-time filter (over the capture as one period, as in a));
c) the linear fit pulse p2(k) of y2(k) (802.3ck-2022 162.9.4.1.1, by 85.8.3.3.5:
   :func:`~linkelf.core.analysis.tx_characterization.periodic_linear_fit`) with N_p = 200 and D_p = 3, at the capture's M (at
   least 32, the capture interpolated to 32 where it has fewer), on the symbol amplitudes -1, -ES, ES, 1 with ES from the levels of
   y1(k) (120D.3.1.2);
d) the sampling phase t_s and the DFE's taps b(n) for p2(k) by 93A.1.6 as 802.3ck-2022 amends it: t_s where the first precursor
   equals the first postcursor less what the first tap removes, Equation (93A-25), the first such time from where the pulse rises
   (:func:`~linkelf.core.signal.dsp.taps.sample_point`, ``rule="mm"``, the statistical engine's own); each tap the postcursor over
   the cursor, clipped to its normalized limits bb_min(n), bb_max(n), Equation (93A-26)
   (:func:`~linkelf.core.signal.dsp.taps.dfe_taps`);
e) y_rx(k), y2(k) less each decision's feedback: at the samples of symbol s, sum over n of b(n) p2(t_s) x(s - n), with x the fit's
   amplitudes (the feedback is held for the decision it follows);
f) sigma_N, the noise at the receive equalizer's output from eta_0 referred to the noise filter's input, Equation (93A-35)
   (:func:`noise_sigma_v`; the DFE adds none);
g) the eye diagram of y_rx(k) with a Gaussian noise of variance sigma_N^2 less the measurement instrument's own variance, which a
   measured capture already holds (``instrument_noise_v``; 0 for a simulated capture, which holds none: LinkElf's reading of
   "taking into account");
h) to j) the eye reading (:func:`eye_reading`), by 802.3-2022 120E.4.2 steps 4) to 6) and Equation (120E-4) with 120G.5.2's
   exceptions: the samples within t_s +- 0.05 UI, each weighted by w(t) of Equation (120G-6) (a Gaussian of sigma_r = 0.02 UI in
   the offset from t_s), normalized over the set, Equations (120G-7) to (120G-10); for each eye the cumulative distributions from
   its centre outward, UPPCDF1 of Equation (120G-8) and its mirror, read where they reach 1e-5 (120E.4.2 steps 4) to 6)); V_upp,
   V_mid and V_low the distances between the two, VCupp, VCmid and VClow the midpoints (step 4)), the eye height the least of the
   three (step i)); VEC by Equation (120E-4), 20 log10 of the largest ratio of an eye's amplitude (VM3 - VM2, VM2 - VM1, VM1 - VM0)
   to its height, VM3 to VM0 the mean of the equalized signal above VCupp, between VCmid and VCupp, between VClow and VCmid and
   below VClow, over t_s +- 0.05 UI in place of 120E.4.2's 0.025 UI of TC_mid (step j)).

The values reported are those of the combination with the least VEC among those whose eye height meets the interface's minimum
(:func:`best_combination`).

**Readings.** Checked against Annex 120E (802.3-2022, supplied 2026-11-17): the probability (1e-5) and VEC's form are
120E.4.2's and Equation (120E-4)'s; the eye centres and the mean levels follow the text.
What the text leaves to the reader, each
labelled (``EyeReading.readings``):

- Equation (120G-8) counts each eye's distributions from the centre that 120E.4.2 step 4) defines as the midpoint of what they
  give: the centre is solved as that fixed point, from the midpoints of the adjacent symbols' means (an open eye's centre settles in
  one step; ``EyeReading.centre_steps``);
- the mean levels are plain means (120G.5.2 j) says average; h)'s weighting is for the distributions) of the eye diagram with step
  g)'s noise (each sample a Gaussian about its value);
- an eye with no height closes it (infinite VEC);
- with no combination whose eye height meets the minimum, the values are those of the least VEC over every combination, and the
  result says the minimum is not met.

**The distribution with noise.** Each sample stands for a Gaussian of sigma_N about its value (step g); the cumulative distributions
are then sums of normal distribution functions, solved for the probability. With more than :data:`EXACT_SAMPLES` samples their
values are first gathered on a grid of sigma_N / :data:`GRID_PER_SIGMA` (their weights summed per bin), which moves a reading by
less than half a bin, and the distribution is then taken at the grid's half points, exactly there, and read between them linearly;
without noise the distributions are read on the samples themselves, exactly.

**An independent form** (:func:`statistical_eye_reading`): the same reading from the equalized pulse alone, with independent,
equally likely symbols in place of the pattern (the residual intersymbol interference's distribution of 93A.1.7.1, Equation
(93A-39), :func:`~linkelf.core.operators.distributions.pdf_peak_distortion`, with the Gaussian noise): a check of the pattern's
reading where the pattern covers the interference that matters.
"""

from __future__ import annotations

import math
from typing import NamedTuple

import numpy as np
from scipy import optimize
from scipy.special import ndtr

from linkelf.core.analysis import tx_characterization as X
from linkelf.core.analysis.budget import rx_noise_rms_v
from linkelf.core.analysis.optical.tdecq import capture as _align
from linkelf.core.analysis.residual_isi import ContinuousTimeFilter, ctf_response, gain_settings
from linkelf.core.operators.distributions import pdf_convolve, pdf_gaussian, pdf_peak_distortion
from linkelf.core.signal.analog.filters import rx_lowpass
from linkelf.core.signal.dsp.taps import dfe_taps, sample_point

__all__ = ["EyeReceiver", "EyeCapture", "EyeReading", "EyeSamples", "EyeAtGains", "EyeOpening", "PROBABILITY", "SIGMA_R_UI", "WINDOW_UI",
           "CENTRE_ITERATIONS", "CENTRE_TOLERANCE", "EXACT_SAMPLES", "GRID_PER_SIGMA", "NOISE_F_MAX_BAUD", "NOISE_F_STEP_HZ", "gain_combinations", "limit_gain_sum",
           "window_weights", "noise_sigma_v", "prepare_capture", "follow_capture", "eye_reading", "eye_samples", "read_samples",
           "eye_at_gains", "best_combination", "eye_opening",
           "statistical_eye_reading"]

#: the probability at which the eye is read (802.3-2022 120E.4.2 steps 4) to 6), which 120G.5.2 h) takes)
PROBABILITY = 1e-5
#: sigma_r of Equation (120G-6), UI
SIGMA_R_UI = 0.02
#: the half-width of the time interval about t_s, UI (120G.5.2 h), Equation (120G-6))
WINDOW_UI = 0.05
#: the samples up to which the distributions with noise are summed sample by sample; beyond, on a grid
EXACT_SAMPLES = 20_000
#: the grid of the distributions with noise: sigma_N over this
GRID_PER_SIGMA = 64
#: the most steps of an eye centre's fixed point (:func:`eye_reading`)
CENTRE_ITERATIONS = 50
#: an eye centre is taken as found when a step moves it by less than this times the largest sample's magnitude
CENTRE_TOLERANCE = 1e-10
#: Equation (93A-35)'s integral is taken up to this many times f_b (the noise filter is down by more than 120 dB there)
NOISE_F_MAX_BAUD = 20.0
#: and on this step, Hz
NOISE_F_STEP_HZ = 10e6

_READINGS = (
    "the eye centres VCupp, VCmid, VClow solved as a fixed point (Equation (120G-8) counts from the centre that 120E.4.2 step 4) "
    "defines by the reading), started from the midpoints of the adjacent symbols' means",
    "the mean levels VM3 to VM0 of Equation (120E-4): plain (unweighted) means over t_s +- 0.05 UI (120G.5.2 j) says average; h)'s "
    "weighting is for the distributions), of the eye diagram with step g)'s noise",
)


class EyeReceiver(NamedTuple):
    """The reference receiver of 120G.5.2 at one test point (Table 120G-11).

    ``baud_hz`` (f_b); ``f_r_hz`` (the noise filter's 3 dB frequency, 0.75 f_b); ``ctf`` (the continuous-time filter of Equation
    (93A-22): f_z for g_DC = 0, f_p1, f_p2, and f_LF as its low-frequency zero and pole; its gain tuples unused); ``gains``, the
    permitted (g_DC, g_DC2) combinations in dB in the table's order (:func:`gain_combinations`); ``n_b``, ``b_max``, ``b_min`` (the
    DFE's length and normalized limits per tap); ``eta0_v2_per_hz``; ``n_p``, ``d_p`` and ``min_samples_per_ui`` of the linear fit
    (162.9.4.1.1); ``cru_corner_hz``; ``sigma_r_ui``, ``window_ui``; ``probability``; ``eye_height_min_v``, the interface's eye height
    (min) the combination is chosen against; ``test_point``.
    """

    baud_hz: float
    f_r_hz: float
    ctf: ContinuousTimeFilter
    gains: tuple
    n_b: int
    b_max: tuple
    b_min: tuple
    eta0_v2_per_hz: float
    n_p: int = 200
    d_p: int = 3
    min_samples_per_ui: int = 32
    cru_corner_hz: float = 4e6
    sigma_r_ui: float = SIGMA_R_UI
    window_ui: float = WINDOW_UI
    probability: float = PROBABILITY
    eye_height_min_v: float = 0.0
    test_point: str = ""


class EyeCapture(NamedTuple):
    """A capture ready for the eye (:func:`prepare_capture`): ``y1`` (through the noise filter, aligned, on the recovered clock),
    ``samples_per_ui``, ``symbols`` (one period), ``repetitions``, ``es`` (the fit's inner amplitude, 120D.3.1.2), ``levels``
    (V0 to V3 of y1), ``offset`` (the samples the capture was rolled by to align it), ``clock`` (the recovered clock),
    ``spectrum`` (y1's, taken once for every combination's filter)."""

    y1: np.ndarray
    samples_per_ui: int
    symbols: np.ndarray
    repetitions: int
    es: float
    levels: np.ndarray
    offset: int
    clock: X.ClockPhase
    spectrum: np.ndarray | None = None


class EyeReading(NamedTuple):
    """Eye height and VEC from a set of samples (:func:`eye_reading`).

    ``eye_height_v`` (step i), ``vec_db`` (step j); ``heights_v`` (V_low, V_mid, V_upp); ``centres_v`` (VClow, VCmid, VCupp);
    ``levels_v`` (VM0 to VM3, Equation (120E-4)); ``amplitudes_v`` (VM1 - VM0, VM2 - VM1, VM3 - VM2); ``tops_v`` and ``bottoms_v``
    (each eye's reading); ``sigma_v`` (the Gaussian noise added); ``probability``; ``samples``, ``weight`` (A of Equation (120G-10));
    ``readings`` (LinkElf's readings, in words); ``centre_steps`` (per eye, low to upper, the steps its centre's fixed point took,
    negative where it stopped without settling: an eye with no mass on one side, or one closed so far that the centre wanders).
    """

    eye_height_v: float
    vec_db: float
    heights_v: tuple
    centres_v: tuple
    levels_v: tuple
    amplitudes_v: tuple
    tops_v: tuple
    bottoms_v: tuple
    sigma_v: float
    probability: float
    samples: int
    weight: float
    readings: tuple = _READINGS
    centre_steps: tuple = ()


class EyeAtGains(NamedTuple):
    """The eye at one combination of the continuous-time filter's gains (:func:`eye_at_gains`).

    ``g_dc_db``, ``g_dc2_db``; ``reading`` (:class:`EyeReading`); ``eye_height_v``, ``vec_db``; ``t_s`` (the sampling phase, the
    0-based sample of p2), ``cursor_v`` (p2(t_s)), ``taps`` (b(1) to b(N_b)), ``pulse`` (p2), ``fit_offset`` (the fit's constant
    per sample of the UI); ``sigma_n_v`` (Equation (93A-35)), ``sigma_added_v`` (what was added, the instrument's noise taken out);
    ``samples_per_ui``.
    """

    g_dc_db: float
    g_dc2_db: float
    reading: EyeReading
    t_s: int
    cursor_v: float
    taps: np.ndarray
    pulse: np.ndarray
    fit_offset: np.ndarray
    sigma_n_v: float
    sigma_added_v: float
    samples_per_ui: int

    @property
    def eye_height_v(self) -> float:
        return self.reading.eye_height_v

    @property
    def vec_db(self) -> float:
        return self.reading.vec_db


class EyeOpening(NamedTuple):
    """The eye opening of 120G.5.2 (:func:`eye_opening`): ``best`` (:class:`EyeAtGains`, the values reported), ``by_gains`` (every
    combination, in the table's order), ``eye_height_v``, ``vec_db``, ``g_dc_db``, ``g_dc2_db`` (the best's), ``meets_minimum``
    (whether the best's eye height meets the receiver's minimum: False when no combination's does), ``rule`` (the rule in words),
    ``capture`` (:class:`EyeCapture`), ``receiver``."""

    best: EyeAtGains
    by_gains: tuple
    meets_minimum: bool
    rule: str
    capture: EyeCapture
    receiver: EyeReceiver

    @property
    def eye_height_v(self) -> float:
        return self.best.eye_height_v

    @property
    def vec_db(self) -> float:
        return self.best.vec_db

    @property
    def g_dc_db(self) -> float:
        return self.best.g_dc_db

    @property
    def g_dc2_db(self) -> float:
        return self.best.g_dc2_db


# ------------------------------------------------------------------ the receiver's settings

def gain_combinations(g_dc2_db, g_dc_rows) -> tuple:
    """The permitted (g_DC, g_DC2) combinations of a table that gives g_DC's range by g_DC2's (Table 120G-11).

    Parameters
    ----------
    g_dc2_db : (float, float, float)
        g_DC2's (minimum, maximum, step) in dB (:func:`~linkelf.core.analysis.residual_isi.gain_settings`).
    g_dc_rows : sequence of mapping
        Each: ``g_dc2`` [low, high] (the g_DC2 values the row holds for, with ``closed`` [low, high] saying whether each end is
        in it; default both), ``g_dc`` (minimum, maximum, step) in dB. A g_DC2 value no row holds is refused.

    Returns
    -------
    tuple of (float, float)
        (g_DC, g_DC2) pairs, g_DC2 from its maximum down, g_DC from its maximum down within each.

    Raises
    ------
    ValueError
        A g_DC2 value no row holds, or one two rows hold.

    Examples
    --------
    >>> rows = [{"g_dc2": [0, 0], "g_dc": [-3, -2, 1]}, {"g_dc2": [-1, 0], "closed": [True, False], "g_dc": [-4, -2, 1]}]
    >>> gain_combinations((-1, 0, 0.5), rows)
    ((-2.0, 0.0), (-3.0, 0.0), (-2.0, -0.5), (-3.0, -0.5), (-4.0, -0.5), (-2.0, -1.0), (-3.0, -1.0), (-4.0, -1.0))
    """
    out = []
    for g2 in reversed(gain_settings(*g_dc2_db)):
        held = []
        for r in g_dc_rows:
            lo, hi = (float(x) for x in r["g_dc2"])
            c_lo, c_hi = r.get("closed", (True, True))
            if (g2 > lo or (c_lo and g2 == lo)) and (g2 < hi or (c_hi and g2 == hi)):
                held.append(r)
        if len(held) != 1:
            raise ValueError(f"g_DC2 = {g2} dB is held by {len(held)} rows of the table: each value needs one")
        out += [(g1, g2) for g1 in reversed(gain_settings(*held[0]["g_dc"]))]
    return tuple(out)


def limit_gain_sum(gains, max_sum_db) -> tuple:
    """The combinations whose g_DC + g_DC2 is at most ``max_sum_db`` (120G.3.4.3.2 g): the high-loss calibration's -10.5 dB).

    Examples
    --------
    >>> limit_gain_sum(((-9.0, -1.0), (-9.0, -2.0), (-8.0, -2.0)), -10.5)
    ((-9.0, -2.0),)
    """
    return tuple((float(a), float(b)) for a, b in gains if float(a) + float(b) <= float(max_sum_db) + 1e-12)


def window_weights(offsets_ui, sigma_r_ui=SIGMA_R_UI, window_ui=WINDOW_UI) -> np.ndarray:
    """w(t) of Equation (120G-6) at offsets x(t) = (t - t_s) f_b from the sampling time, in UI: a Gaussian of sigma_r within
    +-``window_ui``, 0 outside.

    Examples
    --------
    >>> w = window_weights([0.0, 0.02, -0.05, 0.06])
    >>> round(float(w[0] * np.sqrt(2 * np.pi) * 0.02), 12), round(float(w[1] / w[0]), 6), bool(w[2] > 0), float(w[3])
    (1.0, 0.606531, True, 0.0)
    """
    x = np.asarray(offsets_ui, dtype=float)
    s = float(sigma_r_ui)
    w = np.exp(-0.5 * (x / s) ** 2) / (math.sqrt(2.0 * math.pi) * s)
    return np.where(np.abs(x) <= float(window_ui) + 1e-12, w, 0.0)


def noise_sigma_v(receiver: EyeReceiver, g_dc_db, g_dc2_db, *, f_max_hz=None, grid_step_hz=NOISE_F_STEP_HZ) -> float:
    """sigma_N of Equation (93A-35): eta_0 integrated through |H_r(f) H_ctf(f)|^2 from 0 Hz.

    The integral is taken on a grid of ``grid_step_hz`` up to ``f_max_hz`` (default :data:`NOISE_F_MAX_BAUD` times f_b) by the right
    endpoint rule (:func:`~linkelf.core.analysis.budget.rx_noise_rms_v`).

    Examples
    --------
    A flat filter and no noise filter to speak of: the density times the bandwidth:

    >>> rx = EyeReceiver(1e9, 1e15, ContinuousTimeFilter(1e9, 1e3, 1e9, np.inf, 1e3, (0.0,), (0.0,)), ((0.0, 0.0),), 0, (), (),
    ...                  1e-18)
    >>> round(noise_sigma_v(rx, 0.0, 0.0, f_max_hz=1e9, grid_step_hz=1e6) ** 2 / 1e-9, 9)
    1.0
    """
    f_max = float(NOISE_F_MAX_BAUD * receiver.baud_hz if f_max_hz is None else f_max_hz)
    f = np.arange(0.0, f_max + 0.5 * grid_step_hz, float(grid_step_hz))
    h = rx_lowpass(f, receiver.f_r_hz) * ctf_response(f, receiver.ctf, g_dc_db, g_dc2_db)
    return float(rx_noise_rms_v(f, receiver.eta0_v2_per_hz, h))


# ------------------------------------------------------------------ a) the capture

def _periodic_filter(y, fs_hz, response):
    """A whole-period waveform through a filter given by its frequency response (a function of f in Hz), as one period."""
    spec = np.fft.rfft(y)
    f = np.fft.rfftfreq(y.size, 1.0 / fs_hz)
    return np.fft.irfft(spec * response(f), n=y.size)


def _front(y, m, s, receiver, filtered, channel):
    """The capture at the receiver's M, through the measurement-side channel and the noise filter."""
    if m < receiver.min_samples_per_ui:
        y = X.interpolate_capture(y, m, receiver.min_samples_per_ui)
        m = int(receiver.min_samples_per_ui)
    if channel is not None or not filtered:
        def response(f):
            h = np.ones(f.size, dtype=complex) if filtered else rx_lowpass(f, receiver.f_r_hz)
            return h if channel is None else h * np.asarray(channel(f), dtype=complex)
        y = _periodic_filter(y, m * receiver.baud_hz, response)
    return y, m


def prepare_capture(waveform, symbols, samples_per_ui, receiver: EyeReceiver, *, filtered=False, channel=None) -> EyeCapture:
    """Step a) of 120G.5.2: the capture through the receiver noise filter, aligned with its pattern and read on the clock of the
    reference clock recovery unit.

    Parameters
    ----------
    waveform : array_like
        Whole repetitions of the pattern at the test point, any sample first (the alignment is found).
    symbols : array_like
        One period of the pattern, 0 to 3 (PRBS13Q).
    samples_per_ui : int
        M; a capture of fewer than the receiver's ``min_samples_per_ui`` is interpolated to it first.
    receiver : EyeReceiver
    filtered : bool, default False
        True: the waveform is already through the noise filter (the filter is not applied again).
    channel : callable, optional
        A response the measured signal is first convolved with, ``channel(f_hz)`` complex (the reference host channel of
        120G.3.2.2.1 for the module output's near-end and far-end eyes, and of the host's stressed input calibration), applied as
        the noise filter is, over the capture as one period.

    Returns
    -------
    EyeCapture

    Raises
    ------
    ValueError
        A capture that is not whole repetitions; a pattern that is not PAM4.
    """
    y = np.asarray(waveform, dtype=float).ravel()
    s = X._pam4(symbols)
    m = X._m(samples_per_ui)
    reps = X._whole(y, m, s.size, "capture")
    y, m = _front(y, m, s, receiver, filtered, channel)
    found = _align(y, m, s).offset
    roll = int(found - X.central_sample(m))
    y = np.roll(y, -roll)
    clk = X.capture_clock(y, m, s, receiver.baud_hz, receiver.cru_corner_hz)
    y1 = X.on_recovered_clock(y, m, clk.clock.phase)
    levels = X.mean_signal_levels(y1, m, s)
    es = X.linearity(levels).es
    return EyeCapture(y1, m, s, reps, float(es), levels, roll, clk.clock, np.fft.rfft(y1))


def follow_capture(waveform, capture: EyeCapture, receiver: EyeReceiver, *, samples_per_ui=None, filtered=False,
                   channel=None) -> np.ndarray:
    """Another waveform taken as :func:`prepare_capture` took ``capture``: through the same channel and noise filter, rolled by the
    same offset and read on the same recovered clock, so that it adds to the capture's y1 sample by sample (a crosstalk signal
    that adds to the measured one, the channel and the filter being linear).

    Parameters
    ----------
    waveform : array_like
        As many samples as the capture's waveform (at ``samples_per_ui``, default the capture's M).

    Returns
    -------
    numpy.ndarray
        Its y1, the length of the capture's.
    """
    y = np.asarray(waveform, dtype=float).ravel()
    m = X._m(capture.samples_per_ui if samples_per_ui is None else samples_per_ui)
    y, m = _front(y, m, capture.symbols, receiver, filtered, channel)
    if y.size != capture.y1.size or m != capture.samples_per_ui:
        raise ValueError(f"the waveform gives {y.size} samples at M = {m}, the capture {capture.y1.size} at M = {capture.samples_per_ui}")
    return X.on_recovered_clock(np.roll(y, -capture.offset), m, capture.clock.phase)


# ------------------------------------------------------------------ h) to j) the reading

def _side_exact(v, w, c, target, up):
    """The voltage where the weighted samples counted from ``c`` outward (up or down) first reach ``target`` (no noise)."""
    sel = v >= c if up else v <= c
    vv, ww = v[sel], w[sel]
    order = np.argsort(vv if up else -vv, kind="stable")
    cum = np.cumsum(ww[order])
    k = int(np.searchsorted(cum, target * (1.0 - 1e-12), side="left"))
    if k >= cum.size:
        return math.inf if up else -math.inf
    return float(vv[order][k])


def _side_noisy(v, w, c, target, up, sigma):
    """As :func:`_side_exact` with each sample a Gaussian of ``sigma`` about its value."""
    base = ndtr((c - v) / sigma)

    def count(x):
        return float(np.dot(w, ndtr((x - v) / sigma) - base)) if up else float(np.dot(w, base - ndtr((x - v) / sigma)))

    span = (float(v.max()) - c if up else c - float(v.min())) + 12.0 * sigma
    span = max(span, 12.0 * sigma)
    far = c + span if up else c - span
    if count(far) < target:
        return math.inf if up else -math.inf
    a, b = (c, far) if up else (far, c)
    return float(optimize.brentq(lambda x: count(x) - target, a, b, xtol=1e-12 * max(1.0, abs(c)) + 1e-15, maxiter=200))


def _gather(v, w, sigma):
    """The samples on a grid of sigma / GRID_PER_SIGMA, their weights and their counts summed per bin (more than EXACT_SAMPLES
    samples); the counts are the plain sums of 120G.5.2 j)'s averages."""
    if v.size <= EXACT_SAMPLES:
        return v, w, np.ones(v.size)
    h = sigma / GRID_PER_SIGMA
    k = np.rint(v / h).astype(np.int64)
    k0 = int(k.min())
    sums = np.bincount(k - k0, weights=w)
    counts = np.bincount(k - k0)
    keep = np.flatnonzero(counts > 0)
    return (keep + k0) * h, sums[keep], counts[keep].astype(float)


class _GridCdf:
    """The weighted distribution with noise of samples gathered on a grid of spacing h (:func:`_gather`), as its cumulative
    distribution at the grid's half points: sum_k w_k Phi((x_j + h/2 - v_k) / sigma), exact there, read between them linearly (the
    distribution is smooth on that scale: sigma is :data:`GRID_PER_SIGMA` points). It answers each eye's two readings in constant
    time, so an eye centre's fixed point costs a few lookups."""

    def __init__(self, v, w, sigma):
        h = sigma / GRID_PER_SIGMA
        k = np.rint(v / h).astype(np.int64)
        pad = int(math.ceil(14.0 * GRID_PER_SIGMA))
        k0 = int(k.min()) - pad
        hist = np.bincount(k - k0, weights=w, minlength=int(k.max()) - k0 + pad + 1)
        m = np.arange(-pad, pad + 1)
        g = ndtr((m + 0.5) * h / sigma) - ndtr((m - 0.5) * h / sigma)
        dens = np.convolve(hist, g, mode="same")
        self.x = (np.arange(hist.size) + k0 + 0.5) * h          # the half points
        self.cdf = np.cumsum(dens)
        self.total = float(self.cdf[-1])

    def at(self, x):
        return float(np.interp(x, self.x, self.cdf, left=0.0, right=self.total))

    def where(self, level):
        """The voltage at which the distribution reaches ``level`` (linear between the half points); NaN beyond its total."""
        if level > self.total or level < 0:
            return math.nan
        j = int(np.searchsorted(self.cdf, level, side="left"))
        if j == 0:
            return float(self.x[0])
        c0, c1 = self.cdf[j - 1], self.cdf[j]
        return float(self.x[j - 1] + (self.x[j] - self.x[j - 1]) * ((level - c0) / (c1 - c0) if c1 > c0 else 0.0))

    def side(self, c, target, up):
        f = self.at(c)
        r = self.where(f + target) if up else self.where(f - target)
        return (math.inf if up else -math.inf) if math.isnan(r) else r


def _side(v, w, c, target, up, sigma, grid=None):
    if grid is not None:
        return grid.side(c, target, up)
    return _side_exact(v, w, c, target, up) if sigma == 0 else _side_noisy(v, w, c, target, up, sigma)


def _eye_centre(v, w, c0, target, sigma, tol, grid=None):
    """An eye's centre by 120E.4.2 step 4): the midpoint of where its two cumulative distributions, each counted from the centre
    outward (Equation (120G-8)), reach the probability. The centre the distributions are counted from is the one they give, so it is
    solved as a fixed point from ``c0``; returns (centre, top, bottom, iterations, converged)."""
    c = float(c0)
    top = bottom = math.nan
    for k in range(1, CENTRE_ITERATIONS + 1):
        top, bottom = _side(v, w, c, target, True, sigma, grid), _side(v, w, c, target, False, sigma, grid)
        if not (math.isfinite(top) and math.isfinite(bottom)):
            return c, top, bottom, k, False
        nc = 0.5 * (top + bottom)
        if abs(nc - c) <= tol:
            return nc, top, bottom, k, True
        c = nc
    return c, top, bottom, CENTRE_ITERATIONS, False


def _region_mean(v, n, lo, hi, sigma):
    """The plain mean of the eye diagram's values in (lo, hi] (Equation (120E-4)'s VM3 to VM0): of the samples themselves, or, with
    the Gaussian noise of step g), of the mixture of a Gaussian of ``sigma`` about each sample (``n`` samples at each value)."""
    if sigma == 0:
        sel = (v > lo) & (v <= hi)
        return float(np.dot(n[sel], v[sel]) / n[sel].sum()) if n[sel].sum() > 0 else math.nan
    a, b = (lo - v) / sigma, (hi - v) / sigma
    mass = ndtr(b) - ndtr(a)
    with np.errstate(over="ignore"):
        first = v * mass + sigma * (np.exp(-0.5 * a * a) - np.exp(-0.5 * b * b)) / math.sqrt(2.0 * math.pi)
    tot = float(np.dot(n, mass))
    return float(np.dot(n, first) / tot) if tot > 0 else math.nan


def eye_reading(values, offsets_ui, symbols, *, sigma_v=0.0, probability=PROBABILITY, sigma_r_ui=SIGMA_R_UI,
                window_ui=WINDOW_UI) -> EyeReading:
    """Eye height and VEC from samples about the sampling time: 120G.5.2 g) to j), by 120E.4.2 steps 4) to 6) and Equation (120E-4).

    For each eye (upper, middle, lower) the weighted cumulative distributions counted from its centre outward (Equations (120G-6) to
    (120G-10)) are read where they reach ``probability`` (1e-5, 120E.4.2 steps 4) to 6)); the eye's height is the distance between
    the two, its centre (VCupp, VCmid, VClow) the midpoint between them (120E.4.2 step 4)). Equation (120G-8) counts from the centre
    that the reading gives, so the centre is solved as a fixed point, from the midpoint of the adjacent symbols' mean values (a start
    only; an open eye's centre is reached in one step). The eye height is the least of the three (step i)). VEC is Equation (120E-4):
    20 log10 of the largest ratio of an eye's amplitude to its height, the amplitudes VM3 - VM2, VM2 - VM1 and VM1 - VM0 of the mean
    levels, each the plain mean of the eye diagram's values (with step g)'s noise) above VCupp, between VCmid and VCupp, between VClow
    and VCmid and below VClow, over the time interval t_s +- 0.05 UI (step j)).

    Parameters
    ----------
    values : array_like
        The equalized signal's samples, V.
    offsets_ui : array_like
        Each sample's offset from t_s, in UI; samples beyond +-``window_ui`` are not counted.
    symbols : array_like
        Each sample's symbol, 0 to 3 (the decision it belongs to): used only to start the centres.
    sigma_v : float, default 0
        The Gaussian noise each sample stands for (step g)).
    probability : float, default :data:`PROBABILITY`
    sigma_r_ui, window_ui : float
        Equation (120G-6)'s sigma_r and the time interval's half-width.

    Returns
    -------
    EyeReading

    Raises
    ------
    ValueError
        Arrays of different lengths; no sample within the window; a symbol with no sample there; a probability outside (0, 1/4).

    Examples
    --------
    Four levels 2/3 apart, every sample on its level: each eye is the level spacing.

    >>> lv = np.array([-1.0, -1 / 3, 1 / 3, 1.0])
    >>> s = np.tile([0, 1, 2, 3], 50)
    >>> r = eye_reading(lv[s], np.zeros(s.size), s)
    >>> round(r.eye_height_v, 12), round(r.vec_db, 9)
    (0.666666666667, 0.0)
    """
    v = np.asarray(values, dtype=float).ravel()
    x = np.asarray(offsets_ui, dtype=float).ravel()
    s = np.asarray(symbols).astype(int).ravel()
    if not (v.size == x.size == s.size):
        raise ValueError("values, offsets and symbols are one per sample")
    p = float(probability)
    if not 0 < p < 0.25:
        raise ValueError(f"the probability is above 0 and below 1/4, not {probability!r}")
    w = window_weights(x, sigma_r_ui, window_ui)
    inside = w > 0
    if not inside.any():
        raise ValueError(f"no sample within +-{window_ui} UI of t_s")
    v, w, s = v[inside], w[inside], s[inside]
    if not np.all(np.isfinite(v)):
        raise ValueError("the samples have NaN or infinite values")
    a = float(w.sum())
    missing = [k for k in range(4) if not np.any(s == k)]
    if missing:
        raise ValueError(f"no sample of symbol {missing} within the window: no level for it")
    start = np.array([v[s == k].mean() for k in range(4)])
    sig = float(sigma_v)
    if sig < 0 or not math.isfinite(sig):
        raise ValueError(f"sigma_v is finite and at least 0, not {sigma_v!r}")
    gv, gw, gn = (v, w, np.ones(v.size)) if sig == 0 else _gather(v, w, sig)
    target = p * a
    tol = CENTRE_TOLERANCE * max(float(np.max(np.abs(v))), sig, 1e-30)
    vc, tops, bottoms, steps = [], [], [], []
    grid = _GridCdf(gv, gw, sig) if sig > 0 and gv.size < v.size else None
    for c0 in 0.5 * (start[:-1] + start[1:]):
        c, t, b, k, ok = _eye_centre(gv, gw, c0, target, sig, tol, grid)
        vc.append(c)
        tops.append(t)
        bottoms.append(b)
        steps.append(k if ok else -k)
    edges = (-math.inf, *vc, math.inf)
    vm = np.array([_region_mean(gv, gn, edges[k], edges[k + 1], sig) for k in range(4)])
    av = np.diff(vm)
    heights = tuple(float(t - b) for t, b in zip(tops, bottoms))
    with np.errstate(divide="ignore", invalid="ignore"):
        ratios = [float(am / h) if h > 0 and math.isfinite(am) else math.inf for am, h in zip(av, heights)]
    vec = 20.0 * math.log10(max(ratios)) if all(math.isfinite(r) and r > 0 for r in ratios) else math.inf
    return EyeReading(float(min(heights)), vec, heights, tuple(float(c) for c in vc), tuple(float(x) for x in vm),
                      tuple(float(x) for x in av), tuple(tops), tuple(bottoms), sig, p, int(v.size), a, _READINGS, tuple(steps))


# ------------------------------------------------------------------ b) to j) at one combination

def _window_offsets(m, window_ui):
    """The sample offsets about t_s within the window: |d / M| <= window_ui."""
    k = int(math.floor(float(window_ui) * m + 1e-9))
    return np.arange(-k, k + 1)


class EyeSamples(NamedTuple):
    """The equalized samples about t_s at one combination, before the reading (:func:`eye_samples`): ``values`` (y_rx at the
    window's samples), ``offsets_ui``, ``symbols``; ``extra`` (an added signal's samples there, through the same filters, with no
    feedback of its own; None without one); ``t_s``, ``cursor_v``, ``taps``, ``pulse``, ``fit_offset``; ``sigma_n_v``;
    ``g_dc_db``, ``g_dc2_db``; ``samples_per_ui``. Scaling the measured signal by a scales ``values`` by a and leaves t_s and the
    normalized taps as they are (the filters and the fit are linear): :func:`read_samples` takes the scale."""

    g_dc_db: float
    g_dc2_db: float
    values: np.ndarray
    offsets_ui: np.ndarray
    symbols: np.ndarray
    extra: np.ndarray | None
    t_s: int
    cursor_v: float
    taps: np.ndarray
    pulse: np.ndarray
    fit_offset: np.ndarray
    sigma_n_v: float
    samples_per_ui: int


def eye_samples(capture: EyeCapture, receiver: EyeReceiver, g_dc_db, g_dc2_db, *, extra=None) -> EyeSamples:
    """Steps b) to f) of 120G.5.2 at one combination of the continuous-time filter's gains (the module's notes): y2, its linear fit
    pulse p2, t_s and b(n), y_rx at the samples within the window about t_s, and sigma_N.

    Parameters
    ----------
    capture : EyeCapture
        :func:`prepare_capture`'s.
    receiver : EyeReceiver
    g_dc_db, g_dc2_db : float
    extra : array_like, optional
        An added signal's y1 (:func:`follow_capture`): through the same filter and sampled at the same instants; its own fit pulse
        is not taken (an asynchronous crosstalk's averages out of the measured signal's fit).

    Raises
    ------
    ValueError
        No sampling phase found on the pulse (it never rises).
    """
    m, sym = capture.samples_per_ui, capture.symbols
    period = sym.size
    spec = np.fft.rfft(capture.y1) if capture.spectrum is None else capture.spectrum
    f = np.fft.rfftfreq(capture.y1.size, 1.0 / (m * receiver.baud_hz))
    hc = ctf_response(f, receiver.ctf, g_dc_db, g_dc2_db)
    y2 = np.fft.irfft(spec * hc, n=capture.y1.size)
    x = X.fit_amplitudes(sym, capture.es)
    fit = X.periodic_linear_fit(y2, x, m, receiver.n_p, receiver.d_p, min_samples_per_ui=receiver.min_samples_per_ui)
    p2 = fit.pulse
    b_max = np.asarray(receiver.b_max, dtype=float)
    b_min = np.asarray(receiver.b_min, dtype=float)
    b1 = (0.0, 0.0) if receiver.n_b == 0 else (float(b_min[0]), float(b_max[0]))
    sp = sample_point(p2, m, rule="mm", dfe_b1_min=b1[0], dfe_b1_max=b1[1], rise_fraction=0.01)
    if sp.cursor is None:
        raise ValueError("the linear fit pulse never rises through 1 % of its peak: no sampling phase (93A.1.6)")
    ts = int(sp.cursor)
    h0 = float(p2[ts])
    post = np.array([p2[ts + n * m] if ts + n * m < p2.size else 0.0 for n in range(1, receiver.n_b + 1)])
    taps = dfe_taps(post, h0, b_max, b_min).taps if receiver.n_b else np.zeros(0)
    j0, i0 = divmod(ts, m)
    n_sym = capture.repetitions * period
    base = ((np.arange(n_sym) - receiver.d_p + j0) * m + i0) % y2.size     # the sample of t_s for each decision s
    fb = np.zeros(n_sym)
    xs = np.resize(x, n_sym)
    for n, b in enumerate(taps, start=1):
        fb += b * h0 * np.roll(xs, n)                                     # x(s - n), cyclically over the capture
    d = _window_offsets(m, receiver.window_ui)
    idx = (base[:, None] + d[None, :]) % y2.size
    vals = (y2[idx] - fb[:, None]).ravel()
    offs = np.broadcast_to(d[None, :] / m, idx.shape).ravel().copy()
    syms = np.repeat(np.resize(sym, n_sym), d.size)
    ex = None
    if extra is not None:
        e = np.asarray(extra, dtype=float).ravel()
        if e.size != capture.y1.size:
            raise ValueError(f"the added signal has {e.size} samples, the capture {capture.y1.size}")
        ex = np.fft.irfft(np.fft.rfft(e) * hc, n=e.size)[idx].ravel()
    return EyeSamples(float(g_dc_db), float(g_dc2_db), vals, offs, syms, ex, ts, h0, np.asarray(taps, dtype=float), p2, fit.offset,
                      noise_sigma_v(receiver, g_dc_db, g_dc2_db), m)


def read_samples(samples: EyeSamples, receiver: EyeReceiver, *, scale=1.0, instrument_noise_v=0.0) -> EyeAtGains:
    """Steps g) to j) on :func:`eye_samples`' samples, the measured signal scaled by ``scale`` (its added signal not), with the
    Gaussian noise of sigma_N less the instrument's (``instrument_noise_v``, as :func:`eye_at_gains`)."""
    inst = float(instrument_noise_v)
    if inst < 0 or not math.isfinite(inst):
        raise ValueError(f"instrument_noise_v is finite and at least 0, not {instrument_noise_v!r}")
    a = float(scale)
    vals = a * samples.values if samples.extra is None else a * samples.values + samples.extra
    added = math.sqrt(max(samples.sigma_n_v ** 2 - inst ** 2, 0.0))
    reading = eye_reading(vals, samples.offsets_ui, samples.symbols, sigma_v=added, probability=receiver.probability,
                          sigma_r_ui=receiver.sigma_r_ui, window_ui=receiver.window_ui)
    return EyeAtGains(samples.g_dc_db, samples.g_dc2_db, reading, samples.t_s, a * samples.cursor_v, samples.taps, a * samples.pulse,
                      a * samples.fit_offset, samples.sigma_n_v, added, samples.samples_per_ui)


def eye_at_gains(capture: EyeCapture, receiver: EyeReceiver, g_dc_db, g_dc2_db, *, instrument_noise_v=0.0, extra=None) -> EyeAtGains:
    """Steps b) to j) of 120G.5.2 at one combination of the continuous-time filter's gains (the module's notes):
    :func:`eye_samples` then :func:`read_samples`.

    Parameters
    ----------
    capture : EyeCapture
        :func:`prepare_capture`'s.
    receiver : EyeReceiver
    g_dc_db, g_dc2_db : float
    instrument_noise_v : float, default 0
        The RMS noise the measurement instrument put in the capture (step g)): the noise added is
        sqrt(max(sigma_N^2 - instrument_noise_v^2, 0)).
    extra : array_like, optional
        An added signal's y1, as :func:`eye_samples`.

    Returns
    -------
    EyeAtGains

    Raises
    ------
    ValueError
        No sampling phase found on the pulse (it never rises); a negative instrument noise.
    """
    return read_samples(eye_samples(capture, receiver, g_dc_db, g_dc2_db, extra=extra), receiver, instrument_noise_v=instrument_noise_v)


def best_combination(results, eye_height_min_v) -> tuple[int, bool]:
    """The combination 120G.5.2 reports: the least VEC among those whose eye height meets the minimum (the first in the table's
    order on a tie); with none, the least VEC of all (LinkElf's reading). Returns its index and whether it meets the minimum.

    Examples
    --------
    >>> from collections import namedtuple
    >>> E = namedtuple("E", "eye_height_v vec_db")
    >>> best_combination([E(0.012, 11.0), E(0.020, 11.5), E(0.008, 10.0)], 0.010)
    (0, True)
    >>> best_combination([E(0.006, 13.0), E(0.008, 12.0)], 0.010)
    (1, False)
    """
    rs = list(results)
    if not rs:
        raise ValueError("no combination to choose from")
    ok = [i for i, r in enumerate(rs) if r.eye_height_v >= float(eye_height_min_v)]
    pool = ok or list(range(len(rs)))
    i = min(pool, key=lambda k: (rs[k].vec_db, k))
    return i, bool(ok)


def eye_opening(waveform, symbols, samples_per_ui, receiver: EyeReceiver, *, filtered=False, instrument_noise_v=0.0,
                gains=None, channel=None, extra=None) -> EyeOpening:
    """Eye height and VEC of a captured PRBS13Q waveform by 120G.5.2 (the module's notes).

    Parameters
    ----------
    waveform : array_like
        Whole repetitions of the pattern at the test point (for TP4, after the reference host channel).
    symbols : array_like
        One period of the pattern, 0 to 3.
    samples_per_ui : int
    receiver : EyeReceiver
        The test point's reference receiver (:func:`linkelf.profiles.c2m.eye_receiver`).
    filtered : bool, default False
        The waveform is already through the receiver noise filter.
    instrument_noise_v : float, default 0
        As :func:`eye_at_gains`.
    gains : sequence of (float, float), optional
        The combinations to try; default the receiver's. Each must be one of the receiver's.
    channel : callable, optional
        A response the capture is first convolved with (:func:`prepare_capture`).
    extra : array_like, optional
        An added signal at the test point (a crosstalk), sample by sample with ``waveform``: taken as the capture is
        (:func:`follow_capture`) and added after the fit (:func:`eye_samples`).

    Returns
    -------
    EyeOpening

    Raises
    ------
    ValueError
        A combination the receiver does not permit; as :func:`prepare_capture` and :func:`eye_at_gains`.
    """
    allowed = tuple((float(a), float(b)) for a, b in receiver.gains)
    pairs = allowed if gains is None else tuple((float(a), float(b)) for a, b in gains)
    bad = [g for g in pairs if g not in allowed]
    if bad:
        raise ValueError(f"the combinations {bad} are not among the {receiver.test_point or 'receiver'}'s permitted (g_DC, g_DC2)")
    if not pairs:
        raise ValueError("no combination of the continuous-time filter's gains to try")
    cap = prepare_capture(waveform, symbols, samples_per_ui, receiver, filtered=filtered, channel=channel)
    ex = None if extra is None else follow_capture(extra, cap, receiver, samples_per_ui=samples_per_ui, filtered=filtered, channel=channel)
    results = tuple(eye_at_gains(cap, receiver, a, b, instrument_noise_v=instrument_noise_v, extra=ex) for a, b in pairs)
    i, ok = best_combination(results, receiver.eye_height_min_v)
    rule = (f"the least VEC among the combinations whose eye height is at least {receiver.eye_height_min_v * 1e3:g} mV (120G.5.2)"
            if ok else f"no combination's eye height reaches {receiver.eye_height_min_v * 1e3:g} mV: the least VEC of all (a reading)")
    return EyeOpening(results[i], results, ok, rule, cap, receiver)


# ------------------------------------------------------------------ the independent form

def statistical_eye_reading(at: EyeAtGains, es, *, n_levels=4, bin_v=None, probability=None, sigma_r_ui=SIGMA_R_UI,
                            window_ui=WINDOW_UI, span_ui=None) -> EyeReading:
    """The eye reading of an equalized pulse with independent, equally likely symbols: the statistical form of
    :func:`eye_reading`, a check of it (the module's notes).

    At each offset d of the window about t_s, each level k's samples are a_k p2(t_s + d) + c(d) + the residual interference, the
    sum over the other cursors j of a_j (p2(t_s + d + j M) - [1 <= j <= N_b] b(j) p2(t_s)) with a_j independent and equally likely
    (93A-39, :func:`~linkelf.core.operators.distributions.pdf_peak_distortion`), plus the Gaussian noise of ``at``. The levels'
    means and eye centres are read as :func:`eye_reading` reads them, and each eye's cumulative distribution from its centre is the
    sum over offsets (weighted by w) and levels (each a quarter) of the levels' distributions.

    Parameters
    ----------
    at : EyeAtGains
        The pulse, sampling phase, taps and noise of one combination.
    es : float
        The fit's inner amplitude (the levels are -1, -ES, ES, 1).
    n_levels : int, default 4
    bin_v : float, optional
        The grid; default a 1/4000 of the cursor.
    probability : float, optional
        Default the reading's.
    span_ui : int, optional
        The cursors taken after t_s; default the whole pulse.

    Returns
    -------
    EyeReading
    """
    m = at.samples_per_ui
    p2, ts, h0 = np.asarray(at.pulse, dtype=float), at.t_s, at.cursor_v
    lv = np.array([-1.0, -float(es), float(es), 1.0])
    p = at.reading.probability if probability is None else float(probability)
    h = abs(h0) / 4000.0 if bin_v is None else float(bin_v)
    d = _window_offsets(m, window_ui)
    wts = window_weights(d / m, sigma_r_ui, window_ui)
    off = np.asarray(at.fit_offset, dtype=float)
    noise = pdf_gaussian(at.sigma_added_v, 12.0, h) if at.sigma_added_v > 0 else None
    per = []                                              # (weight, main, offset, isi pdf with noise)
    for dd, w in zip(d, wts):
        t = ts + int(dd)
        idx = np.arange(t % m, p2.size, m)                # every UI-spaced sample of the pulse through t
        cur = p2[idx].copy()
        k0 = int(np.flatnonzero(idx == t)[0])
        main = float(cur[k0])
        for n, b in enumerate(at.taps, start=1):
            if k0 + n < cur.size:
                cur[k0 + n] -= b * h0
        others = np.delete(cur, k0)
        if span_ui is not None:
            keep = np.r_[np.arange(0, k0), np.arange(k0, min(k0 + int(span_ui), others.size))]
            others = others[keep]
        pdf = pdf_peak_distortion(others, n_levels, h, levels=lv)
        if noise is not None:
            pdf = pdf_convolve(pdf, noise)
        per.append((float(w), main, float(off[t % m]), pdf))
    total = sum(w for w, *_ in per)
    # every (offset, level) distribution as sorted voltages with their weighted probabilities (the distributions') and their plain
    # ones (each offset alike: the mean levels'), pooled
    xs = np.concatenate([pdf.x_v + a * main + c for _, main, c, pdf in per for a in lv])
    ps = np.concatenate([pdf.y * (w / (n_levels * total)) for w, _, _, pdf in per for _ in lv])
    pl = np.concatenate([pdf.y / (n_levels * len(per)) for _, _, _, pdf in per for _ in lv])
    order = np.argsort(xs, kind="stable")
    xs, ps, pl = xs[order], ps[order], pl[order]
    cum = np.cumsum(ps)

    def mass_below(v, inclusive):                         # the probability of the voltages below v (or at most v)
        k = int(np.searchsorted(xs, v, side="right" if inclusive else "left"))
        return float(cum[k - 1]) if k else 0.0

    def sides(c):
        at_c_below, at_c_upto = mass_below(c, False), mass_below(c, True)
        k = int(np.searchsorted(cum, at_c_below + p * (1.0 - 1e-12), side="left"))     # from c up: [c, v] reaches p
        top = float(xs[k]) if k < xs.size else math.inf
        k = int(np.searchsorted(cum, at_c_upto - p * (1.0 - 1e-12), side="right"))     # from c down: [v, c] reaches p
        return top, (float(xs[k]) if at_c_upto - p >= 0 else -math.inf)

    # the start: the midpoints of the levels' means; then each centre the midpoint of what it gives (120E.4.2 step 4))
    start = np.array([np.mean([a * main + c + float(np.dot(pdf.x_v, pdf.y)) for _, main, c, pdf in per]) for a in lv])
    tol = CENTRE_TOLERANCE * max(float(np.max(np.abs(xs))), 1e-30)
    vc, tops, bottoms, steps = [], [], [], []
    for c in 0.5 * (start[:-1] + start[1:]):
        k, ok = 0, False
        for k in range(1, CENTRE_ITERATIONS + 1):
            t, bt = sides(c)
            if not (math.isfinite(t) and math.isfinite(bt)):
                break
            nc = 0.5 * (t + bt)
            if abs(nc - c) <= tol:
                c, ok = nc, True
                break
            c = nc
        vc.append(float(c))
        tops.append(t)
        bottoms.append(bt)
        steps.append(k if ok else -k)
    edges = (-math.inf, *vc, math.inf)
    vm = []
    for j in range(4):
        sel = (xs > edges[j]) & (xs <= edges[j + 1])
        vm.append(float(np.dot(xs[sel], pl[sel]) / pl[sel].sum()) if pl[sel].sum() > 0 else math.nan)
    vm = np.array(vm)
    av = np.diff(vm)
    heights = tuple(float(t - b) for t, b in zip(tops, bottoms))
    ratios = [float(am / hh) if hh > 0 and math.isfinite(am) else math.inf for am, hh in zip(av, heights)]
    vec = 20.0 * math.log10(max(ratios)) if all(math.isfinite(r) for r in ratios) else math.inf
    return EyeReading(float(min(heights)), vec, heights, tuple(vc), tuple(float(x) for x in vm),
                      tuple(float(x) for x in av), tuple(tops), tuple(bottoms), at.sigma_added_v, p, len(per), float(total),
                      _READINGS + ("the statistical form: independent, equally likely symbols (93A-39) in place of the pattern",),
                      tuple(steps))
