"""A PLL's output phase noise from its parts: the reference, the oscillator, the loop and the loop's own noise.

A phase-locked loop multiplies a reference clock at f_ref by N into an oscillator's clock at f_out = N f_ref. Its output phase
noise is each source's own noise through the loop's transfer from that source, added in power (the sources are independent):

- **the reference** (a :class:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile` with ``point="reference"`` at f_ref): through
  N H(f), so N^2 times its level inside the loop's band, low-passed above it;
- **the oscillator** (a VCO's or a DCO's free-running profile, ``point="oscillator"`` at f_out, any supplier or the power-law form
  :meth:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile.from_power_law`): through the error transfer 1 - H(f), high-passed;
- **the loop's own noise**: a charge pump's current noise and the filter resistor's thermal noise (:class:`ChargePumpLoop`), a
  time-to-digital converter's quantization or a bang-bang detector's own noise, and the DCO word's quantization, truncated or
  dithered by a delta-sigma (:class:`DigitalLoop`), the divider's jitter and, for a fractional N, its delta-sigma modulator's
  quantization (both kinds);
- **the oscillator's supply** (:class:`VcoPushing`): a supply's noise and tones times the oscillator's pushing K_vdd in Hz/V,
  integrated to phase and high-passed by the loop. The supply is a :class:`~linkelf.core.noise.supply.SupplyNoise` referenced, not
  copied: where it also moves the clock path's buffers, the two add coherently (:meth:`PllNoise.supply_couplings`).

The result (:func:`pll_noise`, a :class:`PllNoise`) is the output's profile, ``point="output"`` at f_out, tabulated densely enough
that its segments carry the loop's peaking, with each source's contribution kept apart; the closed-loop and error transfers, the
bandwidth and the peaking; each source's integrated jitter and its share over a band (:meth:`PllNoise.breakdown`, as the lecture
below tabulates them); and the random jitter left after a tracking high-pass over a stated band, the spurs apart as tones
(:meth:`PllNoise.tracked_jitter`). The profile goes where any output profile goes: its
:meth:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile.timing_source` and
:meth:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile.spur_jitter` for a block, or a clock recovery's reference clock.

**Conventions.** The package's (:mod:`linkelf.core.noise.phase_noise`): L(f) = S_phi(f) / 2 with S_phi one-sided, so L is the
two-sided density of the phase and a variance over a band is 2 times the integral of L. A white sequence of variance sigma^2
updated once per period T, held, has the two-sided density sigma^2 T: so the formulas below give L directly. A phase of a clock at
f_0 is a time phi / (2 pi f_0), and a time t is t f_baud UI at a symbol rate: a half-rate clock (f_0 = f_baud / 2) has sigma_UI =
sigma_phi / pi, a quarter-rate one (f_0 = f_baud / 4) 2 sigma_phi / pi, whichever clock the PLL's profile is read on.

**The loops.**

- :class:`ChargePumpLoop`, type II: a phase-frequency detector and charge pump of gain I_cp / (2 pi) A/rad, a passive filter
  Z(s) (R in series with C1, optionally shunted by C2, which makes the loop third order) and a VCO of K_vco Hz/V, so the open loop
  is G(s) = I_cp K_vco Z(s) / (N s). With C2 = 0 it is the textbook second-order loop, w_n^2 = I_cp K_vco / (N C1) (K_vco in Hz/V)
  and zeta = w_n R C1 / 2 (F. M. Gardner, *Phaselock Techniques*, 3rd ed., Wiley, 2005, chapters 2 and 9). Continuous time: the
  detector's sampling is left out, which holds while the bandwidth is below about a tenth of f_ref; :func:`pll_noise` warns
  above that (:class:`PllModelWarning`). The detector acts once per reference period, so the loop is a sampled loop, and
  :func:`pll_noise` refuses one that is not stable as such (:meth:`ChargePumpLoop.is_stable`). Its sampled form, derived
  here: each period the detector's error e (reference radians) puts a charge I_cp e T / (2 pi) into the filter at the
  period's start, and the divided output's phase k periods later has moved by (K_vco I_cp T / N) w(kT) per radian of e, w(t)
  the filter's voltage integrated over time after a unit charge, w(t) = (t + (tau_z - tau_p)(1 - exp(-t / tau_p))) / C_t
  (tau_z = R C1, tau_p = R C1 C2 / C_t, C_t = C1 + C2). Its z-transform from k = 1 closes the loop: with C2 = 0 the
  characteristic is z^2 - (2 - a - b^2) z + (1 - a), a = 2 zeta w_n T and b = w_n T, which by Jury's test is stable while
  b^2 + 4 zeta b < 4, that is w_n^2 < w_ref^2 / (pi (R C1 w_ref + pi)) with w_ref = 2 pi f_ref (Gardner's limit: F. M.
  Gardner, "Charge-pump phase-lock loops", IEEE Trans. Commun. 28(11), 1980); with C2 a cubic, whose roots are taken. The
  derivation is checked in a test by a time-step loop whose pump's charge goes through the filter
  each period.
- :class:`DigitalLoop`, the lecture's (S. Palermo, ECEN 620 lecture 9, "Digital PLLs", Texas A&M University; after C.-M. Hsu's
  MIT thesis, 2008): a detector of gain K_d codes per second of timing error (a TDC, 1 / Delta; a bang-bang detector, sqrt(2 /
  pi) TD / sigma), a proportional-integral filter alpha + beta / (1 - z^-1) clocked at f_ref, and a DCO of Delta_f_L Hz per LSB,
  so the open loop is G(f) = K_d T Delta_f_L C(f) / (j 2 pi f N), z = exp(j 2 pi f T). The word reaches the DCO through a hold:
  ``hold="zoh"`` (the default) a zero-order hold, T sinc(f T) exp(-j pi f T), which keeps the half period of delay and has no
  images at multiples of f_ref; ``hold="gain"`` the lecture's pure gain T, kept so its numbers reproduce. The filter's integral
  path through the hold is written in closed form, beta / (j 2 pi f T), finite at every multiple of f_ref (the accumulator's 1 /
  (1 - z^-1) times the hold is exactly that). The pure gain keeps the accumulator's poles at every multiple of f_ref, where its
  H returns to 1: with beta > 0 it describes the loop below f_ref / 2 only, so such a loop's table stops at f_ref / 2 and a band
  beyond it is refused. Both holds are continuous-time approximations of the loop sampled at f_ref, close well inside f_ref / 2:
  on the lecture's loop with the zero-order hold, the reference's |H| is within 0.12 dB of the sampled loop's (read at the
  reference's edges) at 10 MHz, 1.1 dB below it at 30 MHz and 8 dB below at f_ref / 2, where it is 29 dB down. A latency of D
  reference periods multiplies G by z^-D. The design by a charge-pump analogy (V. Kratyuk,
  P. K. Hanumolu, U.-K. Moon, K. Mayaram, "A design procedure for all-digital phase-locked loops based on a charge-pump
  phase-locked-loop analogy", IEEE TCAS-II 54(3), 2007) is :meth:`DigitalLoop.from_unity_gain`.

**Each source's output density**, with H = G / (1 + G), E = 1 - H, T = 1 / f_ref and f_out = N f_ref:

- reference: N^2 |H|^2 L_ref(f); oscillator: |E|^2 L_osc(f);
- a white timing error of variance sigma^2 per reference period at the detector (a TDC's Delta^2 / 12, a bang-bang detector's own
  noise, the divider's jitter): (2 pi f_out)^2 sigma^2 T |H|^2, so (2 pi N)^2 Delta^2 / (12 T) in band for a TDC; a gated ring
  oscillator TDC shapes it by |1 - z^-1|^2;
- a fractional N's delta-sigma modulator of order m, 2 or 3 (a MASH, its last stage's quantization uniform of variance 1/12 VCO
  cycles^2): the divider's phase error in cycles is (1 - z^-1)^(m - 1) times it, so (2 pi)^2 (T / 12) |2 sin(pi f T)|^(2 (m - 1))
  |H|^2. That white, uniform error needs a busy modulator: a fraction with many significant bits (a ratio of small integers,
  1/2 or 1/4, repeats in a few periods) and wide accumulators, or a dither of one least significant bit in the first stage; where
  the sequence repeats, its error is a set of spurs, which this model does not give. A first-order modulator on a constant
  fraction always repeats (its error is periodic, at multiples of the fraction times f_ref), so order 1 is refused;
- the DCO word's quantization, of variance 1/12 LSB^2 per update at f_d (f_ref unless stated), shaped by a delta-sigma of order m
  by |2 sin(pi f / f_d)|^(2 m): a frequency error of Delta_f_L per LSB held, integrated to phase,
  Delta_f_L^2 T_d S_q(f) sinc^2(f T_d) / f^2 |E|^2 (no sinc for ``hold="gain"``); with m = 0 this is the lecture's
  (T / 12) (Delta_f_L / f)^2 |E|^2. As for the divider, the shaped white error needs the word's fraction to be busy, which a
  loop's word is where its detector's noise moves it by more than an LSB from one update to the next;
- a charge pump's current noise S_i (one-sided A^2/Hz, time-averaged: a pump on for a share of each period gives that share of
  its on-state density): (2 pi N / I_cp)^2 |H|^2 S_i / 2;
- the filter resistor's 4 k T R (one-sided V^2/Hz), at the VCO's control through (C1 / C_t) / (1 + s / w_p) when C2 is there
  (w_p = C_t / (R C1 C2), C_t = C1 + C2): (K_vco / f)^2 |that|^2 |E|^2 4 k T R / 2;
- the oscillator's supply pushing (one-sided S_v on its rail): (K_vdd / f)^2 |E|^2 S_v / 2, and each supply tone of A V at f a spur
  of peak phase K_vdd A |E(f)| / f.

A spur of P dBc is a peak phase 2 * 10^(P / 20) rad (:class:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile`); a reference spur
leaves at N |H| times its peak phase, an oscillator's at |E| times. Two spurs that land on one offset are added as amplitudes,
the larger peak.

**The bang-bang detector.** A sign detector's gain is set by the jitter at its input: linearized, K = sqrt(2 / pi) TD / sigma for
a Gaussian jitter of RMS sigma and a transition density TD (1 in a PLL, where every reference edge is compared), and its output's
remainder is a noise of variance TD - 2 TD^2 / pi, referred to its input (pi / (2 TD) - 1) sigma^2 (A. Da Dalt, "Linearized
analysis of a digital bang-bang PLL and its validity limits applied to jitter transfer and jitter generation", IEEE TCAS-I 55(11),
2008; the lecture states the gain). sigma is the jitter between the reference's edges and the divided output's, which depends
on K: :func:`pll_noise` solves the two together, the reference integrated to f_ref / 2, the oscillator's terms to f_out / 2 and
the sampled terms over the reference's Nyquist band. The linearization does not hold where the loop's limit cycle dominates (a
loop with little noise at the detector), which this module does not model. It also takes the remainder as white, which holds
where the jitter at the detector changes from one reference edge to the next. Where that jitter is correlated over many edges
(the loop's own wander inside its band), the remainder is not white: for a Gaussian jitter of correlation rho_k between edges
k apart, the sign's autocorrelation is (2 / pi) asin(rho_k) (the arcsine law), so the remainder's is (2 / pi) (asin(rho_k) -
rho_k) against its variance 1 - 2 / pi, and its density inside the band is higher than white. :func:`pll_noise` computes the
lag-1 correlation of the jitter at the detector from the model's own spectrum (:attr:`PllNoise.detector_correlation`) and warns
above :data:`BANG_BANG_CORRELATION_LIMIT` (0.3). For a correlation that fell geometrically with the lag, the remainder's
in-band density would be only 0.07 dB above white at 0.3 and 0.4 dB at 0.5; a loop's wander falls slower, and time-step
loops read more. Time-step loops in a test's setting (five loops with a transition density of 1,
alpha 0.02 to 0.1, three integral gains and two oscillators, and one with a transition density of 0.5; the reference's level
swept; 2^20 periods each; the
jitter over 10 kHz to 10 MHz within 2 % of the model's up to 0.32 and within 12 % beyond; and the model's lag-1 correlation
within 0.023 of each run's own (0.042 at a transition density of 0.5). The
limit is where the worst band stays within 1 dB. One loop, its detector's jitter 0.83 correlated from one edge to the next,
read its remainder 9 to 13 dB above the white level from 20 kHz to 600 kHz and its output up to 8 dB above the model at
30 kHz; its jitter at the detector was 7.9 % above the model's, and its output's over 10 kHz to 10 MHz (most of it near the
bandwidth) 8.3 % above. Taking the remainder by the arcsine law is a later step. Apart from the correlation, a loop with a
sharp peak (a transition density of 0.25 and a small proportional gain: 26 dB of peaking) read its two bands about the peak
1.9 to 2.9 dB below and 3.0 to 3.3 dB above the model over three seeds, its peak's frequency moved by the linear gain's small
error, with its jitter within 5 %; a bang-bang loop whose peaking passes :data:`BANG_BANG_PEAKING_LIMIT_DB` warns of it.

**The reference's sampling.** The detector samples the reference's phase once per period, so the reference's noise above
f_ref / 2 folds into the band. The model takes the reference's density as given, unfolded, as the textbook loop does: that
holds where the reference's noise above f_ref / 2 is small against its noise in band. A white floor that reaches a noise
bandwidth B_n beyond f_ref / 2 (a reference buffer's, an input's broadband noise) reaches the band about 2 B_n / f_ref times its
level: give the reference's profile as the density at the detector, with that folding, where it matters. Recorded (the PLL article's finding 7): in time-step runs of the two loops above 20 MHz, up to f_ref / 2, the output read above the model,
by about 1.8 dB for the digital loop and 1.4 dB for the charge-pump loop; whether the reference's folding or the continuous-time
model (its hold's approximation near f_ref / 2) causes it is not separated.

**What is left out.** A charge pump's current mismatch, leakage and their reference spurs; a TDC's range, nonlinearity and its
limit cycles near lock with a coarse resolution (:class:`Tdc`); a delta-sigma's spurs where its input is not busy; cycle slips
and lock: a time-step PLL is a later step. The noise is linear, stationary and per source independent.

**Timing only.** The results are phase-noise profiles, spectra and jitter in UI: nothing here becomes a voltage (the statistical
engine turns timing into voltage once, at the slicer, and the time domain never does: it moves the sampling instant). No engine
imports this module.
"""

from __future__ import annotations

import hashlib
import math
import warnings
from dataclasses import dataclass, field
from typing import Callable, NamedTuple

import numpy as np

from linkelf.core import constants
from linkelf.core.noise.jitter import PeriodicJitter
from linkelf.core.noise.phase_noise import PhaseNoiseProfile
from linkelf.core.noise.supply import Rail, SupplyCoupling, SupplyNoise
from linkelf.warn import LinkElfWarning

__all__ = ["BOLTZMANN", "HOLDS", "BANG_BANG_CORRELATION_LIMIT", "BANG_BANG_PEAKING_LIMIT_DB", "CONTINUOUS_BANDWIDTH_SHARE", "PllModelWarning", "Tdc",
           "BangBangDetector", "ChargePumpLoop", "DigitalLoop", "VcoPushing", "PllNoise", "JitterBreakdown", "TrackedJitter",
           "pll_noise", "bang_bang_gain", "sigma_delta_ntf_power"]

#: Boltzmann's constant, J/K (exact since the 2019 SI)
BOLTZMANN = constants.BOLTZMANN_J_PER_K
#: how a digital loop's word reaches its oscillator: a zero-order hold, or the lecture's pure gain T
HOLDS = ("zoh", "gain")
#: the lag-1 correlation of a bang-bang detector's input jitter above which :func:`pll_noise` warns that the detector's
#: remainder is not white (module notes)
BANG_BANG_CORRELATION_LIMIT = 0.3
#: a bang-bang loop's peaking (dB) above which :func:`pll_noise` warns that the model may misplace its peak (the
#: PLL article's finding 5): a loop of 26 dB at a transition density of 0.25 read 1.9 to 3.3 dB off the model about its peak with
#: its correlation under :data:`BANG_BANG_CORRELATION_LIMIT`, the time-step loops of 11.4 dB within 1 dB;
#: the limit between them is a choice, not measured
BANG_BANG_PEAKING_LIMIT_DB = 20.0
#: the share of f_ref above which a charge-pump loop's -3 dB bandwidth makes :func:`pll_noise` warn that the continuous-time
#: model leaves out the detector's sampling
CONTINUOUS_BANDWIDTH_SHARE = 0.1
#: the floor a contribution's tabulated level is held at where the source is exactly 0 (a null of a delta-sigma's shaping)
_FLOOR_L = 1e-30
#: points per decade of the integrals over a band (trapezoid in log frequency)
_INTEGRAL_PPD = 2000
#: below a band's lowest point a density is taken as the power law it follows over the two decades under that point: the
#: largest change of its log-log slope between the two decades that counts as one power law, and how many times the point
#: is moved down by 100 to find one
_TAIL_SLOPE_TOL = 0.01
_TAIL_TRIES = 8


class PllModelWarning(LinkElfWarning):
    """A PLL's model asked where it does not hold well: a charge-pump loop's bandwidth above a tenth of f_ref (the detector's
    sampling, which the continuous-time model leaves out), or a bang-bang detector whose input jitter is correlated from one
    reference edge to the next beyond :data:`BANG_BANG_CORRELATION_LIMIT` (its remainder is then not white)."""


# ------------------------------------------------------------------ small pieces

def sigma_delta_ntf_power(f_hz, rate_hz: float, order: int) -> np.ndarray:
    """|1 - z^-1|^(2 order) at z = exp(j 2 pi f / rate), the power shaping of a delta-sigma modulator's noise transfer.

    (2 sin(pi f / rate))^(2 order): 0 at 0 Hz and at every multiple of the rate, 4^order at half the rate. Divided by 12 it is the
    shaped quantization density of a modulator whose quantizer's error is uniform over one step: sin^2(pi f T) / 3 for a first
    order (the lecture's slide 32).

    Parameters
    ----------
    f_hz : array_like
    rate_hz : float
        The modulator's clock.
    order : int
        0 (no shaping: 1 everywhere) to 3.

    Examples
    --------
    >>> T = 1 / 156.25e6
    >>> f = np.array([1e6, 0.25 / T, 0.5 / T])
    >>> np.allclose(sigma_delta_ntf_power(f, 1 / T, 1) / 12, np.sin(np.pi * f * T) ** 2 / 3)
    True
    """
    if order not in (0, 1, 2, 3):
        raise ValueError(f"a delta-sigma's order is 0 to 3, not {order!r}")
    if not rate_hz > 0:
        raise ValueError("a modulator's rate is positive")
    return (2.0 * np.sin(np.pi * np.asarray(f_hz, dtype=float) / float(rate_hz))) ** (2 * order)


def bang_bang_gain(*, rms_s: float | None = None, pp_s: float | None = None, transition_density: float = 1.0) -> float:
    """A bang-bang (sign) detector's linearized gain, output +-1, per second of timing error at its input.

    The mean output is the sign convolved with the jitter's density, so its slope at 0 is twice that density at 0 times the
    transition density TD: sqrt(2 / pi) TD / sigma for a Gaussian jitter of RMS sigma, 2 TD / J_pp for a uniform one of peak to
    peak J_pp (the lecture's slide 50).

    Parameters
    ----------
    rms_s : float, optional
        A Gaussian jitter's RMS.
    pp_s : float, optional
        A uniform jitter's peak to peak. Give one of the two.
    transition_density : float, default 1
        The share of comparisons that see an edge: 1 in a PLL, about 1/2 on random data.

    Examples
    --------
    >>> round(bang_bang_gain(rms_s=1.0), 12) == round(math.sqrt(2 / math.pi), 12)
    True
    >>> bang_bang_gain(pp_s=0.5, transition_density=0.5)
    2.0
    """
    if (rms_s is None) == (pp_s is None):
        raise ValueError("give the jitter at the detector as rms_s (Gaussian) or pp_s (uniform), one of them")
    if not 0 < transition_density <= 1:
        raise ValueError("a transition density is in (0, 1]")
    if rms_s is not None:
        if not rms_s > 0:
            raise ValueError("a bang-bang detector's gain needs jitter at its input: rms_s > 0")
        return math.sqrt(2.0 / math.pi) * transition_density / float(rms_s)
    if not pp_s > 0:
        raise ValueError("pp_s > 0")
    return 2.0 * transition_density / float(pp_s)


def _check_positive(name: str, value) -> float:
    v = float(value)
    if not (math.isfinite(v) and v > 0):
        raise ValueError(f"{name} is positive and finite, not {value!r}")
    return v


def _check_non_negative(name: str, value) -> float:
    v = float(value)
    if not (math.isfinite(v) and v >= 0):
        raise ValueError(f"{name} is 0 or positive and finite, not {value!r}")
    return v


def _check_divider(n, sigma_delta_order) -> tuple:
    n = _check_positive("the divider ratio n", n)
    if sigma_delta_order == 1:
        raise ValueError("a first-order delta-sigma divider on a constant fraction repeats a short sequence: its error is a set "
                         "of spurs at multiples of the fraction times f_ref, not the white floor this model takes; give a MASH "
                         "of order 2 or 3 (sigma_delta_order 2 or 3)")
    if sigma_delta_order not in (0, 2, 3):
        raise ValueError(f"sigma_delta_order is 0 (an integer divider), 2 or 3, not {sigma_delta_order!r}")
    if sigma_delta_order == 0 and abs(n - round(n)) > 1e-9 * n:
        raise ValueError(f"a fractional n ({n!r}) needs a delta-sigma modulator: give sigma_delta_order 2 or 3")
    if n < 1:
        raise ValueError("the divider ratio n is 1 or more")
    return n, int(sigma_delta_order)


def _l_from_one_sided(s_phi):
    """L(f) from a one-sided phase density: L = S_phi / 2."""
    return 0.5 * s_phi


# ------------------------------------------------------------------ the detectors and the loops

@dataclass(frozen=True)
class Tdc:
    """A time-to-digital converter: the digital loop's detector, of gain 1 / Delta codes per second.

    Parameters
    ----------
    resolution_s : float
        Delta, its least significant bit in seconds. Its quantization is taken as white, of variance Delta^2 / 12 per
        conversion: that needs the error to move by more than a step from one conversion to the next (the lecture's slide 25).
    noise_shaping_order : int, default 0
        0 for a flash or Vernier TDC (white), 1 for a gated ring oscillator's, whose leftover error carries to the next
        conversion and shapes the quantization by |1 - z^-1|^2 (the lecture's slides 41 and 42). The carried residue is
        taken as white and uniform too, which needs the time the ring accumulates to be busy: a time-step loop whose ring
        counted the accumulated time with a 50 ps resolution and no noise at its input but the DCO word's read its in-band
        level 13 dB above this model (the limit cycle near lock that the module leaves out), while with a 10 ps ring and the
        reference's and the oscillator's noise every band from 30 kHz to f_ref / 4 was within 1 dB.
    """

    resolution_s: float
    noise_shaping_order: int = 0

    def __post_init__(self):
        object.__setattr__(self, "resolution_s", _check_positive("a TDC's resolution_s", self.resolution_s))
        if self.noise_shaping_order not in (0, 1):
            raise ValueError("a TDC's noise_shaping_order is 0 (white) or 1 (a gated ring oscillator's)")


@dataclass(frozen=True)
class BangBangDetector:
    """A bang-bang (sign) phase detector: the digital loop's detector, its gain set by the jitter at its input
    (:func:`bang_bang_gain`), which :func:`pll_noise` solves for.

    Parameters
    ----------
    transition_density : float, default 1
        1 in a PLL: every reference edge is compared.
    """

    transition_density: float = 1.0

    def __post_init__(self):
        if not 0 < self.transition_density <= 1:
            raise ValueError("a transition density is in (0, 1]")


@dataclass(frozen=True)
class ChargePumpLoop:
    """A type-II charge-pump PLL: a phase-frequency detector and charge pump, a passive filter, a VCO and a divider.

    Parameters
    ----------
    f_ref_hz : float
        The reference's frequency, the detector's rate.
    n : float
        The divider ratio: f_out = n f_ref. An integer, or a fractional n with a delta-sigma modulator (``sigma_delta_order``).
    i_cp_a : float
        The charge pump's current I_cp: the detector's gain is I_cp / (2 pi) A/rad.
    r_ohm, c1_f : float
        The filter's series R and C1.
    k_vco_hz_per_v : float
        The VCO's gain, Hz/V.
    c2_f : float, default 0
        A shunt C2 across the R-C1 branch (a third-order loop); 0 for none.
    i_cp_noise_a2_hz : float, default 0
        The charge pump's output current noise, one-sided, white, A^2/Hz, time-averaged over the reference period: a pump that
        conducts for a share of each period (its reset pulse, the error's pulse) gives that share of its on-state density.
    temperature_k : float, default 300
        For the resistor's thermal noise 4 k T R; 0 for none. On by default: past the loop's bandwidth the resistor's noise, through
        the VCO's gain, can lie above the VCO's own (give 0 to compose a PLL from its parts' profiles alone).
    divider_jitter_s : float, default 0
        The divider's own jitter, RMS per output edge, white.
    sigma_delta_order : int, default 0
        A fractional n's modulator order, a MASH of 2 or 3 stages; 0 for an integer divider. Order 1 is refused (module
        notes).

    Examples
    --------
    >>> loop = ChargePumpLoop(156.25e6, 170, 1e-3, 100.0, 1e-9, 2e9)
    >>> round(loop.natural_hz / 1e6, 4), round(loop.damping, 4)
    (0.5459, 0.1715)
    """

    f_ref_hz: float
    n: float
    i_cp_a: float
    r_ohm: float
    c1_f: float
    k_vco_hz_per_v: float
    c2_f: float = 0.0
    i_cp_noise_a2_hz: float = 0.0
    temperature_k: float = 300.0
    divider_jitter_s: float = 0.0
    sigma_delta_order: int = 0

    def __post_init__(self):
        for name in ("f_ref_hz", "i_cp_a", "r_ohm", "c1_f", "k_vco_hz_per_v"):
            object.__setattr__(self, name, _check_positive(name, getattr(self, name)))
        for name in ("c2_f", "i_cp_noise_a2_hz", "temperature_k", "divider_jitter_s"):
            object.__setattr__(self, name, _check_non_negative(name, getattr(self, name)))
        n, m = _check_divider(self.n, self.sigma_delta_order)
        object.__setattr__(self, "n", n)
        object.__setattr__(self, "sigma_delta_order", m)

    @classmethod
    def from_natural_frequency(cls, f_ref_hz, n, i_cp_a, k_vco_hz_per_v, natural_hz, damping, **noise):
        """The loop whose second-order form (no C2) has a natural frequency and a damping: C1 = I_cp K_vco / (N w_n^2) and
        R = 2 zeta / (w_n C1).

        Parameters
        ----------
        f_ref_hz, n, i_cp_a, k_vco_hz_per_v : float
            As :class:`ChargePumpLoop`.
        natural_hz : float
            f_n = w_n / (2 pi).
        damping : float
            zeta.
        **noise
            The other fields of :class:`ChargePumpLoop` (``c2_f``, the noise, the divider's modulator).

        Examples
        --------
        >>> loop = ChargePumpLoop.from_natural_frequency(156.25e6, 170, 1e-3, 2e9, 1e6, 0.7071)
        >>> round(loop.natural_hz / 1e6, 9), round(loop.damping, 9)
        (1.0, 0.7071)
        """
        wn = 2 * math.pi * _check_positive("natural_hz", natural_hz)
        c1 = float(i_cp_a) * float(k_vco_hz_per_v) / (float(n) * wn**2)
        return cls(f_ref_hz, n, i_cp_a, 2.0 * _check_positive("damping", damping) / (wn * c1), c1, k_vco_hz_per_v, **noise)

    @property
    def f_out_hz(self) -> float:
        """f_out = n f_ref."""
        return self.n * self.f_ref_hz

    @property
    def natural_hz(self) -> float:
        """f_n of the second-order loop without C2: w_n^2 = I_cp K_vco / (N C1), K_vco in Hz/V."""
        return math.sqrt(self.i_cp_a * self.k_vco_hz_per_v / (self.n * self.c1_f)) / (2 * math.pi)

    @property
    def damping(self) -> float:
        """zeta of the second-order loop without C2: w_n R C1 / 2."""
        return 2 * math.pi * self.natural_hz * self.r_ohm * self.c1_f / 2.0

    def impedance(self, f_hz) -> np.ndarray:
        """Z(f) of the filter, ohms: (R + 1 / (s C1)) in parallel with 1 / (s C2)."""
        s = 2j * np.pi * np.asarray(f_hz, dtype=float)
        with np.errstate(divide="ignore", invalid="ignore"):
            z1 = self.r_ohm + 1.0 / (s * self.c1_f)
            return z1 if self.c2_f == 0 else z1 / (1.0 + s * self.c2_f * z1)

    def open_loop(self, f_hz) -> np.ndarray:
        """G(f) = I_cp K_vco Z(f) / (N s), s = j 2 pi f."""
        s = 2j * np.pi * np.asarray(f_hz, dtype=float)
        with np.errstate(divide="ignore", invalid="ignore"):
            return self.i_cp_a * self.k_vco_hz_per_v * self.impedance(f_hz) / (self.n * s)

    def _resistor_to_control(self, f_hz) -> np.ndarray:
        """The resistor's noise voltage at the VCO's control: 1 without C2, (C1 / C_t) / (1 + s / w_p) with it."""
        if self.c2_f == 0:
            return np.ones(np.shape(f_hz), dtype=complex)
        ct = self.c1_f + self.c2_f
        wp = ct / (self.r_ohm * self.c1_f * self.c2_f)
        return (self.c1_f / ct) / (1.0 + 2j * np.pi * np.asarray(f_hz, dtype=float) / wp)

    def _characteristic(self) -> np.ndarray:
        """The sampled loop's characteristic polynomial in z, coefficients from the constant term up (module notes)."""
        t = 1.0 / self.f_ref_hz
        k0 = self.k_vco_hz_per_v * self.i_cp_a * t / self.n
        P = np.polynomial.polynomial
        if self.c2_f == 0:
            a, b2 = k0 * self.r_ohm, k0 * t / self.c1_f
            return np.array([1.0 - a, -(2.0 - a - b2), 1.0])
        ct = self.c1_f + self.c2_f
        tz, tp = self.r_ohm * self.c1_f, self.r_ohm * self.c1_f * self.c2_f / ct
        q = math.exp(-t / tp)
        # (z - 1)^2 (z - q) + (k0 / C_t) (T z (z - q) + (tau_z - tau_p)(1 - q) z (z - 1))
        p = P.polymul([1.0, -2.0, 1.0], [-q, 1.0])
        p = P.polyadd(p, (k0 / ct) * t * np.array([0.0, -q, 1.0]))
        return P.polyadd(p, (k0 / ct) * (tz - tp) * (1.0 - q) * np.array([0.0, -1.0, 1.0]))

    def is_stable(self) -> bool:
        """Whether the loop is stable as the sampled loop it is: its detector acts once per reference period (module notes;
        with C2 = 0, Gardner's w_n^2 < w_ref^2 / (pi (R C1 w_ref + pi))).

        Examples
        --------
        >>> ChargePumpLoop.from_natural_frequency(156.25e6, 64, 1e-3, 1e9, 1e6, 0.7071).is_stable()
        True
        >>> ChargePumpLoop.from_natural_frequency(156.25e6, 64, 1e-3, 1e9, 156.25e6 / 3, 0.7071).is_stable()
        False
        """
        return bool(np.all(np.abs(np.roots(self._characteristic()[::-1])) < 1.0))


@dataclass(frozen=True)
class DigitalLoop:
    """A digital PLL: a detector (a :class:`Tdc` or a :class:`BangBangDetector`), a proportional-integral filter at f_ref and a
    DCO, with a divider.

    Parameters
    ----------
    f_ref_hz : float
        The reference's frequency, the filter's clock.
    n : float
        The divider ratio: f_out = n f_ref (fractional with ``sigma_delta_order``).
    detector : Tdc or BangBangDetector
    alpha, beta : float
        The filter alpha + beta / (1 - z^-1): proportional and integral gains, codes in to LSB out; beta 0 for a type-I loop.
    dco_step_hz : float
        Delta_f_L, the DCO's frequency per LSB of its word: its gain and its resolution.
    dither_order : int, default 0
        0: the word is truncated to the LSB; 1 to 3: a delta-sigma modulator of that order dithers its fraction. Its error is
        taken as white and uniform before its shaping, which needs the fraction to be busy (module notes).
    dither_rate_hz : float, optional
        The modulator's clock; default f_ref.
    latency_cycles : int, default 0
        Reference periods between a detection and the DCO's response.
    hold : {"zoh", "gain"}, default "zoh"
        How the word reaches the DCO (module notes); ``"gain"`` with beta > 0 describes the loop below f_ref / 2 only.
    divider_jitter_s : float, default 0
        The divider's own jitter, RMS per output edge, white.
    sigma_delta_order : int, default 0
        A fractional n's modulator order, 2 or 3; 0 for an integer divider. Order 1 is refused (module notes).

    Examples
    --------
    The lecture's 14 GHz design (slides 18 to 20), alpha 1.49 and beta 7.11e-2 printed there:

    >>> loop = DigitalLoop.from_unity_gain(156.25e6, 90, Tdc(10e-12), 1e6, 2e6, 60.0)
    >>> round(loop.alpha, 4), round(loop.beta, 5)
    (1.4949, 0.07106)
    """

    f_ref_hz: float
    n: float
    detector: Tdc | BangBangDetector
    alpha: float
    beta: float
    dco_step_hz: float
    dither_order: int = 0
    dither_rate_hz: float | None = None
    latency_cycles: int = 0
    hold: str = "zoh"
    divider_jitter_s: float = 0.0
    sigma_delta_order: int = 0

    def __post_init__(self):
        object.__setattr__(self, "f_ref_hz", _check_positive("f_ref_hz", self.f_ref_hz))
        object.__setattr__(self, "dco_step_hz", _check_positive("dco_step_hz", self.dco_step_hz))
        object.__setattr__(self, "alpha", _check_positive("alpha", self.alpha))
        object.__setattr__(self, "beta", _check_non_negative("beta", self.beta))
        object.__setattr__(self, "divider_jitter_s", _check_non_negative("divider_jitter_s", self.divider_jitter_s))
        if not isinstance(self.detector, (Tdc, BangBangDetector)):
            raise ValueError("a digital loop's detector is a Tdc or a BangBangDetector")
        if self.dither_order not in (0, 1, 2, 3):
            raise ValueError("dither_order is 0 (truncation) to 3")
        rate = self.f_ref_hz if self.dither_rate_hz is None else _check_positive("dither_rate_hz", self.dither_rate_hz)
        object.__setattr__(self, "dither_rate_hz", rate)
        if not (isinstance(self.latency_cycles, (int, np.integer)) and self.latency_cycles >= 0):
            raise ValueError("latency_cycles is a whole number of reference periods, 0 or more")
        if self.hold not in HOLDS:
            raise ValueError(f"hold is one of {HOLDS}, not {self.hold!r}")
        n, m = _check_divider(self.n, self.sigma_delta_order)
        object.__setattr__(self, "n", n)
        object.__setattr__(self, "sigma_delta_order", m)

    @classmethod
    def from_unity_gain(cls, f_ref_hz, n, tdc, dco_step_hz, unity_gain_hz, phase_margin_deg, **rest):
        """The loop designed by its charge-pump analogy for a unity-gain frequency and a phase margin (Kratyuk et al. 2007; the
        lecture's slides 17 to 19).

        The analog loop is G(s) = (I_eq / (2 pi)) (R + 1 / (s C)) K_D / (N s) with I_eq = T / Delta and K_D = 2 pi Delta_f_L:
        its zero w_z = w_u / tan(phase margin), R = (2 pi N / (I_eq K_D)) w_u^2 / sqrt(w_u^2 + w_z^2) so that |G(j w_u)| = 1, and
        C = 1 / (w_z R). The bilinear map of R + 1 / (s C) gives alpha = R - T / (2 C) and beta = T / C.

        Parameters
        ----------
        f_ref_hz, n : float
        tdc : Tdc
        dco_step_hz : float
        unity_gain_hz : float
        phase_margin_deg : float
            Between 0 and 90.
        **rest
            The other fields of :class:`DigitalLoop`.
        """
        if not isinstance(tdc, Tdc):
            raise ValueError("the charge-pump analogy designs a loop with a TDC: give a Tdc")
        if not 0 < phase_margin_deg < 90:
            raise ValueError("a phase margin is between 0 and 90 degrees")
        t = 1.0 / _check_positive("f_ref_hz", f_ref_hz)
        wu = 2 * math.pi * _check_positive("unity_gain_hz", unity_gain_hz)
        wz = wu / math.tan(math.radians(phase_margin_deg))
        i_eq = t / tdc.resolution_s
        k_d = 2 * math.pi * _check_positive("dco_step_hz", dco_step_hz)
        r = (2 * math.pi * float(n) / (i_eq * k_d)) * wu**2 / math.sqrt(wu**2 + wz**2)
        c = 1.0 / (wz * r)
        return cls(f_ref_hz, n, tdc, r - t / (2 * c), t / c, dco_step_hz, **rest)

    @property
    def f_out_hz(self) -> float:
        """f_out = n f_ref."""
        return self.n * self.f_ref_hz

    @property
    def period_s(self) -> float:
        """T = 1 / f_ref."""
        return 1.0 / self.f_ref_hz

    def _filter_through_hold(self, f) -> np.ndarray:
        """The filter's response times the hold over T, complex: with the zero-order hold, alpha sinc(fT) exp(-j pi f T) +
        beta / (j 2 pi f T), finite at every multiple of f_ref; with the pure gain, alpha + beta / (1 - z^-1)."""
        t = self.period_s
        with np.errstate(divide="ignore", invalid="ignore"):
            if self.hold == "zoh":
                return self.alpha * np.sinc(f * t) * np.exp(-1j * np.pi * f * t) + self.beta / (2j * np.pi * f * t)
            return self.alpha + self.beta / (1.0 - np.exp(-2j * np.pi * f * t))

    def open_loop(self, f_hz, detector_gain: float | None = None) -> np.ndarray:
        """G(f) = K_d T Delta_f_L C(f) z^-D / (j 2 pi f N), K_d the detector's gain in codes per second.

        Parameters
        ----------
        f_hz : array_like
        detector_gain : float, optional
            Needed for a bang-bang detector (its gain at the operating point, which :func:`pll_noise` solves); a TDC's is
            1 / Delta.
        """
        f = np.asarray(f_hz, dtype=float)
        k = self._gain(detector_gain)
        with np.errstate(divide="ignore", invalid="ignore"):
            g = k * self.period_s * self.dco_step_hz * self._filter_through_hold(f) / (2j * np.pi * f * self.n)
            return g * np.exp(-2j * np.pi * f * self.period_s * self.latency_cycles)

    def _gain(self, detector_gain) -> float:
        if isinstance(self.detector, Tdc):
            return 1.0 / self.detector.resolution_s if detector_gain is None else float(detector_gain)
        if detector_gain is None:
            raise ValueError("a bang-bang detector's gain depends on the jitter at its input: give detector_gain, or use "
                             "pll_noise, which solves for it")
        return float(detector_gain)

    def _characteristic(self, detector_gain: float | None = None) -> np.ndarray:
        """The loop's characteristic polynomial in z at its sampling instants, coefficients from the constant term up.

        The loop closes on 1 + k C(z) z^-(1 + D) / (1 - z^-1) = 0, k = K_d T^2 Delta_f_L / N (the DCO's phase advances by
        2 pi Delta_f_L T per LSB over each period). With beta > 0, C(z) = ((alpha + beta) - alpha z^-1) / (1 - z^-1), and
        clearing both denominators gives (z - 1)^2 z^D + k ((alpha + beta) z - alpha). With beta = 0, C = alpha has no
        denominator: the characteristic is (z - 1) z^D + k alpha, of one degree less (multiplied by (z - 1) it would carry a
        root exactly at z = 1 that is not the loop's, and the unit-circle test would read it by rounding).
        """
        k = self._gain(detector_gain) * self.period_s**2 * self.dco_step_hz / self.n
        d = int(self.latency_cycles)
        P = np.polynomial.polynomial
        z_d = [0.0] * d + [1.0]                                               # z^D
        if self.beta == 0:
            return P.polyadd(P.polymul([-1.0, 1.0], z_d), [k * self.alpha])     # (z - 1) z^D + k alpha
        return P.polyadd(P.polymul([1.0, -2.0, 1.0], z_d), k * np.array([-self.alpha, self.alpha + self.beta]))

    def is_stable(self, detector_gain: float | None = None) -> bool:
        """Whether the loop at its sampling instants is stable: every root of its characteristic polynomial inside the unit
        circle (:meth:`_characteristic`).

        Examples
        --------
        >>> DigitalLoop(156.25e6, 64, Tdc(5e-12), 0.01, 0.0, 2e6).is_stable()          # type I, a gentle loop
        True
        >>> DigitalLoop(156.25e6, 64, Tdc(5e-12), 5.0, 0.0, 2e6, latency_cycles=2).is_stable()
        False
        """
        return bool(np.all(np.abs(np.roots(self._characteristic(detector_gain)[::-1])) < 1.0))


@dataclass(frozen=True)
class VcoPushing:
    """The oscillator's sensitivity to its supply: K_vdd Hz/V, on a rail (a :class:`~linkelf.core.noise.supply.Rail` or a bare
    :class:`~linkelf.core.noise.supply.SupplyNoise`)."""

    rail: Rail
    k_vdd_hz_per_v: float

    def __post_init__(self):
        if isinstance(self.rail, SupplyNoise):
            object.__setattr__(self, "rail", Rail(self.rail))
        if not isinstance(self.rail, Rail):
            raise ValueError("VcoPushing's rail is a Rail or a SupplyNoise")
        v = float(self.k_vdd_hz_per_v)
        if not math.isfinite(v):
            raise ValueError("k_vdd_hz_per_v is finite")
        object.__setattr__(self, "k_vdd_hz_per_v", v)


# ------------------------------------------------------------------ results

class JitterBreakdown(NamedTuple):
    """Each source's integrated jitter over a band and its share of the variance (:meth:`PllNoise.breakdown`): ``rms`` and
    ``share`` per source name, ``total`` their quadrature sum, ``unit``, ``band``."""

    rms: dict
    share: dict
    total: float
    unit: str
    band: tuple


class TrackedJitter(NamedTuple):
    """The random jitter left after a tracking high-pass over a stated band, and the spurs apart (:meth:`PllNoise.tracked_jitter`).

    ``rj_ui`` the RMS in UI, ``rj_s`` in seconds, ``per_source`` each source's RMS in UI, ``tones`` the spurs as tones in UI
    through the same transfer (a :class:`~linkelf.core.noise.jitter.PeriodicJitter`, those outside the band or above
    f_baud / 2 left out), ``band``,
    ``f_baud_hz``.
    """

    rj_ui: float
    rj_s: float
    per_source: dict
    tones: PeriodicJitter
    band: tuple
    f_baud_hz: float


def _integrate(fn, f_lo: float, f_hi: float, ppd: int = _INTEGRAL_PPD, *, corner_hz: float = math.inf,
               what: str = "the density") -> float:
    """The integral of a density over [f_lo, f_hi] by the trapezoid in log frequency.

    From 0 Hz the trapezoid starts at the lower of a millionth of the band's top and a hundredth of ``corner_hz`` (the lowest
    frequency where the caller knows the density bends: a profile's first point, the loop's corners), and below that start
    the density is taken as the power law f^a it follows over the two decades under it, checked there: its log-log slope over
    the lower decade within :data:`_TAIL_SLOPE_TOL` of its slope over the upper one, else the start is moved down by 100 and
    the check made again. The part from 0 is then v(start) start / (a + 1). A density that rises as f^-1 or steeper toward
    0 Hz has no finite integral from 0: refused, never clipped.
    """
    lo, hi = float(f_lo), float(f_hi)
    if not (0 <= lo < hi < math.inf):
        raise ValueError(f"a band is 0 <= f_lo < f_hi < inf, not {f_lo!r} to {f_hi!r}")
    tail = 0.0
    if lo > 0:
        start = lo
    else:
        start = min(hi * 1e-6, float(corner_hz) / 100.0)
        for _ in range(_TAIL_TRIES):
            v3 = np.asarray(fn(start * np.array([1e-2, 1e-1, 1.0])), dtype=float)
            if not np.all(np.isfinite(v3)):
                raise ValueError(f"{what} is not finite below {start:.3g} Hz: give a band from above 0 Hz")
            if np.all(v3 == 0):
                break
            if np.all(v3 > 0):
                a_low, a_high = np.diff(np.log10(v3))
                if abs(a_high - a_low) <= _TAIL_SLOPE_TOL:
                    if a_high <= -1.0 + 1e-9:
                        raise ValueError(f"the jitter of {what} over a band from 0 Hz is not finite: its density rises as "
                                         f"f^{a_high:.2f} toward 0 Hz (f^-1 or steeper; a profile's rule beyond its first "
                                         "point decides this), so its integral from 0 diverges: give the band from above 0 Hz")
                    tail = float(v3[2]) * start / (a_high + 1.0)
                    break
            start /= 100.0
        else:
            raise ValueError(f"{what} does not follow one power law toward 0 Hz down to {start * 100:.3g} Hz, so its integral "
                             "from 0 Hz cannot be taken: give the band from above 0 Hz")
    n = max(3, int(math.ceil(ppd * math.log10(hi / start))) + 1)
    f = np.geomspace(start, hi, n)
    v = np.asarray(fn(f), dtype=float)
    return float(np.trapezoid(v * f, np.log(f))) + tail


@dataclass(frozen=True)
class _Source:
    name: str
    density: Callable                      # f -> L(f) at the output, rad^2/Hz two-sided
    spurs: tuple = ()                      # ((offset_hz, peak_phase_rad), ...) at the output


class PllNoise:
    """A PLL's output phase noise, its sources apart, and its loop (:func:`pll_noise`).

    Attributes
    ----------
    loop : ChargePumpLoop or DigitalLoop
    f_out_hz : float
    profile : PhaseNoiseProfile
        The output's L(f), ``point="output"`` at f_out, every source, with the spurs.
    contributions : dict
        Each source's own profile, by name, the same grid (a source that is exactly 0 somewhere is held at -300 dBc/Hz there).
    spurs : tuple
        ``(offset_hz, dBc, source name)`` of every output spur.
    detector_gain : float or None
        A digital loop's detector gain at its operating point, codes per second.
    detector_jitter_s : float or None
        A bang-bang loop's RMS jitter at its detector, the operating point solved.
    detector_correlation : float or None
        A bang-bang loop's: the correlation of the jitter at its detector between two consecutive reference edges, from the
        model's own spectrum (module notes); above :data:`BANG_BANG_CORRELATION_LIMIT` :func:`pll_noise` warns.
    bandwidth_hz, peaking_db : float
        The highest frequency where |H| crosses 1 / sqrt(2), and the peak of |H| in dB.
    """

    def __init__(self, loop, sources, f_grid, detector_gain, detector_jitter_s, source_text, corner_hz=math.inf,
                 detector_correlation=None):
        self.loop = loop
        self.f_out_hz = float(loop.f_out_hz)
        self._sources = {s.name: s for s in sources}
        self._grid = np.asarray(f_grid, dtype=float)
        self._source_text = source_text
        self._corner_hz = float(corner_hz)
        self.detector_gain = detector_gain
        self.detector_jitter_s = detector_jitter_s
        self.detector_correlation = detector_correlation
        self.contributions = {s.name: self._profile([s]) for s in sources}
        self.profile = self.output_profile()
        self.spurs = tuple((f, 20 * math.log10(b / 2.0), s.name) for s in sources for f, b in s.spurs if b > 0)
        self.bandwidth_hz, self.peaking_db = self._bandwidth_and_peaking()
        self._couplings = ()

    # ---------------------------------------------------------------- the loop

    def open_loop(self, f_hz) -> np.ndarray:
        """G(f), complex, at the detector's operating point."""
        if isinstance(self.loop, DigitalLoop):
            return self.loop.open_loop(f_hz, self.detector_gain)
        return self.loop.open_loop(f_hz)

    def jitter_transfer(self, f_hz) -> np.ndarray:
        """H(f) = G / (1 + G): the output's phase over N times the reference's, complex; 1 at 0 Hz."""
        g = self.open_loop(f_hz)
        with np.errstate(invalid="ignore", divide="ignore"):
            h = g / (1.0 + g)
        return np.where(np.isfinite(g), h, 1.0 + 0j)

    def error_transfer(self, f_hz) -> np.ndarray:
        """E(f) = 1 - H(f) = 1 / (1 + G): what reaches the output of the oscillator's own noise, complex; 0 at 0 Hz."""
        g = self.open_loop(f_hz)
        with np.errstate(invalid="ignore", divide="ignore"):
            e = 1.0 / (1.0 + g)
        return np.where(np.isfinite(g), e, 0.0 + 0j)

    def _bandwidth_and_peaking(self) -> tuple:
        from scipy.optimize import brentq, minimize_scalar

        top = self.loop.f_ref_hz / 2
        f = np.geomspace(top * 1e-9, top, 4000)
        h2 = np.abs(self.jitter_transfer(f)) ** 2
        k = int(np.argmax(h2))
        lo, hi = math.log(f[max(k - 1, 0)]), math.log(f[min(k + 1, f.size - 1)])
        best = minimize_scalar(lambda u: -float(np.abs(self.jitter_transfer(np.array(math.exp(u)))) ** 2), bounds=(lo, hi),
                               method="bounded", options={"xatol": 1e-10})
        peak = max(float(h2[k]), -float(best.fun))
        above = np.nonzero(h2 >= 0.5)[0]
        if above.size == 0 or above[-1] == f.size - 1:
            return math.nan, 10 * math.log10(peak)
        i = int(above[-1])
        fn = lambda u: float(np.abs(self.jitter_transfer(np.array(math.exp(u)))) ** 2) - 0.5  # noqa: E731
        bw = math.exp(brentq(fn, math.log(f[i]), math.log(f[i + 1]), xtol=1e-12))
        return bw, 10 * math.log10(peak)

    # ---------------------------------------------------------------- the noise

    @property
    def sources(self) -> tuple:
        """The names of the sources, in the order they were built."""
        return tuple(self._sources)

    def l_dbc_hz(self, f_hz, source: str | None = None) -> np.ndarray:
        """The model's L(f) at the output, dBc/Hz, every source or one: evaluated, not read from the table."""
        v = self._density(f_hz, None if source is None else (source,))
        with np.errstate(divide="ignore"):
            return 10.0 * np.log10(v)

    def _density(self, f_hz, names=None) -> np.ndarray:
        f = np.asarray(f_hz, dtype=float)
        names = self.sources if names is None else tuple(names)
        unknown = [n for n in names if n not in self._sources]
        if unknown:
            raise ValueError(f"no source {unknown}; the sources are {self.sources}")
        out = np.zeros(f.shape)
        for n in names:
            out = out + np.asarray(self._sources[n].density(f), dtype=float)
        return out

    def _profile(self, sources, spurs=True) -> PhaseNoiseProfile:
        f = self._grid
        total = sum(np.asarray(s.density(f), dtype=float) for s in sources)
        lv = 10.0 * np.log10(np.maximum(total, _FLOOR_L))
        merged: dict[float, float] = {}
        if spurs:
            for s in sources:
                for fs, beta in s.spurs:
                    merged[fs] = merged.get(fs, 0.0) + beta
        sp = tuple((fs, 20 * math.log10(b / 2.0)) for fs, b in sorted(merged.items()) if b > 0)
        names = ", ".join(s.name for s in sources)
        parts = (self._vco_part,) if any(s.name == "vco supply" for s in sources) else ()
        return PhaseNoiseProfile(tuple(f), tuple(lv), self.f_out_hz, point="output", spurs=sp,
                                 source=f"{self._source_text}: {names}", supply_parts=parts)

    @property
    def _vco_part(self) -> str:
        """The oscillator's supply as one part: the same text on the output profile that holds it and on
        :meth:`supply_couplings`, from the PLL's own numbers, so equal PLLs give the same part."""
        d = np.asarray(self._sources["vco supply"].density(self._grid), dtype=float) if "vco supply" in self._sources else ()
        key = hashlib.sha1(np.asarray([self.f_out_hz, *np.ravel(d)], dtype=float).tobytes()).hexdigest()[:8]
        return f"pll {key}: vco supply"

    def output_profile(self, exclude=()) -> PhaseNoiseProfile:
        """The output's profile without some sources: where the oscillator's supply also moves the clock path, leave out
        ``"vco supply"`` here and give :meth:`supply_couplings` to the clock path, so that supply is summed once, coherently.
        A profile that keeps it carries the part in ``supply_parts``, and so does the clock path's supply jitter that takes the
        couplings: a clock given both refuses them.

        Raises
        ------
        ValueError
            A name that is not a source, or every source left out.
        """
        exclude = tuple(exclude)
        bad = [e for e in exclude if e not in self._sources]
        if bad:
            raise ValueError(f"no source {bad}; the sources are {self.sources}")
        keep = [s for n, s in self._sources.items() if n not in exclude]
        if not keep:
            raise ValueError("leave at least one source in the profile")
        return self._profile(keep)

    def _kept(self, exclude) -> tuple:
        exclude = tuple(exclude)
        bad = [e for e in exclude if e not in self._sources]
        if bad:
            raise ValueError(f"no source {bad}; the sources are {self.sources}")
        return tuple(n for n in self.sources if n not in exclude)

    def _band_rms_rad(self, f_lo, f_hi, names, weight=None) -> dict:
        top = _model_top(self.loop)
        if f_hi > top * (1 + 1e-12):
            raise ValueError(f"a digital loop with hold='gain' describes the loop below f_ref / 2 = {top:.6g} Hz only (its "
                             "accumulator's poles at every multiple of f_ref): integrate below it, or use hold='zoh'")
        out = {}
        for n in names:
            src = self._sources[n]
            fn = (lambda f, s=src: 2.0 * s.density(f)) if weight is None else \
                (lambda f, s=src: 2.0 * s.density(f) * np.abs(weight(f)) ** 2)
            out[n] = math.sqrt(max(_integrate(fn, f_lo, f_hi, corner_hz=self._corner_hz, what=f"the source {n!r}"), 0.0))
        return out

    def breakdown(self, f_lo: float, f_hi: float, unit: str = "s", f_baud_hz: float | None = None, *,
                  exclude=()) -> JitterBreakdown:
        """Each source's integrated jitter over a band and its share, with no tracking: sigma^2 = 2 * integral of L, the spurs
        not included (the lecture's pie charts).

        Parameters
        ----------
        f_lo, f_hi : float
            The band, 0 <= f_lo < f_hi.
        unit : {"s", "rad", "UI"}, default "s"
        f_baud_hz : float, optional
            Needed for UI.
        exclude : sequence of str, default ()
            Sources left out (as :meth:`output_profile`).

        Returns
        -------
        JitterBreakdown

        Raises
        ------
        ValueError
            An unknown unit, UI with no ``f_baud_hz``, a name that is not a source, a band beyond f_ref / 2 for a digital
            loop's pure-gain hold with beta > 0, or a band from 0 Hz over which a source's jitter is not finite (its density
            rising as f^-1 or steeper toward 0 Hz).

        Notes
        -----
        From 0 Hz each source's density below the lowest frequency where it bends is taken as the power law it follows there
        (a profile's rule beyond its first point, the loop's transfers far below their corners), checked, and integrated in
        closed form; so a wider band never gives less jitter.
        """
        rad = self._band_rms_rad(f_lo, f_hi, self._kept(exclude))
        k = self._unit_per_rad(unit, f_baud_hz)
        var = {n: v**2 for n, v in rad.items()}
        total = sum(var.values())
        return JitterBreakdown({n: v * k for n, v in rad.items()}, {n: (v / total if total > 0 else 0.0) for n, v in var.items()},
                               math.sqrt(total) * k, unit, (float(f_lo), float(f_hi)))

    def _unit_per_rad(self, unit, f_baud_hz) -> float:
        if unit == "rad":
            return 1.0
        if unit == "s":
            return 1.0 / (2 * math.pi * self.f_out_hz)
        if unit == "UI":
            if f_baud_hz is None:
                raise ValueError("a jitter in UI needs f_baud_hz")
            return float(f_baud_hz) / (2 * math.pi * self.f_out_hz)
        raise ValueError(f"unit is 's', 'rad' or 'UI', not {unit!r}")

    def tracked_jitter(self, f_lo: float, f_hi: float, tracking: Callable, f_baud_hz: float, *, exclude=()) -> TrackedJitter:
        """The random jitter over a stated band after a stated tracking high-pass, and the spurs apart, through the same transfer.

        An RJ number means nothing without its band and its tracking, so both are required: ``tracking`` is the error transfer
        of the clock recovery that will see this clock (the far end's or the receiver's own,
        :func:`linkelf.core.analysis.clock_path.loop_transfer` gives a loop's H, so its error is 1 - H), or a reference clock
        recovery unit's (:func:`linkelf.core.analysis.clock_recovery.reference_cru_transfer`'s ``error``); ``lambda f: 1.0`` for
        none, said explicitly. The RJ is sqrt(2 * integral of L(f) |E_trk(f)|^2 df) over the band, in UI at ``f_baud_hz``; the
        spurs are left out of it and returned as tones of peak 2 * 10^(P / 20) |E_trk(f)| rad, in UI, those inside the band and
        at or below f_baud / 2 (the same band as the RJ's).

        Parameters
        ----------
        f_lo, f_hi : float
            The band, 0 <= f_lo < f_hi.
        tracking : callable
            ``tracking(f_hz) -> array``, complex or real; its magnitude squared weights the density.
        f_baud_hz : float
        exclude : sequence of str, default ()
            Sources left out with their spurs: ``("vco supply",)`` where :meth:`supply_couplings` go to the clock path.

        Returns
        -------
        TrackedJitter

        Raises
        ------
        ValueError
            No tracking callable, a symbol rate that is not positive, a name that is not a source, a band beyond f_ref / 2
            for a digital loop's pure-gain hold with beta > 0, or a band from 0 Hz over which a source's jitter is not finite
            (:meth:`breakdown`).

        Examples
        --------
        >>> from linkelf.core.analysis.clock_recovery import reference_cru_transfer
        >>> ref = PhaseNoiseProfile.from_points([(1e3, -130.0), (1e7, -155.0)], 156.25e6, point="reference")
        >>> vco = PhaseNoiseProfile.from_power_law(-100.0, 1e6, 26.5625e9, f_lo_hz=1e3, f_hi_hz=1e10, point="oscillator")
        >>> loop = ChargePumpLoop.from_natural_frequency(156.25e6, 170, 1e-3, 2e9, 1e6, 0.7071)
        >>> pll = pll_noise(loop, ref, vco)
        >>> tj = pll.tracked_jitter(1e3, 26.5625e9, lambda f: reference_cru_transfer(f, 4e6).error, 53.125e9)
        >>> 0 < tj.rj_ui < pll.tracked_jitter(1e3, 26.5625e9, lambda f: 1.0, 53.125e9).rj_ui
        True
        """
        if not callable(tracking):
            raise ValueError("tracking is the error transfer of the clock recovery that tracks this clock, a callable "
                             "f -> E(f); give lambda f: 1.0 to say there is none")
        fb = float(f_baud_hz)
        if not (math.isfinite(fb) and fb > 0):
            raise ValueError("f_baud_hz is positive")
        kept = self._kept(exclude)
        rad = self._band_rms_rad(f_lo, f_hi, kept, weight=tracking)
        ui = fb / (2 * math.pi * self.f_out_hz)
        total = math.sqrt(sum(v**2 for v in rad.values()))
        tones = []
        lo_band, hi_band = float(f_lo), min(float(f_hi), fb / 2)
        for fs, p_dbc, name in sorted(self.spurs):
            if not lo_band <= fs <= hi_band or name not in kept:
                continue
            at = np.asarray(tracking(np.array([fs])), dtype=complex) * np.ones(1)
            beta = 2.0 * 10.0 ** (p_dbc / 20.0) * float(np.abs(at.ravel()[0]))
            if beta > 0:
                tones.append((beta * ui, fs))
        return TrackedJitter(total * ui, total / (2 * math.pi * self.f_out_hz), {n: v * ui for n, v in rad.items()},
                             PeriodicJitter(tuple(tones)), (float(f_lo), float(f_hi)), fb)

    def supply_couplings(self) -> tuple:
        """The oscillator's supply as a :class:`~linkelf.core.noise.supply.SupplyCoupling`, for a coherent sum with the clock
        path's buffers on the same supply (:func:`~linkelf.core.noise.supply.supply_jitter`): its transfer from the rail is
        -K_vdd E(f) / (j 2 pi f f_out) seconds per volt (a frequency up moves the edges early). Empty when no supply was given.
        """
        return self._couplings


# ------------------------------------------------------------------ the noise of a PLL

def _model_top(loop) -> float:
    """The highest offset the loop's model describes: f_ref / 2 for a digital loop's pure-gain hold with an integral path, else
    no limit."""
    if isinstance(loop, DigitalLoop) and loop.hold == "gain" and loop.beta != 0:
        return loop.f_ref_hz / 2
    return math.inf


def _check_profile(p, point, carrier, what) -> PhaseNoiseProfile | None:
    if p is None:
        return None
    if not isinstance(p, PhaseNoiseProfile):
        raise ValueError(f"the {what} is a PhaseNoiseProfile, not {type(p).__name__}")
    if p.point != point:
        raise ValueError(f"the {what}'s profile describes a clock's {p.point}: give one with point={point!r}")
    if abs(p.carrier_hz - carrier) > 1e-9 * carrier:
        raise ValueError(f"the {what}'s profile is on a {p.carrier_hz:.6g} Hz carrier and the loop's {what} runs at "
                         f"{carrier:.6g} Hz: give its profile at that frequency (a clock multiplied or divided ideally moves "
                         f"by 20 log10 of the ratio)")
    return p


def pll_noise(loop, reference: PhaseNoiseProfile | None, oscillator: PhaseNoiseProfile | None, *, vco_supply: VcoPushing | None = None,
              f_lo_hz: float | None = None, f_hi_hz: float | None = None, points_per_decade: int = 100,
              tol: float = 1e-9, max_iter: int = 200) -> PllNoise:
    """A PLL's output phase noise from its reference, its oscillator, its loop and the loop's own noise (module notes).

    Parameters
    ----------
    loop : ChargePumpLoop or DigitalLoop
    reference : PhaseNoiseProfile or None
        ``point="reference"``, on a carrier equal to the loop's f_ref; None for an ideal reference.
    oscillator : PhaseNoiseProfile or None
        The free-running VCO or DCO, ``point="oscillator"``, on a carrier equal to f_out; None for an ideal one.
    vco_supply : VcoPushing, optional
        The oscillator's supply and its pushing.
    f_lo_hz, f_hi_hz : float, optional
        The output table's range. Default: the lowest first point of the two profiles (1 kHz if neither) to f_out / 2 (to
        f_ref / 2 for a digital loop's pure-gain hold with beta > 0).
    points_per_decade : int, default 100
        The table's density: a loop's peaking is spread over a decade or more, so 100 a decade carries it to within 0.01 dB
        of the model between the points below f_ref / 2, and to about 0.011 dB beside the nulls of a held word's shaping at
        multiples of f_ref (measured at every midpoint in a test: 6.3e-3 dB on a charge-pump loop
        with zeta 0.3; on the lecture's held loop 1.3e-3 dB below f_ref / 2 and 1.07e-2 dB above it).
    tol, max_iter : float, int
        The bang-bang detector's operating point: relative change of its jitter, and the number of iterations allowed.

    Returns
    -------
    PllNoise

    Raises
    ------
    ValueError
        A profile of the wrong point or carrier, a PLL with no noise source at all, a charge-pump loop that is not stable as
        the sampled loop it is (:meth:`ChargePumpLoop.is_stable`), a digital loop that is not stable at its detector's gain, a
        bang-bang operating point that does not converge, or a table beyond f_ref / 2 for a digital loop's pure-gain hold with
        beta > 0.

    Warns
    -----
    PllModelWarning
        A charge-pump loop whose -3 dB bandwidth is above :data:`CONTINUOUS_BANDWIDTH_SHARE` times f_ref (or not found below
        f_ref / 2), a bang-bang loop whose detector's input correlation from one reference edge to the next is above
        :data:`BANG_BANG_CORRELATION_LIMIT` (module notes), or a bang-bang loop whose peaking is above
        :data:`BANG_BANG_PEAKING_LIMIT_DB`.

    Examples
    --------
    The reference times N^2 inside the loop's band, the VCO high-passed outside it:

    >>> ref = PhaseNoiseProfile.from_points([(1e3, -140.0)], 156.25e6, point="reference")
    >>> vco = PhaseNoiseProfile.from_power_law(-100.0, 1e6, 26.5625e9, f_lo_hz=1e3, f_hi_hz=1e10, point="oscillator")
    >>> pll = pll_noise(ChargePumpLoop.from_natural_frequency(156.25e6, 170, 1e-3, 2e9, 1e6, 0.7071), ref, vco)
    >>> round(float(pll.l_dbc_hz(1e3, "reference")) - (-140.0 + 20 * math.log10(170)), 4)
    0.0
    >>> pll.profile.point, pll.profile.carrier_hz, pll.sources
    ('output', 26562500000.0, ('reference', 'oscillator', 'resistor'))
    """
    if not isinstance(loop, (ChargePumpLoop, DigitalLoop)):
        raise ValueError("pll_noise takes a ChargePumpLoop or a DigitalLoop")
    f_ref, f_out, n = loop.f_ref_hz, loop.f_out_hz, loop.n
    t = 1.0 / f_ref
    ref = _check_profile(reference, "reference", f_ref, "reference")
    osc = _check_profile(oscillator, "oscillator", f_out, "oscillator")
    if vco_supply is not None and not isinstance(vco_supply, VcoPushing):
        raise ValueError("vco_supply is a VcoPushing (a rail and K_vdd)")
    w_out = 2 * math.pi * f_out
    digital = isinstance(loop, DigitalLoop)
    bang = digital and isinstance(loop.detector, BangBangDetector)
    if not digital and not loop.is_stable():
        z = float(np.max(np.abs(np.roots(loop._characteristic()[::-1]))))
        limit = ("with C2 = 0 that needs w_n^2 < w_ref^2 / (pi (R C1 w_ref + pi)) (Gardner 1980)" if not loop.c2_f else
                 f"with its C2 (C2 / C1 = {loop.c2_f / loop.c1_f:.3g}) the limit is not Gardner's C2 = 0 one: its characteristic "
                 "cubic's roots are taken")
        raise ValueError(f"the charge-pump loop is not stable as the sampled loop it is: its detector acts once per reference period, "
                         f"and the sampled loop's largest pole is at |z| = {z:.4g}, outside the unit circle; {limit} "
                         "(ChargePumpLoop.is_stable): lower its natural frequency or its damping")

    def build(gain):
        """The sources at a detector gain (a digital loop's), with H and E from it."""
        def g(f):
            return loop.open_loop(f, gain) if digital else loop.open_loop(f)

        def h(f):
            gv = g(f)
            with np.errstate(invalid="ignore", divide="ignore"):
                return np.where(np.isfinite(gv), gv / (1.0 + gv), 1.0 + 0j)

        def e(f):
            gv = g(f)
            with np.errstate(invalid="ignore", divide="ignore"):
                return np.where(np.isfinite(gv), 1.0 / (1.0 + gv), 0.0 + 0j)

        def h2(f):
            return np.abs(h(f)) ** 2

        def e2(f):
            return np.abs(e(f)) ** 2

        out = []
        if ref is not None:
            out.append(_Source("reference", lambda f: n**2 * h2(f) * 10.0 ** (ref.l_dbc_hz(f) / 10.0),
                               tuple((fs, n * abs(complex(h(np.array(fs)))) * 2 * 10 ** (ps / 20)) for fs, ps in ref.spurs)))
        if osc is not None:
            out.append(_Source("oscillator", lambda f: e2(f) * 10.0 ** (osc.l_dbc_hz(f) / 10.0),
                               tuple((fs, abs(complex(e(np.array(fs)))) * 2 * 10 ** (ps / 20)) for fs, ps in osc.spurs)))
        if digital and isinstance(loop.detector, Tdc):
            d = loop.detector
            out.append(_Source("tdc", lambda f: w_out**2 * (d.resolution_s**2 / 12.0) * t * h2(f)
                               * sigma_delta_ntf_power(f, f_ref, d.noise_shaping_order)))
        if digital:
            out.append(_Source("dco quantization", lambda f: _dco_word_density(loop, f) * e2(f)))
        else:
            if loop.i_cp_noise_a2_hz > 0:
                out.append(_Source("charge pump", lambda f: _l_from_one_sided((2 * math.pi * n / loop.i_cp_a) ** 2 * h2(f)
                                                                               * loop.i_cp_noise_a2_hz)))
            if loop.temperature_k > 0:
                s_r = 4.0 * BOLTZMANN * loop.temperature_k * loop.r_ohm

                def resistor(f):
                    with np.errstate(divide="ignore", invalid="ignore"):
                        v = (loop.k_vco_hz_per_v / f) ** 2 * np.abs(loop._resistor_to_control(f)) ** 2 * e2(f) * s_r
                    return np.nan_to_num(_l_from_one_sided(v), nan=0.0, posinf=0.0)
                out.append(_Source("resistor", resistor))
        if loop.divider_jitter_s > 0:
            out.append(_Source("divider", lambda f: w_out**2 * loop.divider_jitter_s**2 * t * h2(f)))
        if loop.sigma_delta_order > 0:
            m = loop.sigma_delta_order
            out.append(_Source("divider delta-sigma", lambda f: (2 * math.pi) ** 2 * (t / 12.0)
                               * sigma_delta_ntf_power(f, f_ref, m - 1) * h2(f)))
        if vco_supply is not None:
            kv, rail = vco_supply.k_vdd_hz_per_v, vco_supply.rail

            def push(f):
                with np.errstate(divide="ignore", invalid="ignore"):
                    v = (kv / f) ** 2 * e2(f) * rail.psd(f)
                return np.nan_to_num(_l_from_one_sided(v), nan=0.0, posinf=0.0)
            spurs = tuple((fs, abs(kv) * a / fs * abs(complex(e(np.array(fs))))) for a, fs, _ in rail.tones())
            out.append(_Source("vco supply", push, spurs))
        return out, h, e

    rail = vco_supply.rail if vco_supply is not None else None
    gain, sigma_det, rho1 = None, None, None
    if digital:
        gain = 1.0 / loop.detector.resolution_s if isinstance(loop.detector, Tdc) else None
    if bang:
        gain, sigma_det, rho1 = _bang_bang_operating_point(loop, build, ref, osc, vco_supply, t, f_ref, f_out, tol, max_iter)
    if digital and not loop.is_stable(gain):
        raise ValueError("the digital loop is not stable at its detector's gain: lower alpha or beta, or the latency")
    sources, h, e = build(gain)
    if not sources:
        raise ValueError("this PLL has no noise source: give its reference's or its oscillator's profile, a supply, or a noise "
                         "of its loop (a charge pump's current noise, a temperature for its filter's resistor, a divider's "
                         "jitter)")
    if bang:
        q_var = (math.pi / (2 * loop.detector.transition_density) - 1.0) * sigma_det**2
        after = sum(1 for s in sources if s.name in ("reference", "oscillator"))      # after the reference and the oscillator
        sources.insert(after, _Source("bang-bang detector", lambda f: w_out**2 * q_var * t * np.abs(h(f)) ** 2))
    firsts = [p.offsets_hz[0] for p in (ref, osc) if p is not None]
    lo = (min(firsts) if firsts else 1e3) if f_lo_hz is None else float(f_lo_hz)
    top = _model_top(loop)
    hi = min(f_out / 2, top) if f_hi_hz is None else float(f_hi_hz)
    if hi > top * (1 + 1e-12):
        raise ValueError(f"a digital loop with hold='gain' describes the loop below f_ref / 2 = {top:.6g} Hz only: "
                         "f_hi_hz at most that, or hold='zoh'")
    if not 0 < lo < hi:
        raise ValueError("the table's range is 0 < f_lo_hz < f_hi_hz")
    if not points_per_decade >= 1:
        raise ValueError("at least one point per decade")
    grid = np.geomspace(lo, hi, max(2, int(math.ceil(points_per_decade * math.log10(hi / lo))) + 1))
    kind = "charge-pump" if not digital else ("bang-bang digital" if bang else "TDC digital")
    result = PllNoise(loop, sources, grid, gain, sigma_det, f"PLL model ({kind}, N {n:g}, f_out {f_out:.6g} Hz)",
                      corner_hz=_corner_hz(loop, gain, (ref, osc), rail), detector_correlation=rho1)
    if vco_supply is not None:
        kv = vco_supply.k_vdd_hz_per_v

        def transfer(f):
            f = np.asarray(f, dtype=float)
            with np.errstate(divide="ignore", invalid="ignore"):
                return np.nan_to_num(-kv * e(f) / (2j * np.pi * f * f_out))
        result._couplings = (SupplyCoupling(vco_supply.rail, transfer, name="vco pushing", origin=result._vco_part),)
    if not digital and not result.bandwidth_hz <= CONTINUOUS_BANDWIDTH_SHARE * f_ref:
        bw = "not found below f_ref / 2" if math.isnan(result.bandwidth_hz) else f"{result.bandwidth_hz:.4g} Hz"
        warnings.warn(f"the charge-pump loop's -3 dB bandwidth is {bw}, above {CONTINUOUS_BANDWIDTH_SHARE:g} f_ref "
                      f"({CONTINUOUS_BANDWIDTH_SHARE * f_ref:.4g} Hz): the continuous-time model leaves out the detector's "
                      "sampling, which moves the transfers there (the loop is stable as a sampled loop)", PllModelWarning,
                      stacklevel=2)
    if bang and rho1 > BANG_BANG_CORRELATION_LIMIT:
        warnings.warn(f"the bang-bang detector's input jitter is {rho1:.2f} correlated from one reference edge to the next "
                      f"(above {BANG_BANG_CORRELATION_LIMIT}): its remainder is then not white, and the model reads the output's "
                      "density inside the loop's band low (1 dB at 0.35, several dB beyond 0.5; module notes)", PllModelWarning,
                      stacklevel=2)
    if bang and result.peaking_db > BANG_BANG_PEAKING_LIMIT_DB:
        warnings.warn(f"the bang-bang loop peaks {result.peaking_db:.1f} dB (above {BANG_BANG_PEAKING_LIMIT_DB:g} dB): its linearized "
                      "gain's small error moves a sharp peak, and a time-step loop of 26 dB read 1.9 to 3.3 dB off the model about "
                      "its peak (module notes)", PllModelWarning, stacklevel=2)
    return result


def _dco_word_density(loop, f):
    """The DCO word's quantization as an oscillator's phase density L(f) before the error transfer (module notes)."""
    td_ = 1.0 / loop.dither_rate_hz
    hold = np.sinc(f * td_) ** 2 if loop.hold == "zoh" else 1.0
    with np.errstate(divide="ignore", invalid="ignore"):
        v = loop.dco_step_hz**2 * td_ * sigma_delta_ntf_power(f, loop.dither_rate_hz, loop.dither_order) / 12.0 * hold / f**2
    return np.nan_to_num(v, nan=0.0, posinf=0.0)


def _corner_hz(loop, gain, profiles, rail) -> float:
    """The lowest frequency where a source's density at the output bends, for the integrals from 0 Hz: a profile's first point,
    a supply's or a regulator's first point, the loop's zero and where its open-loop gain falls through 1."""
    c = [p.offsets_hz[0] for p in profiles if p is not None]
    if rail is not None:
        if rail.supply.f_hz:
            c.append(rail.supply.f_hz[0])
        c += [r.psrr_db[0][0] for r in rail.regulators]
    if isinstance(loop, ChargePumpLoop):
        c.append(1.0 / (2 * math.pi * loop.r_ohm * loop.c1_f))
        g = np.abs(loop.open_loop(np.geomspace(loop.f_ref_hz * 1e-12, loop.f_ref_hz / 2, 1201)))
    else:
        if loop.beta > 0:
            c.append(loop.beta / (2 * math.pi * loop.alpha * loop.period_s))
        g = np.abs(loop.open_loop(np.geomspace(loop.f_ref_hz * 1e-12, loop.f_ref_hz / 2, 1201), gain))
    above = np.nonzero(g >= 1.0)[0]
    if above.size:
        c.append(float(np.geomspace(loop.f_ref_hz * 1e-12, loop.f_ref_hz / 2, 1201)[above[-1]]))
    return min(c) if c else math.inf


def _bang_bang_operating_point(loop, build, ref, osc, vco_supply, t, f_ref, f_out, tol, max_iter):
    """The bang-bang detector's gain, the RMS jitter at its input and that jitter's lag-1 correlation, solved together (module
    notes). The integrals stop where the loop's model does (f_ref / 2 for a digital loop's pure-gain hold with beta > 0)."""
    det = loop.detector
    td = det.transition_density
    w_ref, w_out = 2 * math.pi * f_ref, 2 * math.pi * f_out
    top = min(f_out / 2, _model_top(loop))
    ref_top = min(f_ref / 2, top)
    rail = vco_supply.rail if vco_supply is not None else None
    # a first guess: the reference's and the oscillator's jitter over the reference's band, untracked
    guess = 0.0
    if ref is not None:
        guess += ref.rms(0.0, f_ref / 2, "s")**2 if ref.beyond == "flat" else ref.rms(ref.offsets_hz[0], f_ref / 2, "s")**2
    if osc is not None:
        guess += osc.rms(osc.offsets_hz[0], f_out / 2, "s") ** 2
    if not guess > 0:
        raise ValueError("a bang-bang loop with no noise at its detector has no linear gain (it hunts on a limit cycle, which "
                         "this model does not hold): give its reference or oscillator noise")

    def terms(k):
        """The one-sided densities (s^2/Hz) of the jitter at the detector at gain k, each with the top of its band, and the
        density per unit variance of the detector's remainder."""
        _, h, e = build(k)
        e2 = lambda f: np.abs(e(f)) ** 2  # noqa: E731
        h2 = lambda f: np.abs(h(f)) ** 2  # noqa: E731
        out = [(lambda f: 2.0 * _dco_word_density(loop, f) * e2(f) / w_out**2, top)]
        if ref is not None:
            out.append((lambda f: 2.0 * 10.0 ** (ref.l_dbc_hz(f) / 10.0) * e2(f) / w_ref**2, ref_top))
        if osc is not None:
            out.append((lambda f: 2.0 * 10.0 ** (osc.l_dbc_hz(f) / 10.0) * e2(f) / w_out**2, top))
        if loop.divider_jitter_s > 0:
            out.append((lambda f: 2.0 * loop.divider_jitter_s**2 * t * e2(f), ref_top))
        if loop.sigma_delta_order > 0:
            m = loop.sigma_delta_order
            out.append((lambda f: 2.0 * (t / 12.0) * sigma_delta_ntf_power(f, f_ref, m - 1) * e2(f) / f_out**2, ref_top))
        if vco_supply is not None:
            kv = vco_supply.k_vdd_hz_per_v

            def push(f):
                with np.errstate(divide="ignore", invalid="ignore"):
                    v = (kv / f) ** 2 * e2(f) * rail.psd(f) / w_out**2
                return np.nan_to_num(v, nan=0.0, posinf=0.0)
            out.append((push, top))
        return out, (lambda f: 2.0 * t * h2(f))

    def integral(fn, top_, k, weight=None):
        g = fn if weight is None else (lambda f: fn(f) * weight(f))
        return _integrate(g, 0.0, top_, corner_hz=_corner_hz(loop, k, (ref, osc), rail),
                          what="the jitter at the bang-bang detector")

    sigma = math.sqrt(guess) * 0.1
    for _ in range(max_iter):
        k = bang_bang_gain(rms_s=sigma, transition_density=td)
        if not loop.is_stable(k):
            sigma *= 2.0
            continue
        out, q_unit = terms(k)
        var = sum(integral(fn, top_, k) for fn, top_ in out)
        q_share = (math.pi / (2 * td) - 1.0) * integral(q_unit, ref_top, k)
        if q_share >= 1:
            raise ValueError("the bang-bang detector's own noise feeds back without bound at this loop's bandwidth: lower the "
                             "loop's gain")
        new = math.sqrt(var / (1.0 - q_share))
        if abs(new - sigma) <= tol * new:
            k = bang_bang_gain(rms_s=new, transition_density=td)
            out, q_unit = terms(k)
            q_var = (math.pi / (2 * td) - 1.0) * new**2
            lag1 = lambda f: np.cos(2 * np.pi * f * t)  # noqa: E731
            r0 = sum(integral(fn, top_, k) for fn, top_ in out) + q_var * integral(q_unit, ref_top, k)
            r1 = sum(integral(fn, top_, k, lag1) for fn, top_ in out) + q_var * integral(q_unit, ref_top, k, lag1)
            return k, new, r1 / r0
        sigma = 0.5 * sigma + 0.5 * new
    raise ValueError(f"the bang-bang detector's operating point did not converge in {max_iter} iterations")
