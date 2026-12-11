"""Variable gain amplifier (VGA) in front of the ADC: the gain knob and its bandwidth and noise.

The ADC has a full scale F (+-F at its input, :mod:`linkelf.core.signal.ams.adc`), and a VGA,
normally right after the TIA, sets how large the signal is at that fixed range. The gain is a free knob
of the design with a range and a step (:func:`vga_gain`); a requested gain is limited and rounded, and
the realized value is what the chain uses and what results report. The VGA models gain, bandwidth and
noise only: it does not compress or saturate; the ADC is what clips.

**One chain for every run.** Referred to the VGA's input, the ADC of full scale F behind a gain g has the
clip level CL = F / g and the step LSB = 2 F / (g (2^N - 1)). The clip rule of 178A-29 (sheet method "Slow"),
redone for every setting, is therefore an ideal VGA in front of a fixed range: with g = F / CL_rule the
LSB at the VGA's input is 2 CL_rule / (2^N - 1), whatever F is. So the rule and a design with a fixed ADC
range are two settings of the same chain, not two models.

**Clip backoff**. A backoff b in dB puts the ADC's clip level at CL_adc = F 10^(-b / 20),
at or below F (:func:`~linkelf.core.signal.ams.adc.adc_backoff_clip_v`). Referred to the VGA's input the clip level
is CL_adc / g and the step stays 2 F / (g (2^N - 1)). A solved gain puts the rule's level on the clip level,
g = CL_adc / CL_rule, because that is where the signal saturates: the clip probability stays the rule's, and
the step at the VGA's input is 2 CL_rule 10^(b / 20) / (2^N - 1), larger by the backoff.

**Gain control** is an adapter of the link, off the through path, with three modes:

- **Off**: the VGA holds its gain, or is bypassed.
- **Fixed**: a given gain, or solved once by a named rule (:func:`~linkelf.core.analysis.clipping.vga_solve_gain`): the clip rule at a
  target probability, from the signal-plus-noise PDF at the ADC, or the peak rule.
- **Live**: an AGC loop in closed-loop mode (:func:`~linkelf.core.signal.dsp.agc.agc_new`, :func:`~linkelf.core.signal.dsp.agc.agc_chunk`, :func:`~linkelf.core.signal.dsp.agc.agc_gains`). Every
  ``update_ui`` UI, at absolute symbol indices n U, a detector at the ADC input measures the interval
  just ended and gives an error e (:func:`~linkelf.core.signal.dsp.agc.agc_detector`), which updates the loop in dB,

      psi_n = psi_(n-1) + k_i e_n,      G_n = G_(n-1) + k_p e_n + psi_n,

  and the VGA applies the realized G_n (range and step, :func:`vga_gain`) from UI n U + L on,
  ``L = latency_ui``. The loop is the same as the CDR's (:mod:`linkelf.core.signal.dsp.cdr`) with the level in dB
  in place of the phase: the gain of UI k is known once every update before k - L is done, and
  :func:`~linkelf.core.signal.dsp.agc.agc_gains` hands out exactly those values, so the result does not depend on the chunk size.

  **Time base.** The gain is applied on the waveform, the detector sits after the sampler, and the
  channel's delay lies between them. UI k of the gain schedule is therefore the waveform span
  ``k M + s0`` .. ``k M + s0 + M - 1`` at the VGA, with s0 the sampling instant of UI 0 in samples
  (the sampler's ``phase_samples``): the same instant in simulated time as sampler UI k, so a gain
  decided from UI n U - 1 acts from the sampling instant of UI n U + L, never earlier.

  **Linear model.** Near its target, the level in dB adds to the gain in dB, so the loop is exactly
  linear in dB: :func:`~linkelf.core.signal.dsp.agc.agc_settling` gives the update-by-update response to a level step, and the
  CDR's :func:`~linkelf.core.signal.dsp.cdr.jitter_transfer` (as :func:`~linkelf.core.signal.dsp.agc.agc_transfer`) the response to a slow
  level modulation. :func:`~linkelf.core.signal.dsp.cdr.loop_gains` designs ``kp`` and ``ki`` for a bandwidth.

**The chain in the statistical engine.** :class:`~linkelf.core.signal.ams.adc.AdcChain` is that one chain as the statistical engine
reads it, with two independent settings: where the range comes from (by rule, or given) and whether
clipping is modelled (:data:`ADC_CLIPPING`). :func:`~linkelf.core.signal.ams.adc.adc_chain_level` gives the clip level
referred to the VGA's input, which is where the engine's pulse responses and noise are. A chain is an
option: without one the engine runs the rule as it always has.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.core.operators.filters import Zpk

__all__ = ["VgaGain", "vga_gain", "vga_gain_linear", "vga_bandwidth_zpk", "ADC_CLIPPING"]


#: values of :attr:`AdcChain.clipping`: "off", the clip level only sets the LSB; "tail", the
#: saturation error is added as a noise source
ADC_CLIPPING = ("off", "tail")


class VgaGain(NamedTuple):
    """A gain setting: what was asked and what the VGA does. ``limited``: the range cut the request."""

    gain_db: float | np.ndarray
    requested_db: float | np.ndarray
    limited: bool | np.ndarray


def vga_gain(requested_db, *, min_db=-np.inf, max_db=np.inf, step_db=0.0):
    """The gain a VGA realizes for a request: limited to its range and rounded to its step.

    Parameters
    ----------
    requested_db : float or array_like
        Requested gain in dB.
    min_db, max_db : float
        The gain range, closed. Infinite: no limit.
    step_db : float, default 0
        Gain step. Zero: continuous. The grid starts at ``min_db`` when that is finite, else at 0 dB;
        a ``max_db`` off the grid is replaced by the last grid point below it.

    Returns
    -------
    VgaGain
        ``gain_db`` (realized), ``requested_db``, ``limited`` (the range cut the request; rounding
        alone is not limiting).

    Examples
    --------
    >>> vga_gain(7.3, min_db=-6, max_db=12, step_db=0.5).gain_db
    7.5
    >>> g = vga_gain(20.0, min_db=-6, max_db=12)
    >>> g.gain_db, bool(g.limited)
    (12.0, True)
    >>> vga_gain([-9.0, 1.2], min_db=-6, max_db=9.75, step_db=1.0).gain_db.tolist()   # 9.75 is off the grid
    [-6.0, 1.0]
    """
    lo, hi, step = float(min_db), float(max_db), float(step_db)
    if lo > hi:
        raise ValueError("min_db must not exceed max_db")
    if step < 0:
        raise ValueError("step_db must be >= 0")
    req = np.asarray(requested_db, dtype=float)
    g = np.clip(req, lo, hi)
    limited = g != req
    if step:
        base = lo if np.isfinite(lo) else 0.0
        top = base + np.floor((hi - base) / step + 1e-9) * step if np.isfinite(hi) else hi
        g = np.minimum(base + np.round((g - base) / step) * step, top)
    if req.ndim == 0:
        return VgaGain(float(g), float(req), bool(limited))
    return VgaGain(g, req, limited)


def vga_gain_linear(gain_db):
    """Voltage gain of a setting in dB: 10^(gain_db / 20).

    Examples
    --------
    >>> round(float(vga_gain_linear(6.0206)), 4)
    2.0
    """
    return 10.0 ** (np.asarray(gain_db, dtype=float) / 20.0)


def vga_bandwidth_zpk(bandwidth_hz):
    """A VGA's bandwidth as one real pole with unit DC gain, for :func:`linkelf.core.operators.sampled_filters.discretize_zpk`.

    Examples
    --------
    >>> from linkelf.core.operators.filters import zpk_response
    >>> round(float(abs(zpk_response(np.array([1e9]), vga_bandwidth_zpk(1e9))[0])) ** 2, 6)
    0.5
    """
    w = 2 * np.pi * float(bandwidth_hz)
    if not w > 0:
        raise ValueError("bandwidth_hz must be positive")
    return Zpk(np.zeros(0), np.array([-w]), w)
