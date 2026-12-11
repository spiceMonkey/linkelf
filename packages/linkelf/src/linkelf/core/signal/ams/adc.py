"""Time-domain ADC: a uniform quantizer with a full scale and saturation at a clip level, and the VGA and ADC chain.

The ADC sits after the sampler and before the Rx FFE (802.3dj Annex 178A reference receiver with
quantization, 178A.1.7.6 of IEEE P802.3dj D3.3 (a draft; Figure 178A-8, the quantizer after the sampler); first proposed
in the attachment of comment #243 on D2.0). The proposed
text defines the noise, not a circuit:

- 178A-29: the step ``LSB = 2 CL / (2^N_qb - 1)``, CL the clip level and N_qb the "noise-equivalent
  quantization bits" (Table 178A-9), so N_qb need not be an integer;
- 178A-28 and 178A-43: the quantization error is uniform on [-LSB/2, LSB/2), variance LSB^2 / 12;
- 178A-29: ``CL = -P_sig_noise^-1(P_qc / 2)``, the noisy signal before the quantizer exceeding the clip
  level with probability P_qc in total (P_qc / 2 per side), where P_sig_noise is the CDF of the
  noiseless signal PDF (93A.1.7.1 on the pulse from the Tx FFE input to the quantizer) convolved with
  Gaussian noise (178A-30, 178A-31).

For integer N_qb, LSB = 2 CL / (2^N_qb - 1) is the step of a 2^N_qb-level *mid-rise* quantizer whose
outer levels are at +-CL, which is the default here (:func:`adc_new`); a mid-tread grid (a level at 0)
is an option. Inputs beyond +-CL saturate. With a fractional N_qb the grid keeps the step and the
levels within +-CL.

The ADC has a full scale F, +-F at its input, given in volts or from a rule (:func:`~linkelf.core.analysis.clipping.adc_clip_level`). A
rule that redoes CL per setting describes an ideal gain in front of a fixed range: with full scale F and a
gain g = F / CL_rule the LSB referred to the gain's input is 2 CL_rule / (2^N_qb - 1)
(:mod:`linkelf.core.signal.analog.vga`).

**Full scale and clip level**. F sets the range and the LSB, ``LSB = 2 F / (2^N_qb - 1)``. The
clip level sets where the input saturates, ``CL = F 10^(-backoff / 20)``, at or below F
(:func:`adc_backoff_clip_v`); by default the backoff is 0 and CL = F, the one number of the proposed text,
whose 178A-29 is then the formula above. With a backoff the codes above the clip level go unused, so the
quantization noise stays that of F while the signal stops at CL. The backoff is LinkElf's own setting, not
in the proposed text.

The clip level by probability has two readings: ``-CDF^-1(P_qc)``, probability P_qc on the lower tail alone,
twice the text's P_qc / 2 (notes section 3.4); and the text's own. The config sheet's
``Quantization Clip Method`` names two methods: "Slow" (the signal PDF with Gaussian noise) and "Fast" (the
peak sum |h|, a run-time option not in the text). :func:`~linkelf.core.analysis.clipping.adc_clip_level` gives both, with the per-side rule
as a choice.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.core.signal.analog.vga import vga_gain, vga_gain_linear

__all__ = ["Adc", "AdcChunk", "adc_new", "adc_quantize", "adc_levels", "adc_lsb_v", "adc_backoff_clip_v", "AdcChain",
           "AdcChainLevel", "adc_chain_level"]

_MODES = ("mid-rise", "mid-tread")


class Adc(NamedTuple):
    """An ADC: N_qb bits over +-full_scale_v (178A-29), step ``lsb_v``, outer level ``top_v`` (<= full_scale_v),
    and the input saturating at +-clip_v (<= full_scale_v)."""

    n_bits: float
    full_scale_v: float
    clip_v: float
    lsb_v: float
    mode: str
    top_v: float


class AdcChunk(NamedTuple):
    y: np.ndarray            # quantized samples
    clipped: np.ndarray      # True where |x| > clip_v (the input saturated at the clip level)


def adc_lsb_v(full_scale_v, n_bits):
    """Quantization step LSB = 2 F / (2^N_qb - 1), from the full scale (178A-29, where F is the clip level CL).

    Examples
    --------
    >>> adc_lsb_v(1.5, 2)
    1.0
    >>> round(adc_lsb_v(1.0, 6.5), 6)                   # noise-equivalent bits need not be integers
    0.022344
    """
    return 2.0 * float(full_scale_v) / (2.0 ** float(n_bits) - 1.0)


def adc_backoff_clip_v(full_scale_v, clip_backoff_db=0.0):
    """Clip level of a full scale F with a backoff: CL = F 10^(-backoff / 20).

    Parameters
    ----------
    full_scale_v : float
        Full scale F in V.
    clip_backoff_db : float, default 0
        Backoff in dB, at least 0: the clip level is at or below the full scale.

    Returns
    -------
    float
        CL in V; F itself for a backoff of 0.

    Examples
    --------
    >>> adc_backoff_clip_v(0.4)
    0.4
    >>> round(adc_backoff_clip_v(1.0, 20.0), 12)
    0.1
    """
    backoff = float(clip_backoff_db)
    if not backoff >= 0:
        raise ValueError("clip_backoff_db must be at least 0: the clip level is at or below the full scale")
    return float(full_scale_v) * 10.0 ** (-backoff / 20.0) if backoff else float(full_scale_v)


def adc_new(n_bits, full_scale_v, *, clip_backoff_db=0.0, mode="mid-rise"):
    """An ADC with ``n_bits`` noise-equivalent bits over +-``full_scale_v``.

    Parameters
    ----------
    n_bits : float
        N_qb, greater than 1; fractional values give a step between those of the integers around it.
    full_scale_v : float
        Full scale F in V, positive: the range +-F and the LSB (:func:`adc_lsb_v`).
    clip_backoff_db : float, default 0
        Where the input saturates: at +-CL = +-F 10^(-backoff / 20) (:func:`adc_backoff_clip_v`). 0: at the full scale, the proposed text's one number. The levels stay those of F, so with a backoff the
        code that holds CL is the last one used and the outer codes are not.
    mode : {"mid-rise", "mid-tread"}, default "mid-rise"
        Level grid. "mid-rise": levels at (k + 1/2) LSB, no level at 0; for integer N_qb that is 2^N_qb
        levels with the outer ones at +-F exactly. "mid-tread": levels at k LSB (a level at 0), within
        +-F: 2^N_qb - 1 levels for integer N_qb.

    Returns
    -------
    Adc

    Examples
    --------
    >>> a = adc_new(2, 1.5)
    >>> a.lsb_v, a.top_v, adc_levels(a).tolist()
    (1.0, 1.5, [-1.5, -0.5, 0.5, 1.5])
    >>> adc_levels(adc_new(2, 1.5, mode="mid-tread")).tolist()
    [-1.0, 0.0, 1.0]

    A backoff of 20 dB moves where the input saturates and leaves the step:

    >>> a = adc_new(4, 7.5, clip_backoff_db=20.0)
    >>> a.lsb_v, round(a.clip_v, 12), a.top_v
    (1.0, 0.75, 7.5)
    """
    if mode not in _MODES:
        raise ValueError(f"mode must be one of {_MODES}")
    n_bits, full_scale_v = float(n_bits), float(full_scale_v)
    if not n_bits > 1:
        raise ValueError("n_bits must be greater than 1")
    if not full_scale_v > 0:
        raise ValueError("full_scale_v must be positive")
    clip_v = adc_backoff_clip_v(full_scale_v, clip_backoff_db)
    lsb = adc_lsb_v(full_scale_v, n_bits)
    r = full_scale_v / lsb * (1 + 1e-12)               # outer level: the last grid point inside +-F
    top = lsb * (np.floor(r - 0.5) + 0.5) if mode == "mid-rise" else lsb * np.floor(r)
    return Adc(n_bits, full_scale_v, clip_v, lsb, mode, float(min(top, full_scale_v)))


def adc_levels(adc):
    """All output levels of the ADC, increasing, including any above its clip level."""
    k = int(round(adc.top_v / adc.lsb_v - (0.5 if adc.mode == "mid-rise" else 0.0)))
    half = (np.arange(-k - 1, k + 1) + 0.5) if adc.mode == "mid-rise" else np.arange(-k, k + 1)
    return adc.lsb_v * half


def adc_quantize(adc, x):
    """Quantize samples: saturate at the clip level, then round onto the level grid of the full scale.

    Stateless, so any chunk cutting gives the same output.

    Parameters
    ----------
    adc : Adc
    x : array_like
        Samples in V.

    Returns
    -------
    AdcChunk
        ``y`` (the nearest level of the saturated input; ties go up) and ``clipped``: the sample saturated, |x| above the clip
        level or held at the outer level ``top_v`` more than half an LSB from x (with a non-integer number of bits the outer
        level lies more than half an LSB inside the full scale). A sample not clipped has
        its error y - x in [-LSB/2, LSB/2] (178A-43).

    Examples
    --------
    >>> a = adc_new(2, 1.5)
    >>> b = adc_quantize(a, [-2.0, -0.2, 0.0, 0.2, 0.99, 1.7])
    >>> b.y.tolist(), b.clipped.tolist()
    ([-1.5, -0.5, 0.5, 0.5, 0.5, 1.5], [True, False, False, False, False, True])

    Saturating at +-0.75 V, a 4-bit ADC of full scale 7.5 V uses only its two middle codes:

    >>> b = adc_quantize(adc_new(4, 7.5, clip_backoff_db=20.0), [-7.0, 0.2, 7.0])
    >>> b.y.tolist(), b.clipped.tolist()
    ([-0.5, 0.5, 0.5], [True, False, True])

    With 5.5 bits the outer level is 0.389 V of a 0.4 V full scale: 0.399 V saturates there, more than half an LSB away:

    >>> a = adc_new(5.5, 0.4)
    >>> b = adc_quantize(a, [0.38, 0.399])
    >>> b.clipped.tolist(), bool(abs(b.y[1] - 0.399) > a.lsb_v / 2)
    ([False, True], True)
    """
    x = np.asarray(x, dtype=float)
    xc = np.clip(x, -adc.clip_v, adc.clip_v)
    if adc.mode == "mid-rise":
        y = adc.lsb_v * (np.floor(xc / adc.lsb_v) + 0.5)
    else:
        y = adc.lsb_v * np.floor(xc / adc.lsb_v + 0.5)
    y = np.clip(y, -adc.top_v, adc.top_v)
    clipped = (np.abs(x) > adc.clip_v) | (np.abs(y - x) > adc.lsb_v / 2 * (1 + 1e-9))     # saturated at the outer level
    return AdcChunk(y, clipped)


# ------------------------------------------------------------------ the chain in the statistical engine

class AdcChain(NamedTuple):
    """The VGA and ADC as the statistical engine reads them.

    ``full_scale_v``: the ADC's full scale F at its input; None: no fixed range, the clip level is the
    rule's (no VGA either). ``gain_db``: the requested VGA gain; None with a full scale: solved per
    candidate, g = F / CL_rule, which is the rule. ``min_db``, ``max_db``, ``step_db``: the VGA's knobs.
    ``clipping``: one of :data:`~linkelf.core.signal.analog.vga.ADC_CLIPPING`. ``clip_backoff_db``: the clip level at the ADC is
    F 10^(-backoff / 20); a solved gain puts the rule's level there.

    :attr:`source` is ``"rule"`` when the range follows the rule for every candidate (the plain rule, or
    a solved VGA) and ``"given"`` when it is fixed in volts or by a given gain.

    Examples
    --------
    >>> AdcChain(0.4).source, AdcChain(0.4, 6.0).source, AdcChain(None).source
    ('given', 'given', 'rule')
    >>> AdcChain(0.4, solved=True).source
    'rule'
    """

    full_scale_v: float | None
    gain_db: float = 0.0
    min_db: float = -np.inf
    max_db: float = np.inf
    step_db: float = 0.0
    clipping: str = "off"
    solved: bool = False
    clip_backoff_db: float = 0.0

    @property
    def source(self) -> str:
        return "given" if self.full_scale_v is not None and not self.solved else "rule"


class AdcChainLevel(NamedTuple):
    """``clip_v``: the clip level referred to the VGA's input, where the signal saturates. ``gain_db``: the
    realized gain (None with no fixed range). ``limited``: the VGA's range cut a solved gain, so the level is
    not the rule's. ``full_scale_v``: the full scale referred to the VGA's input, which sets the LSB there;
    above ``clip_v`` by the backoff."""

    clip_v: float
    gain_db: float | None
    limited: bool
    full_scale_v: float


def adc_chain_level(chain, rule_clip_v=None):
    """The clip level and full scale of a chain, referred to the VGA's input: F 10^(-backoff / 20) / g and F / g.

    Parameters
    ----------
    chain : AdcChain
    rule_clip_v : float, optional
        The rule's level for this candidate; not needed with a given gain.

    Returns
    -------
    AdcChainLevel

    Examples
    --------
    A given gain fixes the level; a solved gain lands on the rule's level at any full scale:

    >>> adc_chain_level(AdcChain(0.4, 6.0206)).clip_v.__round__(4)
    0.2
    >>> round(adc_chain_level(AdcChain(0.4, solved=True), 0.25).clip_v, 12)
    0.25
    >>> round(adc_chain_level(AdcChain(3.0, solved=True), 0.25).clip_v, 12)
    0.25
    >>> adc_chain_level(AdcChain(None), 0.25).clip_v
    0.25

    A backoff of 20 dB moves the clip level and not the full scale; a solved gain keeps the rule's level on
    the clip level, so the full scale, and with it the LSB, is 20 dB above it:

    >>> lv = adc_chain_level(AdcChain(1.0, clip_backoff_db=20.0))
    >>> round(lv.clip_v, 12), lv.full_scale_v
    (0.1, 1.0)
    >>> lv = adc_chain_level(AdcChain(1.0, solved=True, clip_backoff_db=20.0), 0.05)
    >>> round(lv.clip_v, 12), round(lv.full_scale_v, 12)
    (0.05, 0.5)
    """
    if chain.full_scale_v is None:
        return AdcChainLevel(float(rule_clip_v), None, False, float(rule_clip_v))
    f = float(chain.full_scale_v)
    clip = adc_backoff_clip_v(f, chain.clip_backoff_db)
    want = 20 * float(np.log10(clip / float(rule_clip_v))) if chain.solved else chain.gain_db
    g = vga_gain(want, min_db=chain.min_db, max_db=chain.max_db, step_db=chain.step_db)
    linear = float(vga_gain_linear(g.gain_db))
    return AdcChainLevel(clip / linear, g.gain_db, bool(g.limited and chain.solved), f / linear)
