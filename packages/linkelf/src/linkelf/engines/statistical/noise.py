"""Noise and interference for the statistical engine: noise spectra, sigma terms and the final PDF.

Three uses, all composed from the noise at the slicer (:mod:`linkelf.core.analysis.slicer_noise`,
:mod:`linkelf.core.analysis.jitter_to_voltage`, :mod:`linkelf.core.analysis.clipping`, :mod:`linkelf.core.analysis.eye`),
device noise (:mod:`linkelf.core.noise.devices`), the receiver's filters (:mod:`linkelf.core.signal.analog.filters`),
the transforms and taps (:mod:`linkelf.core.operators.transforms`, :mod:`linkelf.core.signal.dsp.taps`),
:mod:`linkelf.core.analysis.budget` and :mod:`linkelf.core.operators.distributions`:

- **spectra** (:func:`psd_rx_sources`, :func:`psd_candidate`, :func:`psd_through_rxffe`): the
  per-source noise PSDs at the slicer that the MMSE Rx FFE solves against (802.3 178A), and the
  same spectra through the chosen Rx FFE for the final figures;
- **sigma terms** for the figure of merit (:func:`rx_noise_sigma`, :func:`xtalk_icn_v`,
  :func:`calibration_noise_sigma`);
- **the final interference-and-noise PDF** (:func:`interference_pdf`, :func:`noise_and_interference`)
  from which COM is read.

**The ADC's range and clipping**. One physical chain serves every run: a VGA of gain g,
then an ADC of range +-F. Referred to the VGA's input, where the engine's pulse responses and noise are,
the clip level is F / g. The computation of COM is a configuration of that chain, not a separate path. The two
settings are independent (:class:`linkelf.core.signal.ams.adc.AdcChain`, from a profile):

- the **source of the range**: ``rule``, the clip rule per candidate, the default, equal to an
  ideal VGA in front of any fixed range; or ``given``, fixed volts or a fixed gain, which skips the
  per-candidate clip search;
- the **clipping model**, ``adc_clipping``: ``"off"``, the default: nothing saturates here, the range only
  sets the LSB. ``"tail"``: the saturation error of the signal-plus-noise PDF at the ADC
  (:func:`linkelf.core.analysis.clipping.adc_clip_tail`) is added as a noise source where the quantization noise is
  added: a white spectrum at the symbol rate through the Rx FFE in the spectra (S_cn), and in the final
  PDF a Gaussian of RMS sigma_c ||c||, with c the Rx FFE taps.

With a chain, every run reports the actual clip probability at the level in force
(``adc_clip_probability``, both tails), and a range that is given warns above P_qc in either clipping
setting. Without one (no profile setting), nothing here changes and the results are bit-identical.

**The form of the reported probability**. The report is the *at-the-ADC* form: the signal PDF of
the pulse at the ADC convolved with Gaussian noise of the RMS before the Rx FFE (:func:`_sigma_at_adc`, proposed
178A-30 and 178A-31 of IEEE P802.3dj D3.3, a draft), read at the clip level. The noise is the one the clip rule reads, with
the dual-Dirac jitter wherever the rule has it (switch ``clip_noise_dual_dirac`` of :class:`~linkelf.core.methods.TextSwitches`), and so is the saturation tail model's. That is what clips, and it matches the clips counted in the time domain.
The clip rule keeps its own form: :func:`linkelf.core.analysis.clipping.adc_clip_from_pdf` on the signal and the final
interference PDF, residual ISI and noise after the Rx FFE, which counts ISI twice and places post-FFE noise at a
pre-FFE point. That form sets the rule's level, so COM does not move; it only stops being the number reported. The
saturation error uses the at-the-ADC form as well, in the candidates and in the final step, so the two agree:
the rule's form reads sigma_c 18 times too high at 1e-5 and 3.3 times at 1e-3.
A run with every verification switch on forces ``adc_clipping="off"``, so such a run never reaches it.

A clip backoff separates two numbers that are otherwise one, the full scale and the clip level.
The quantization noise comes from the full scale, F / g; saturation, the tail model, the reported clip probability
and the warning use the clip level, F 10^(-backoff / 20) / g (:func:`linkelf.core.signal.ams.adc.adc_chain_level`).
``r.adc_clip`` and ``peak_clip`` are the clip level. With a backoff of 0 they are one number again.

**What ``"tail"`` does not model.** It keeps the variance of the saturation error and nothing else, and
treats the error as additive, white and Gaussian after the Rx FFE. The real error is a function of the
signal: it is correlated with it (a Bussgang gain term, which shrinks the cursor) and it comes in bursts
at the data patterns that reach the rails, so it is not white and its tail is not Gaussian. The model
is therefore an estimate for small clip probabilities, compared with the time-domain engine.

A function takes a verification switch, off by default, from the run's parameters or as a keyword-only parameter, and says which.
"""

from __future__ import annotations

import numpy as np
from scipy.interpolate import PchipInterpolator

from linkelf.core.operators import filters as F
from linkelf.core.signal.analog import filters as AF
from linkelf.core.operators import transforms as R
from linkelf.core.analysis import clipping as CL
from linkelf.core.noise import devices as ND
from linkelf.core.analysis import slicer_noise as SLN
from linkelf.core.analysis import jitter_to_voltage as JV
from linkelf.core.signal.dsp import taps as E
from linkelf.core.analysis import eye as EYE
from linkelf.core.analysis import budget as NB
from linkelf.core.operators import distributions as P
from linkelf.core.signal.ams.adc import adc_chain_level
from linkelf.engines.statistical import chain
from linkelf.engines.statistical._records import annex178a, fvec, quirks, truth, vec
from linkelf.engines.statistical.records import Rec

__all__ = ["pdf_of_budget", "pdf_with_gaussian", "clip_probability", "input_noise_pdf", "solved_dfe_cancelled", "solved_residual_isi", "rx_noise_ctf", "rx_noise_filter", "rx_ctf_and_lowpass", "psd_rx_sources", "tx_noise_pulse", "xtalk_sources", "psd_candidate", "psd_through_rxffe",
           "clip_rule", "given_clip", "rx_noise_sigma", "eta0_density_shape", "noise_band_beyond_hz", "xtalk_icn_v", "icn_band_limit_hz", "fom_xtalk_sigma_v", "FOM_XTALK_MODELS", "calibration_noise_sigma",
           "interference_pdf", "noise_and_interference", "gaussian_half_span", "GAUSSIAN_TAIL_FRACTION",
           "convolve"]


# ------------------------------------------------------------------ modelling choices

#: the size product (bins of one PDF times bins of the other) above which :func:`_convolve_large` takes the FFT. Below
#: it the direct sum, to the bit as before; at it the direct sum costs about 0.25 s a convolution on the machine and the
#: FFT 0.016 s. Only a walk whose bin is held at its floor
#: takes it: walks with no floor reach it too (the gate's walk of a receiver calibration's sheet, 3.3e11), and stay direct
_FFT_SIZE_PRODUCT = 1e10
#: the size product above which the walk of a link of blocks convolves by the FFTs that keep the tails (:func:`_convolve_fast`): about
#: where they and the direct sum cost the same, from 1e8 on x86 to 1e9 on an Apple M-series chip. One value for every machine, so that a link's
#: figures do not depend on it
_FAST_SIZE_PRODUCT = 5e8


def _fft_convolve(a, b) -> np.ndarray:
    """The linear convolution of two PDFs' masses by FFT, each bin clipped at 0 and the whole scaled back to the mass
    the direct sum gives.

    The FFT is of the next length at or above ``a.size + b.size - 1`` that factors into small primes (:func:`scipy.fft.next_fast_len`),
    so the circular convolution holds the linear one with no wrap. Its rounding error is about 1e-16 of the largest bin wherever a
    bin is: a bin whose true mass is 0, or below that error, comes out a little either side of 0. Those below 0 are set to 0, which
    adds their mass (about 1e-16 of the total on a floored walk's PDFs), and the PDF is then scaled by the sums' product over its own
    sum, sum(a) sum(b) being the mass the direct convolution keeps, so that it still sums to the product of the two PDFs' masses (to 1
    for two PDFs): the mass the clip added is taken back from every bin in proportion."""
    import scipy.fft

    n = scipy.fft.next_fast_len(a.size + b.size - 1, real=True)
    y = scipy.fft.irfft(scipy.fft.rfft(a, n) * scipy.fft.rfft(b, n), n)[: a.size + b.size - 1]
    y = np.maximum(y, 0.0)
    total = float(np.sum(a)) * float(np.sum(b))
    got = float(np.sum(y))
    return y * (total / got) if got > 0 else y


def convolve(a, b, *, snap_to_grid=False):
    """PDF of the sum of two independent interference terms (:func:`linkelf.core.operators.distributions.pdf_convolve`).

    ``snap_to_grid``: verification switch (``noise-conv-grid-snap``), passed to
    :func:`linkelf.core.operators.distributions.pdf_convolve`. True rounds the summed start to the bin grid.

    Always the direct sum. A walk whose PDFs' bin is held at its floor convolves its budget's large PDFs by FFT instead
    (:func:`_convolve_large`)."""
    return P.pdf_convolve(a, b, snap_to_grid=snap_to_grid)


def _convolve_large(a, b, *, snap_to_grid=False):
    """:func:`convolve`, but two PDFs whose sizes multiply to more than :data:`_FFT_SIZE_PRODUCT` are convolved by FFT
    (:func:`_fft_convolve`: each bin clipped at 0, the clipped mass taken back so the PDF sums as the direct sum's does):
    the same values within about 1e-16 of the largest bin, in a small part of the time (2.4 million bins by 120,000: 5 s direct, 0.04 s
    by FFT). Below that, the direct sum, to the bit. Only a walk whose bin is held at its floor
    (:func:`~linkelf.engines.statistical.candidate.pdf_bin`, a sampling instant far from the pulse's main cursor) takes it, for its
    budget's PDFs (:func:`_pdf_of_budget`): a figure read far down a tail can see the FFT's rounding, about 1e-16 of the peak a bin
    summed over millions of bins (on the gate's walk of a receiver calibration's sheet, 1.5 million bins by 218,000 with no floor, COM
    moved by 1e-7 dB), which a floored walk's figure, already coarser than the text's step, does not resolve.

    ``snap_to_grid``: verification switch (``noise-conv-grid-snap``), as in :func:`convolve`; by FFT it sets where the
    sum starts, which is where the direct sum would start."""
    if a.y.size * b.y.size <= _FFT_SIZE_PRODUCT:
        return P.pdf_convolve(a, b, snap_to_grid=snap_to_grid)
    return _placed(a, b, _fft_convolve, snap_to_grid)


def _selected(table, index, reference_size):
    t = vec(table)
    return t[index] if t.size == reference_size else t[0]


def rx_noise_ctf(f_hz, g_dc_db, g_dc2_db, par, *, without_shelf=False, first_element=False):
    """H_ctf on the path of the receiver noise: the CTLE of the setting evaluated, as Eq. (93A-35) integrates it.

    The setting is the table entry with that gain; its zero and pole frequencies are used. A CL120e setting holds its
    low-frequency shelf (f_HP_Z, f_HP_P), the one the signal crosses. With no low-frequency values (CL93) the second stage
    is unity (802.3-2022 93A.1.4.3).

    Parameters
    ----------
    f_hz : numpy.ndarray
    g_dc_db, g_dc2_db : float
        The setting's gains.
    par : Parameters
    without_shelf : bool, default False
        Verification switch (``noise-srn-ctf-cl120e``). True writes a CL120e setting as the two gains and
        f_HP of the CL120d table, so that its shelf is left out.
    first_element : bool, default False
        Verification switch (``noise-ctle-first-element``). True takes the first table entry's frequencies,
        and with no low-frequency values stops with an error.

    Returns
    -------
    numpy.ndarray
    """
    g = vec(par.ctle.g_dc_db)
    if par.ctle.kind == "CL120e" and not without_shelf:
        main, shelf = chain.ctle_settings(par, 1 if first_element else int(np.argmin(np.abs(g - g_dc_db))) + 1)
        return chain.ctle_response(f_hz, *shelf) * chain.ctle_response(f_hz, *main[:3], g_dc_db)
    if first_element:
        first = lambda x: np.atleast_1d(np.asarray(x)).ravel(order="F")[0]  # noqa: E731
        return AF.rx_ctf(f_hz, g_dc_db, g_dc2_db, first(par.ctle.f_z_hz), first(par.ctle.f_p1_hz), first(par.ctle.f_p2_hz),
                        first(par.ctle.f_hp_hz))
    i = int(np.argmin(np.abs(g - g_dc_db)))
    hp = vec(0 if par.ctle.g_dc2_db is None else par.ctle.g_dc2_db)
    if vec(par.ctle.f_hp_hz).size == 0:  # 93A.1.4.3: no low-frequency values, so g_DC2 = 0 and f_LF = 1, a unity second stage
        g_dc2_db, f_lf_hz = 0.0, 1.0
    else:
        f_lf_hz = _selected(par.ctle.f_hp_hz, int(np.argmin(np.abs(hp - g_dc2_db))), hp.size)
    return AF.rx_ctf(f_hz, g_dc_db, g_dc2_db, _selected(par.ctle.f_z_hz, i, g.size), _selected(par.ctle.f_p1_hz, i, g.size),
                    _selected(par.ctle.f_p2_hz, i, g.size), f_lf_hz)


def rx_noise_filter(par, f_hz, *, butterworth_only=False):
    """H_r on the path of the receiver noise S_rn: the receiver's filters the signal takes
    (:func:`~linkelf.engines.statistical.chain.rx_filters`, as ``par.rx`` selects them).

    P802.3dj D3.3 Equation (178A-19) (a draft) filters eta_0 with H_r of IEEE Std 802.3-2022 Equation (93A-20), the receiver's
    filter, the one the signal crosses in Equation (93A-19); a parameter set that gives the receiver other filters (a
    Bessel-Thomson, a raised cosine, or no Butterworth) gives them to the noise as well.

    ``butterworth_only``: verification switch (``noise-srn-butterworth-only``). True takes the fourth-order
    Butterworth of Equation (93A-20) at ``f_r`` whatever the signal takes (:func:`linkelf.core.signal.analog.filters.rx_lowpass`).
    """
    alone = truth(par.rx.butterworth) and not truth(par.rx.bessel_thomson) and not truth(par.rx.raised_cosine)
    if butterworth_only or alone:          # the Butterworth alone: Equation (93A-20) as printed, chain.rx_filters' to round-off
        return AF.rx_lowpass(f_hz, par.rx.f_r * par.signal.f_baud_hz)
    return chain.rx_filters(par, f_hz)


def _rx_chain(f_hz, g_dc_db, g_dc2_db, par, q):
    """Rx CTF and noise filter of the CTLE setting with gains ``g_dc_db`` and ``g_dc2_db`` (:func:`rx_noise_ctf` and
    :func:`rx_noise_filter`, with their switches from ``q``)."""
    H_ctf = rx_noise_ctf(f_hz, g_dc_db, g_dc2_db, par, without_shelf=q.srn_cl120d_form, first_element=q.ctle_first_element)
    return H_ctf, rx_noise_filter(par, f_hz, butterworth_only=q.srn_butterworth_only)


def rx_ctf_and_lowpass(f_hz, g_dc_db, g_dc2_db, par):
    """The receiver CTF and noise low-pass of a CTLE setting.

    A verification switch (``noise-ctle-first-element``),
    see :func:`_rx_chain`."""
    return _rx_chain(np.asarray(f_hz, dtype=float), g_dc_db, g_dc2_db, par, quirks(par))


class CandidateMemo:
    """What the search's candidates share, so that it is computed once: results stored by their inputs,
    the same numbers. One per CTLE setting: the Tx noise spectrum by sampling phase. Sampling offsets a
    whole UI apart have the same phase, so within a Tx FFE setting the ADC clip level repeats too, by
    phase and noise RMS, and so does the saturation error at a clip level; :meth:`next_tx_ffe` forgets
    those."""

    def __init__(self):
        self.tx_noise = {}  # phase: (S_tn, S_tn_rms)
        self.clip = {}  # (phase, sigma): clip level
        self.tail = {}  # (phase, sigma, clip level): AdcClipTail

    def next_tx_ffe(self):
        self.clip.clear()
        self.tail.clear()


def _sigma_at_adc(r, *, dual_dirac=False):
    """RMS of the noise at the ADC: every Gaussian source before the Rx FFE, the jitter by its random part (sigma_ga of IEEE
    P802.3dj D3.3 Equation (178A-31), a draft, but for the dual-Dirac jitter).

    ``dual_dirac``: switch ``clip_noise_dual_dirac`` of :class:`~linkelf.core.methods.TextSwitches`, which :func:`clip_rule` passes on
    (on by default in a run whose annex is 178A). True takes the jitter's noise whole, S_jn of Equation (178A-24) with
    the dual-Dirac and the random jitter, as Equation (178A-31) has it."""
    jitter = r.S_jn_rms if dual_dirac else r.S_rj_rms
    return np.sqrt(r.S_in_rms**2 + r.S_rn_rms**2 + r.S_xn_rms**2 + r.S_tn_rms**2 + jitter**2)


def clip_probability(par, *, halved=None) -> float:
    """The probability the quantization clipping amplitude is read at, on the lower tail of the noisy signal: ``P_qc``, or
    ``P_qc / 2`` as IEEE P802.3dj D3.3 178A.1.7.6 has it (Equation (178A-29): the cumulative distribution at -V_qc is P_qc / 2;
    a draft).

    ``halved``: switch ``clip_probability_halved`` of :class:`~linkelf.core.methods.TextSwitches`; None takes the run's
    (``par.run.text_switches``: on by default in a run whose annex is 178A; unset, off).

    Examples
    --------
    >>> from linkelf.core.parameters import Parameters
    >>> par = Parameters()
    >>> par.rx.p_qc = 1e-7
    >>> clip_probability(par), clip_probability(par, halved=True)
    (1e-07, 5e-08)
    """
    halved = annex178a(par).clip_probability_halved if halved is None else halved
    return par.rx.p_qc / 2 if halved else par.rx.p_qc


def _clip_noise(r, H2, par, chans, cursor, num_ui, M, memo):
    """The saturation error of the candidate as a noise source (``adc_clipping="tail"``), in S_qn, where the
    quantization noise is; its own part is ``S_cn``, and ``sigma_clip_at_adc`` its RMS per sample.

    The noise at the ADC is the one the clip rule reads (:func:`_sigma_at_adc` with the run's switch ``clip_noise_dual_dirac`` of
    :class:`~linkelf.core.methods.TextSwitches`, Equation (178A-31))."""
    q = quirks(par)
    sigma = float(_sigma_at_adc(r, dual_dirac=annex178a(par).clip_noise_dual_dirac))
    key = (cursor % M, sigma, float(r.adc_clip))
    tail = None if memo is None else memo.tail.get(key)
    if tail is None:
        h_q = R.symbol_spaced(chans[0].pulse_response_w_CFT_TXFFE_noRxFFE, cursor % M, M, num_ui)
        tail = CL.adc_clip_tail_at(h_q, int(par.signal.n_levels), par.noise.bin_v, sigma, r.adc_clip,
                                  drop_small_cursors=q.drop_small_cursors)
        if memo is not None:
            memo.tail[key] = tail
    r.sigma_clip_at_adc = tail.sigma_v
    r.S_cn = np.full(int(num_ui), tail.sigma_v**2 / par.signal.f_baud_hz) * H2
    r.S_qn = r.S_qn + r.S_cn


def clip_rule(r, par, chans, cursor, num_ui, M, *, signal_rms=True, memo=None):
    """The ADC clip level by the run's rule, on ``r.adc_clip``: the probability ``par.rx.p_qc`` of the signal and the
    Gaussian noise at the ADC (IEEE P802.3dj D3.3 178A.1.7.6, Equations (178A-29) to (178A-31), a draft), ``clip_method =
    "slow"``, or the peak of the pulse at the ADC. Switches of :class:`~linkelf.core.methods.TextSwitches` (``par.run.text_switches``,
    both on by default in a run whose annex is 178A): ``clip_probability_halved`` reads the level at ``P_qc / 2``
    (:func:`clip_probability`), ``clip_noise_dual_dirac`` holds the dual-Dirac jitter in the Gaussian noise (:func:`_sigma_at_adc`).

    The inputs exist once the noise spectra do, so :func:`_quantization_source` calls this from inside. ``signal_rms``
    and ``memo``: see there."""
    q = quirks(par)
    a178 = annex178a(par)
    if str(par.rx.clip_method).lower() != "slow":
        r.adc_clip = CL.adc_clip_peak_v(R.symbol_spaced(chans[0].pulse_response_w_CFT_TXFFE_noRxFFE, cursor % M, M,
                                                       num_ui))
    else:
        sigma = _sigma_at_adc(r, dual_dirac=a178.clip_noise_dual_dirac)
        key = (cursor % M, float(sigma))
        if memo is not None and key in memo.clip:
            r.adc_clip = memo.clip[key]
        else:
            h_q = R.symbol_spaced(chans[0].pulse_response_w_CFT_TXFFE_noRxFFE, cursor % M, M, num_ui)
            clip = CL.adc_clip_at_probability(h_q, int(par.signal.n_levels), par.noise.bin_v, sigma, clip_probability(par),
                                             drop_small_cursors=q.drop_small_cursors,
                                             sequential_sum=q.rms_sequential_sum, rms=signal_rms)
            if signal_rms:
                r.ctle_signal_sigma = clip.signal_rms_v
            r.adc_clip = clip.clip_v
            if memo is not None:
                memo.clip[key] = clip.clip_v


def given_clip(r, par, chans, cursor, num_ui, M, *, signal_rms=True, memo=None):
    """The ADC's range is given (``source="given"``): no clip level to search for, in a candidate of the search."""


def _quantization_source(r, par, chans, cursor, num_ui, M, delta_f, H2, *, signal_rms=True, memo=None, clip=None):
    """ADC quantization noise PSD at the slicer. It passes the Rx FFE, ``H2``, like every other source.
    A verification switch (``noise-qn-not-rxffe``): the
    noise then does not pass the Rx FFE.

    ``signal_rms=False`` (the search's candidates) leaves out ``ctle_signal_sigma``, the RMS of signal
    plus noise at the ADC that only the final spectra report: the clip level alone needs only the
    lowest bins of the signal PDF (:func:`linkelf.core.analysis.clipping.adc_clip_at_probability`). ``memo``: the
    :class:`CandidateMemo` of the candidate's CTLE and Tx FFE setting.

    ``par.run.adc_chain`` (see the module notes): the clip level is the chain's, and the
    noise comes from its full scale; a given range skips the candidate's clip search, and
    ``adc_clipping="tail"`` adds the saturation error at the clip level (:func:`_clip_noise`). Absent, this
    is the clip rule per candidate.

    ``clip``: the clip solver, the search's named one; None takes :func:`clip_rule`, or :func:`given_clip` for a
    candidate of a given range. It runs here, at the stage where its inputs exist."""
    q = quirks(par)
    if q.qn_not_through_rxffe:
        H2 = 1
    if par.rx.n_qb == 0:
        r.S_qn, r.S_qn_rms = 0, 0
        return
    chain = par.run.adc_chain
    if clip is None:
        clip = given_clip if chain is not None and chain.source == "given" and not signal_rms else clip_rule
    clip(r, par, chans, cursor, num_ui, M, signal_rms=signal_rms, memo=memo)
    full_scale = r.get("adc_clip")                                        # the rule's one number, COM's
    if chain is not None:
        level = adc_chain_level(chain, full_scale)
        r.adc_clip, full_scale = level.clip_v, level.full_scale_v
    r.S_qn = ND.quantization_noise(full_scale, par.rx.n_qb, par.signal.f_baud_hz, num_ui).psd_v2_per_hz * H2
    if chain is not None and chain.clipping == "tail":
        _clip_noise(r, H2, par, chans, cursor, num_ui, M, memo)
    r.S_qn_rms = SLN.psd_rms_v(r.S_qn, delta_f)


def _quantization_pdf(pdf, lsb_v, taps, par, q):
    """Quantization noise PDF after the Rx FFE on the bin width of ``pdf``
    (:func:`linkelf.core.analysis.slicer_noise.quantization_noise_pdf`).

    ``q.qn_skip_cursor`` is a verification switch (``noise-qn-cursor-skip``): it leaves out the
    cursor tap.

    ``q.qn_stretched_uniform`` is a verification switch (``noise-qn-stretched-uniform``): it uses
    a uniform PDF on the interference PDF's grid, stretched by each tap."""
    return SLN.quantization_noise_pdf(lsb_v, vec(taps), pdf.bin_v,
                                    skip_tap=int(par.ffe.pre_len) if q.qn_skip_cursor else None,
                                    grid=pdf if q.qn_stretched_uniform else None,
                                    overwrite_end_bins=q.stretch_overwrite_ends)


# ------------------------------------------------------------------ continuous noise forms

def _injected_noise(f_hz, par, sigma):
    ref = str(par.calibration.rit_ref).lower()
    if ref == "clause_178":
        return ND.injected_noise_flat(f_hz, par.signal.f_baud_hz, sigma)
    if ref in ("clause_179", "annex_176d"):
        return ND.injected_noise_highpass(f_hz, par.signal.f_baud_hz, par.noise.f_hp_hz, sigma)
    raise ValueError(f'unsupported RIT reference "{ref}"')


def _unwrap(phase):
    d = np.diff(phase)
    dc = np.mod(d + np.pi, 2 * np.pi) - np.pi
    dc = np.where((dc == -np.pi) & (d > 0), np.pi, dc)
    corr = np.where(np.abs(d) < np.pi, 0.0, np.round((dc - d) / (2 * np.pi)))
    return np.r_[phase[:1], phase[1:] + 2 * np.pi * np.cumsum(corr)]


def _h_interp(s21, f_old, f_new, f_b):
    """pchip of dB magnitude and unwrapped phase onto ``f_new``, zero above f_b / 2."""
    s21 = vec(s21)
    with np.errstate(divide="ignore"):
        mag_db = 20 * np.log10(np.abs(s21))
    phase = np.where(s21 == 0, 0.0, np.angle(s21))
    f_old, f_new = fvec(f_old), np.asarray(f_new, dtype=float)
    ph = PchipInterpolator(f_old, _unwrap(phase))(f_new)
    with np.errstate(over="ignore", invalid="ignore"):
        mag = 10.0 ** (PchipInterpolator(f_old, mag_db)(f_new) / 20)
        h = mag * np.cos(ph) + 1j * (mag * np.sin(ph))
    h[np.isinf(h)] = 0
    inside = np.flatnonzero(f_new <= f_b / 2)
    if inside.size:
        h[inside[-1] + 1:] = 0
    return h


def _grid_sizes(par):
    """UIs, samples per UI and frequency step of the noise spectra."""
    return int(par.ffe.noise_ui), int(par.signal.samples_per_ui), par.signal.f_baud_hz / par.ffe.noise_ui


def _grid(par):
    """:func:`_grid_sizes` and the frequency axis."""
    num_ui, M, delta_f = _grid_sizes(par)
    return num_ui, M, delta_f, np.arange(num_ui * M // 2 + 1) * delta_f


def psd_rx_sources(par, chans, g_dc_db, g_dc2_db) -> Rec:
    """Receiver and injected (calibration) noise PSDs of a CTLE setting, folded to the UI rate.

    The injected noise (``par.calibration.psd``) is S_in of P802.3dj D3.3 178A.1.7.5 (a draft), Equations (178A-26) and (178A-27):
    the noise generator's density through H_21 of its path, H_r and H_ctf. H_21 (``H_noise``) is the last channel's ``sdd21p``:
    the measured noise network cascaded with the receiver's model and closed with Gamma_1 = 0 and no transmitter filter
    (:func:`~linkelf.engines.statistical.channels.transmitter_closing`), carried to the noise grid (:func:`_h_interp`).

    Returns a record with ``fvec``, ``S_rn``, ``S_rn_rms``, ``S_in``, ``S_in_rms`` (and
    ``H_noise`` with ``par.calibration.psd``).
    """
    num_ui, M, delta_f, fv = _grid(par)
    r = Rec(fvec=fv)
    H_ctf, H_rx = _rx_chain(fv, g_dc_db, g_dc2_db, par, quirks(par))
    r.S_rn = SLN.fold_to_ui_rate(SLN.rx_noise_psd(par.noise.eta_0_v2_per_ghz / 1e9, H_ctf, H_rx), num_ui, M)  # eta_0 in V^2/GHz
    r.S_rn_rms = SLN.psd_rms_v(r.S_rn, delta_f)
    if truth(par.calibration.psd):
        r.H_noise = _h_interp(chans[-1].sdd21p, chans[0].faxis, fv, par.signal.f_baud_hz)
        ns = _injected_noise(fv, par, par.run.sigma_ns_v)
        r.S_in = SLN.fold_to_ui_rate(SLN.injected_noise_psd(ns, r.H_noise, H_ctf, H_rx), num_ui, M)
        r.S_in_rms = SLN.psd_rms_v(r.S_in, delta_f)
    else:
        r.S_in, r.S_in_rms = 0, 0
    return r


def xtalk_sources(par, chans) -> Rec:
    """Crosstalk PSD of the aggressors (each at its own worst phase) and their phases (1-based).

    Depends only on the aggressors' pulse responses (``pulse_response_w_CFT_TXFFE_noRxFFE``), so
    the search computes it once per Tx FFE setting.
    """
    num_ui, M, delta_f = _grid_sizes(par)
    power = P.pam_power(par.signal.n_levels)
    n_ch = len(chans) - 1 if truth(par.calibration.psd) else len(chans)
    r = Rec(S_xn=0)
    if n_ch == 1:
        r.iphase, r.S_xn_rms = 1, 0
        return r
    iphase = np.zeros(n_ch)
    for x in range(1, n_ch):
        s = SLN.xtalk_psd(chans[x].pulse_response_w_CFT_TXFFE_noRxFFE, M, num_ui, power, par.signal.f_baud_hz)
        iphase[x] = s.phase + 1
        r.S_xn = s.psd_v2_per_hz + r.S_xn
    r.iphase, r.S_xn_rms = iphase, SLN.psd_rms_v(r.S_xn, delta_f)
    return r


def tx_noise_pulse(chans, par):
    """The THRU pulse the Tx noise is shaped by: CTLE output without Tx FFE (one per CTLE setting)."""
    if truth(par.file.td_input) and "ctle_pulse_response" in chans[0]:
        return chans[0].ctle_pulse_response
    return R.boxcar_pulse(chans[0].ctle_imp_response, int(par.signal.samples_per_ui))


def psd_candidate(rx, xt, h, cursor_1based, par, chans, tx_pulse=None, *, memo=None, clip=None) -> Rec:
    """Every noise PSD at the slicer for one candidate setting, before the Rx FFE.

    Parameters
    ----------
    rx : Rec
        :func:`psd_rx_sources` of the candidate's CTLE setting.
    xt : Rec
        :func:`xtalk_sources` of its Tx FFE setting.
    h : array_like
        THRU pulse response (with CTLE and Tx FFE).
    cursor_1based : int
        Sampling instant (1-based sample of ``h``).
    tx_pulse : array_like, optional
        :func:`tx_noise_pulse` of the CTLE setting (computed when not given).
    memo : CandidateMemo, optional
        The search's memo of this CTLE and Tx FFE setting.
    clip : callable, optional
        The ADC clip solver (:func:`clip_rule`, :func:`given_clip`); None chooses as :func:`_quantization_source` does.

    Returns
    -------
    Rec
        ``S_rn``, ``S_in``, ``S_xn``, ``S_tn``, ``S_jn``, ``S_rj_jn``, ``S_qn`` and their RMS values,
        ``S_n`` (their sum) and ``S_n_rms``, ``iphase``, ``fvec``; ``adc_clip`` with an ADC (not the
        RMS ``ctle_signal_sigma``, which :func:`psd_through_rxffe` gives for the chosen setting).
    """
    num_ui, M, delta_f = _grid_sizes(par)
    power = P.pam_power(par.signal.n_levels)
    r = Rec(rx)
    r.S_xn, r.iphase, r.S_xn_rms = xt.S_xn, xt.iphase, xt.S_xn_rms
    cursor = int(cursor_1based) - 1
    tn = None if memo is None else memo.tx_noise.get(cursor % M)
    if tn is None:
        pulse = tx_noise_pulse(chans, par) if tx_pulse is None else tx_pulse
        S_tn = SLN.tx_noise_psd(pulse, cursor % M, M, num_ui, par.run.snr_tx_db, par.signal.f_baud_hz,
                              symbol_power=power ** par.tx.snr_tx_on_signal)
        tn = S_tn, SLN.psd_rms_v(S_tn, delta_f)
        if memo is not None:
            memo.tx_noise[cursor % M] = tn
    r.S_tn, r.S_tn_rms = tn
    span = int(par.dfe.n_taps) if truth(par.noise.limit_jitter_to_dfe_span) else None
    h_j = JV.jitter_response(h, cursor, M, num_ui, dfe_span_ui=span)
    # all jitter and its random part: one spectrum of h_j for both (the same numbers as two calls)
    r.S_jn, r.S_rj_jn = JV.jitter_to_voltage_psd(h_j, [np.hypot(par.noise.a_dd_ui, par.noise.sigma_rj_ui), par.noise.sigma_rj_ui], power,
                                                par.signal.f_baud_hz)
    r.S_jn_rms = SLN.psd_rms_v(r.S_jn, delta_f)
    r.S_rj_rms = SLN.psd_rms_v(r.S_rj_jn, delta_f)
    _quantization_source(r, par, chans, cursor, num_ui, M, delta_f, 1, signal_rms=False, memo=memo, clip=clip)
    r.S_n = r.S_rn + r.S_tn + r.S_xn + r.S_jn + r.S_qn + r.S_in
    r.S_n_rms = SLN.psd_rms_v(r.S_n, delta_f)
    return r


def psd_through_rxffe(psd, h, cursor_1based, rx_ffe, par, chans, *, receiver_only=False, dfe_taps=None) -> Rec:
    """The candidate's spectra through the chosen Rx FFE, with the residual ISI (final figures).

    With ``receiver_only`` only the receiver and injected noise pass (the first call, before the
    Tx FFE is applied); otherwise crosstalk, Tx, jitter and quantization noise, the residual ISI
    spectrum ``S_isi``, the Gaussian part ``S_G`` and ``Sn_rho`` are added.

    ``dfe_taps``: the feedback coefficients the residual ISI subtracts, relative to the cursor. None: each post-cursor clipped to
    its limit. Switch ``isi_with_solved_dfe`` of :class:`~linkelf.core.methods.TextSwitches` (on by default in a run whose annex is
    178A) gives ``b_lim`` of the minimum-MSE solve (IEEE P802.3dj D3.3 Equations (178A-42), (178A-56); a draft).
    """
    num_ui, M, delta_f, fv = _grid(par)
    power = P.pam_power(par.signal.n_levels)
    r = Rec(psd)
    r.fvec = fv
    H2 = R.mirror_spectrum(E.rxffe_power_response(r.w, par.ffe.cmx, fv[: num_ui // 2 + 1], par.signal.f_baud_hz))
    r.H_rxffe_2 = H2

    def through(*names):
        for name in names:
            r[name] = r[name] * H2
            r[name + "_rms" if name != "S_rj_jn" else "S_rj_rms"] = SLN.psd_rms_v(r[name], delta_f)

    if receiver_only:
        through("S_rn", "S_in")
        return r
    cursor = int(cursor_1based) - 1
    through("S_xn", "S_tn", "S_jn", "S_rj_jn")
    _quantization_source(r, par, chans, cursor, num_ui, M, delta_f, H2)
    r.S_n = r.S_rn + r.S_tn + r.S_xn + r.S_jn + r.S_qn + r.S_in
    r.S_n_rms = SLN.psd_rms_v(r.S_n, delta_f)
    if dfe_taps is None:
        hisi = E.residual_isi_response(h, cursor, M, num_ui, int(par.dfe.n_taps), vec(par.dfe.bmax), vec(par.dfe.bmin))
    else:
        hisi = solved_residual_isi(h, cursor, M, num_ui, dfe_taps)
    r.S_isi = SLN.response_psd(hisi, power, par.signal.f_baud_hz)
    r.S_isi_rms = SLN.psd_rms_v(r.S_isi, delta_f)
    r.S_G = r.S_tn + r.S_rj_jn + r.S_rn + r.S_in
    r.S_G_rms = SLN.psd_rms_v(r.S_G, delta_f)
    r.Sn_rho = r.S_isi + r.S_n
    r.Sn_rho_rms = SLN.psd_rms_v(r.Sn_rho, delta_f)
    return r


# ------------------------------------------------------------------ sigma terms

def eta0_density_shape(par, f_hz) -> np.ndarray:
    """The relative shape of the receiver's input noise density on ``f_hz``: 1, or with the sheet's ``USE_ETA0_PSD`` the
    sinc^2 shape the sheet's density takes (H_sy)."""
    f = np.asarray(f_hz, dtype=float)
    if truth(par.noise.use_eta0_psd):
        fspike = 1e9
        return np.sinc(np.sqrt(2) * (f - fspike) / fspike) ** 2
    return np.ones(f.size)


def noise_band_beyond_hz(par, f_hz) -> np.ndarray:
    """The frequencies past a channel's grid up to the sampling grid's Nyquist frequency M f_b / 2, at the grid's own step, where the
    receiver noise of Equation (93A-35) is integrated through the analytic filters alone.

    Equation (93A-35) integrates eta_0 |H_r H_ctf|^2 from 0 to infinity, and neither filter needs the channel file: past its last
    frequency only they remain. M f_b / 2 is where the receiver noise of Annex 178A ends too (S_rn of P802.3dj D3.3 178A.1.7.1, on
    the noise grid); past it the fourth-order H_r has taken the integrand down by more than 150 dB.

    Examples
    --------
    >>> from linkelf.core.parameters import Parameters
    >>> par = Parameters()
    >>> par.signal.f_baud_hz, par.signal.samples_per_ui = 1e9, 4
    >>> noise_band_beyond_hz(par, [0.0, 0.5e9, 1.0e9]).tolist()
    [1500000000.0, 2000000000.0]
    """
    f = np.asarray(f_hz, dtype=float).ravel()
    top = int(par.signal.samples_per_ui) * par.signal.f_baud_hz / 2
    if f.size < 2 or f[-1] >= top:
        return np.zeros(0)
    step = f[-1] - f[-2]
    return f[-1] + step * np.arange(1, int(np.floor((top - f[-1]) / step * (1 + 1e-12))) + 1)


def rx_noise_sigma(chans, par, H_sy, H_r, H_ctf, *, shape_squared=False, ac_cm_noise=False, file_grid_only=False,
                   ctf_beyond=None) -> float:
    """RMS receiver noise sigma_N of Equation (93A-35): eta_0 through H_r and the CTF.

    The integral runs to the sampling grid's Nyquist frequency M f_b / 2: on the channel file's frequencies with ``H_r`` and
    ``H_ctf``, and past the file's last frequency (:func:`noise_band_beyond_hz`) through H_r of the receiver's filters
    (:func:`~linkelf.engines.statistical.chain.rx_filters`) and ``ctf_beyond``, the CTLE of the setting there:
    its values on those frequencies, or a function that gives them.
    The density shape H_sy applies linearly (:func:`eta0_density_shape` past the file).

    ``shape_squared``: verification switch (``noise-eta0-shape-squared``). True squares H_sy.

    ``file_grid_only``: verification switch (``noise-sigma-n-file-grid``). True integrates over the channel file's
    frequencies only.

    ``ac_cm_noise``: verification switch (``noise-ac-cm-in-sigma-n``). True adds, with a sheet's ``AC_CM_RMS``, the
    common-mode noise converted by each path (:func:`linkelf.core.analysis.budget.common_mode_noise_rms_v`) to sigma_N. Equation
    (93A-35) has eta_0 alone, and common mode is outside LinkElf's present scope, so by default it is not.

    Raises
    ------
    ValueError
        No ``ctf_beyond`` for a grid that ends below M f_b / 2, unless ``file_grid_only``.
    """
    f_hz = fvec(chans[0].faxis)
    H = vec(H_r) * vec(H_ctf)
    shape = fvec(H_sy)
    if not file_grid_only:
        f_out = noise_band_beyond_hz(par, f_hz)
        if f_out.size:
            ctf_out = ctf_beyond(f_out) if callable(ctf_beyond) else ctf_beyond
            if ctf_out is None or np.size(ctf_out) != f_out.size:
                raise ValueError("sigma_N past the channel's grid needs the CTF there (ctf_beyond, on noise_band_beyond_hz)")
            f_hz = np.concatenate([f_hz, f_out])
            H = np.concatenate([H, chain.rx_filters(par, f_out) * vec(ctf_out)])
            shape = np.concatenate([shape, eta0_density_shape(par, f_out)])
    if shape_squared:
        shape = np.square(shape)
    sigma_n = NB.rx_noise_rms_v(f_hz, par.noise.eta_0_v2_per_ghz / 1e9, H, psd_shape=shape)  # eta_0 in V^2/GHz
    if not ac_cm_noise or np.sum(par.noise.ac_cm_rms_v) == 0:
        return float(sigma_n)
    f_hz = fvec(chans[0].faxis)
    H = vec(H_r) * vec(H_ctf)
    shape = np.square(fvec(H_sy)) if shape_squared else fvec(H_sy)
    paths = np.array([np.abs(vec(ch.sdc21)) for ch in chans])
    sigma_cm = NB.common_mode_noise_rms_v(f_hz, par.run.ac_cm_rms_v, paths, par.noise.ac_cm_max_hz, H=H, psd_shape=shape)
    return NB.noise_rss_v([sigma_n, sigma_cm])


def xtalk_icn_v(tx_taps, par, chans, rx_taps=None, *, unsquared_equalizers=False, normalize_by_f2=False,
                band_limit_hz=None) -> float:
    """Integrated crosstalk noise at the slicer through the Tx (FEXT) and Rx FFE (RSS of FEXT and NEXT).

    The variance is the phase average of the symbol-spaced variance of IEEE Std 802.3-2022 Equations (93A-33) and (93A-34): by
    Parseval, the variance of an aggressor's pulse sampled once per UI, averaged over the sampling phase, is
    sigma_X^2 (2 / f_b) times the integral over positive frequencies of |A_k T_b sinc(f T_b) H_k(f)|^2, so the integral is
    normalized by the symbol rate f_b (:func:`linkelf.core.analysis.slicer_noise.integrated_xtalk_v`).

    The sum ends at the first frequency above the band limit: ``band_limit_hz``, else the run's
    ``par.noise.icn_band_limit_hz``, else f_b. Equation (93A-33) has no band limit; f_b is the first null of the transmitted
    spectrum's sinc^2(f T_b), where the main lobe ends, and beyond it the integrand is its side lobes through the receiver's
    filters.

    ``unsquared_equalizers``: verification switch (``noise-xtalk-weight``), passed to
    :func:`linkelf.core.analysis.slicer_noise.xtalk_power_weight`. True weights with the equalizer responses as magnitudes, not
    squared.

    ``normalize_by_f2``: verification switch (``noise-icn-normalization``). True normalizes the integral by the
    sheet's f_2 (``par.file.f_2_hz``) in place of f_b, which scales the variance by f_b / f_2.

    Raises
    ------
    ValueError
        With pulse-response input: the integral needs each aggressor's transfer function, and a pulse record gives a
        spectrum normalized by that record's own step response (a crosstalk channel has next to none), each on its own
        frequency step, so the sum is not defined. The worst-phase model takes the pulses themselves.
    RuntimeError
        A crosstalk channel whose type is neither ``"FEXT"`` nor ``"NEXT"``: its noise is not defined.
    """
    if truth(par.file.td_input):
        raise ValueError("the integrated crosstalk noise is not defined for pulse-response input: each record's spectrum "
                         "is normalized by its own step response; use the worst-phase crosstalk model")
    f_hz = fvec(chans[0].faxis)
    limit = icn_band_limit_hz(par) if band_limit_hz is None else float(band_limit_hz)
    above = np.flatnonzero(f_hz > limit)
    n_bins = int(above[0]) + 1 if above.size else f_hz.size
    phasors = lambda delay_ui: np.exp(-2j * np.pi * np.outer(f_hz / par.signal.f_baud_hz, delay_ui))  # noqa: E731
    tx = vec(tx_taps)
    H_tx = 1.0
    if np.max(tx) > 0:
        H_tx = E.fir_response(tx, phasors(np.arange(tx.size) - int(np.argmax(tx))))
    H_rx = 1.0
    if rx_taps is not None:
        cmx = int(par.ffe.cmx)
        taps = vec(rx_taps)[: cmx + int(par.ffe.cpx) + 1]
        H_rx = E.fir_response(taps, phasors(np.arange(taps.size) - cmx))
    ui_s = par.signal.samples_per_ui * par.signal.sample_dt_s
    u = unsquared_equalizers
    weights = dict(FEXT=SLN.xtalk_power_weight(f_hz, ui_s, H_tx, H_rx, unsquared_equalizers=u),
                   NEXT=SLN.xtalk_power_weight(f_hz, ui_s, 1.0, H_rx, unsquared_equalizers=u))
    groups = dict(FEXT=[], NEXT=[])
    for ch in chans[1:]:
        if ch.type not in groups:
            raise RuntimeError(f'crosstalk noise is not defined for channel type "{ch.type}"')
        groups[ch.type].append(ch)
    icn = {kind: (SLN.integrated_xtalk_v([vec(c.sdd21ctf) for c in chs], [c.A for c in chs], weights[kind],
                                       chs[-1].delta_f, par.file.f_2_hz if normalize_by_f2 else par.signal.f_baud_hz, n_bins)
                  if chs else 0.0)
           for kind, chs in groups.items()}
    return float(np.hypot(icn["NEXT"], icn["FEXT"]) * np.sqrt(P.pam_power(par.signal.n_levels)))


def icn_band_limit_hz(par) -> float:
    """The band limit of the integrated crosstalk noise's sum: ``par.noise.icn_band_limit_hz``, else the symbol
    rate f_b, the first null of sinc^2(f T_b) (:func:`xtalk_icn_v`).

    Examples
    --------
    >>> from linkelf.core.parameters import Parameters
    >>> par = Parameters()
    >>> par.signal.f_baud_hz = 53.125e9
    >>> icn_band_limit_hz(par)
    53125000000.0
    >>> par.noise.icn_band_limit_hz = 80e9
    >>> icn_band_limit_hz(par)
    80000000000.0
    """
    given = par.noise.icn_band_limit_hz
    return float(par.signal.f_baud_hz if given is None else given)


#: values of ``fom_xtalk_sigma_v(model=...)``
FOM_XTALK_MODELS = ("worst_phase", "spectral")


def fom_xtalk_sigma_v(tx_taps, par, chans, rx_taps=None, *, model="worst_phase", unsquared_equalizers=False,
                      normalize_by_f2=False) -> float:
    """Crosstalk sigma of the non-MMSE figure of merit, by the model the profile's annex selects.

    ``model="worst_phase"``: IEEE 802.3 Eqs. (93A-33), (93A-34), each aggressor's variance at its own
    worst sampling phase from its pulse at the slicer (the CTLE output ``ctle_imp_response``, amplitude
    included; with the Tx FFE for FEXT, NEXT coming from the local transmitter; with the Rx FFE taps
    when given), :func:`linkelf.core.analysis.slicer_noise.xtalk_worst_phase_rms_v`. ``model="spectral"``: the
    frequency-domain ICN integral (:func:`xtalk_icn_v`), a phase-averaged estimate, the model used with
    Annex 178A's receivers.

    ``unsquared_equalizers``: verification switch (``noise-xtalk-weight``), passed to
    :func:`xtalk_icn_v` with ``model="spectral"``. True weights with the equalizer responses as magnitudes, not
    squared.

    ``normalize_by_f2``: verification switch (``noise-icn-normalization``), passed to :func:`xtalk_icn_v` with
    ``model="spectral"``.
    """
    if model == "spectral":
        return xtalk_icn_v(tx_taps, par, chans, rx_taps, unsquared_equalizers=unsquared_equalizers, normalize_by_f2=normalize_by_f2)
    if model != "worst_phase":
        raise ValueError(f"model must be one of {FOM_XTALK_MODELS}, not {model!r}")
    from linkelf.engines.statistical import candidate as CD

    M = int(par.signal.samples_per_ui)
    tx = vec(tx_taps)
    pulses = []
    for ch in chans[1: int(par.file.n_files)]:
        if ch.type not in ("FEXT", "NEXT"):
            raise RuntimeError(f'crosstalk noise is not defined for channel type "{ch.type}"')
        imp = ch.get("ctle_imp_response")
        if imp is None or np.size(imp) == 0:                 # time-domain input: the CTLE output is a pulse
            pulse = fvec(ch.ctle_pulse_response)
        else:
            pulse = R.boxcar_pulse(fvec(imp), M)
        if ch.type == "FEXT" and np.max(tx) > 0:
            pulse = CD.ffe_on_pulse(tx, int(np.argmax(tx)), M, pulse)
        if rx_taps is not None:
            cmx = int(par.ffe.cmx)
            pulse = CD.ffe_on_pulse(vec(rx_taps)[: cmx + int(par.ffe.cpx) + 1], cmx, M, pulse)
        pulses.append(fvec(pulse))
    return SLN.xtalk_worst_phase_rms_v(pulses, M, par.signal.sigma_x ** 2)


def _highpass(f_hz, f_hp_hz):
    if f_hp_hz == 0:
        return np.ones(f_hz.size)
    return F.zpk_response(f_hz, F.Zpk(np.zeros(1), np.array([-2 * np.pi * f_hp_hz]), 1.0))


def calibration_noise_sigma(H_ctf, par, chans, sigma_bn, *, hp_without_sqrt=False, hr_twice=False):
    """RMS of the calibration noise at the receiver equalizer's output, sigma_ne of Equation (93A-48); and of its high-pass part,
    sigma_bn sqrt(mean |H_hp|^2) (:func:`linkelf.core.analysis.budget.band_noise_rms_v`).

    The noise's path is H^(ne) of Equation (93A-47) (IEEE Std 802.3-2022 93A.2): the noise network closed by the receiver's package
    and termination (``chans[1].sdd21p``, :func:`~linkelf.engines.statistical.channels.calibration_noise_path`), the receiver
    noise filter H_r of Equation (93A-20) once, and ``H_ctf``; with ``f_hp`` set, also the high-pass H_hp of the transmitter-side
    noise of IEEE Std 802.3ck-2022 162.9.5.3.3 (Equation (162-12)).

    ``hp_without_sqrt``: verification switch (``noise-hp-sigma-no-sqrt``). True gives the high-pass
    part as sigma_bn mean(|H_hp|^2), without the square root.

    ``hr_twice``: verification switch (``noise-cal-hr-twice``). True takes the path as the channel record holds it
    after the receiver's filters (``chans[1].sdd21``: with ``INCLUDE_TX_RX_FILTER``, on a pass that builds the responses, H_r is in it
    already), so that H_r enters twice there."""
    f_hz = fvec(chans[1].faxis)
    H_hp = _highpass(f_hz, par.noise.f_hp_hz)
    path = chans[1].sdd21 if hr_twice else chans[1].sdd21p
    H_np = vec(path) * np.asarray(H_ctf) * AF.rx_lowpass(f_hz, par.rx.f_r * par.signal.f_baud_hz) * H_hp
    if hp_without_sqrt:
        sigma_hp = sigma_bn * np.square(NB.band_noise_rms_v(f_hz, 1.0, H_hp, par.signal.f_baud_hz))
    else:
        sigma_hp = NB.band_noise_rms_v(f_hz, sigma_bn, H_hp, par.signal.f_baud_hz)
    return NB.band_noise_rms_v(f_hz, sigma_bn, H_np, par.signal.f_baud_hz), sigma_hp


# ------------------------------------------------------------------ interference and noise PDFs

def cancelled_cursors(sbr, cursor, M, par):
    """What the DFE cancels at the sampling instant: the cursor and each post-cursor one UI apart, as the DFE can take it.

    The cursor and post-cursors are ``sbr`` at ``cursor + k M``, k = 0 to the DFE's length (``par.dfe.n_bmax`` with floating
    taps, else ``par.dfe.n_taps``). With a coefficient step (``par.dfe.step``, relative to the cursor) each value is rounded
    toward zero to a multiple of the step times the cursor's magnitude, keeping its sign; each is limited to the cursor times its
    coefficient limits (the floating banks' ``par.run.bmax`` and ``bmin`` with floating taps, else ``par.dfe.bmax`` and ``bmin``;
    :func:`~linkelf.core.signal.dsp.taps.dfe_limited_cursors`), so that it is h(t_s) b(n) with b(n) of IEEE Std 802.3-2022
    93A.1.6 b), Equation (93A-26), which bounds the ratio of each post-cursor to the cursor: with a negative cursor (an inverting
    link) the two products swap, and a pulse's negation cancels its values negated.

    Parameters
    ----------
    sbr : numpy.ndarray
        The equalized pulse response, in V per sample.
    cursor : int
        0-based sample of the sampling instant.
    M : int
        Samples per UI.
    par : linkelf.core.parameters.Parameters

    Returns
    -------
    numpy.ndarray
        The cursor and each post-cursor as cancelled, in V (first the cursor itself).
    """
    floating = truth(par.dfe.floating)
    n = int(par.dfe.n_bmax if floating else par.dfe.n_taps)
    cursors = sbr[cursor + M * np.arange(n + 1)]
    main = sbr[cursor]
    if par.dfe.step != 0:
        step = abs(main) * par.dfe.step
        cursors = np.floor(np.abs(cursors / step)) * step * np.sign(cursors)
    upper, lower = (par.run.bmax, par.run.bmin) if floating else (par.dfe.bmax, par.dfe.bmin)
    upper_v, lower_v = main * np.r_[1.0, vec(upper)], main * np.r_[1.0, vec(lower)]
    if main < 0:                                    # an inverting link: post-cursor / cursor within the limits
        upper_v, lower_v = lower_v, upper_v
    return E.dfe_limited_cursors(cursors, upper_v, lower_v)


__all__ += ["cancelled_cursors"]


def solved_dfe_cancelled(sbr, cursor, samples_per_ui, b_lim):
    """What a DFE with the coefficients of the minimum-MSE solve cancels: the cursor and ``b_lim`` times it on the post-cursors,
    in volts, as IEEE P802.3dj D3.3 Equation (178A-42) has the residual ISI (a draft). ``b_lim`` is relative to the equalized
    pulse's cursor, which is 1 in the solve of 178A.1.8.1.

    Examples
    --------
    >>> solved_dfe_cancelled([0.0, 0.5, 0.0, 0.3], 1, 2, [0.4]).tolist()
    [0.5, 0.2]
    """
    main = float(np.real(fvec(sbr)[int(cursor)]))
    return main * np.r_[1.0, fvec(b_lim)]


def solved_residual_isi(pulse_v, cursor, samples_per_ui, num_ui, b_lim):
    """Symbol-spaced residual ISI with the feedback coefficients of the minimum-MSE solve, h_ISI of IEEE P802.3dj D3.3
    Equation (178A-42) (a draft): the cursor removed, ``b_lim`` times the cursor subtracted from the first post-cursors, every
    other sample as it is. ``b_lim`` is relative to the cursor.

    Examples
    --------
    >>> solved_residual_isi([0.0, 0.2, 0.0, 1.0, 0.0, 0.5, 0.0, 0.3], 3, 2, 4, [0.4]).round(12).tolist()
    [0.2, 0.0, 0.1, 0.3]
    """
    M = int(samples_per_ui)
    h = R.symbol_spaced(pulse_v, int(cursor) % M, M, int(num_ui)).copy()
    at = int(cursor) // M
    cancelled = solved_dfe_cancelled(pulse_v, cursor, M, b_lim)
    stop = min(at + cancelled.size, h.size)
    h[at:stop] = h[at:stop] - cancelled[: stop - at]
    return h


def interference_pdf(ch, delta_y, t_s, par, ixphase=None, *, with_phase=False, cancelled=None):
    """Peak-distortion PDF of one channel's equalized pulse response (THRU: residual ISI after the DFE).

    With the MMSE Rx FFE the phase is the cursor's (THRU) or ``ixphase`` (1-based, crosstalk); else
    the THRU's cursor phase and, for crosstalk, the worst phase. With ``with_phase`` the 0-based
    sampling phase used is returned too: ``(pdf, phase)``.

    ``cancelled``: what the DFE cancels on the THRU, the cursor first, in volts. None: the equalized pulse's post-cursors, each
    clipped to its feedback limit. Switch ``isi_with_solved_dfe`` of :class:`~linkelf.core.methods.TextSwitches` gives the
    coefficients of the minimum-MSE solve (:func:`solved_dfe_cancelled`, Equation (178A-42)).
    """
    sbr = fvec(ch.eq_pulse_response)
    q = quirks(par)
    M, L = int(par.signal.samples_per_ui), int(par.signal.n_levels)
    thru = ch.type == "THRU"
    residual = sbr
    cursor = int(t_s) - 1
    if thru:
        residual = E.dfe_residual(sbr, cursor, M, cancelled_cursors(sbr, cursor, M, par) if cancelled is None else cancelled)
    if par.ffe.opt_method == "MMSE" and truth(par.ffe.use):
        phase = cursor % M if thru else int(ixphase) - 1
        pdf = P.pdf_peak_distortion(R.phase_samples(residual, phase, M, skip_edge_uis=q.phase_skip_edge_uis), L, delta_y,
                                    drop_small_cursors=q.drop_small_cursors)
    else:
        w = EYE.worst_phase_pdf(residual, [cursor % M] if thru else range(M), M, L, delta_y,
                              skip_edge_uis=q.phase_skip_edge_uis, drop_small_cursors=q.drop_small_cursors,
                              sequential_sum=q.rms_sequential_sum)
        pdf, phase = w.pdf, w.phase
    return (pdf, int(phase)) if with_phase else pdf


#: The Gaussians of the final interference-and-noise PDF leave out at most this fraction of DER_0 of their probability, both tails
#: together (:func:`gaussian_half_span`).
GAUSSIAN_TAIL_FRACTION = 1e-12


def gaussian_half_span(par, stated=None, *, doubled=False) -> float:
    """Half the span, in standard deviations, of a Gaussian of the final interference-and-noise PDF.

    Equation (93A-42) (and P802.3dj D3.3 178A.1.9.3) is an untruncated Gaussian. On a grid of bins a Gaussian ends somewhere: here
    where both tails beyond it hold at most :data:`GAUSSIAN_TAIL_FRACTION` times DER_0 (``par.signal.der_target``), so the half span
    is Q^-1(GAUSSIAN_TAIL_FRACTION DER_0 / 2). A convolution never gives a term's left-out probability more weight than it has, so
    the cumulative distribution COM is read from moves by at most twice that fraction of DER_0 at any amplitude, the
    normalization of the truncated term included. A span the sheet states, ``stated`` (its noise crest factor, or the forced
    Q of the calibration noise), is taken as stated.

    ``doubled``: verification switch (``noise-gaussian-span``). True gives twice ``stated``, or twice
    Q^-1(DER_0) without one: +-7.4 sigma at DER_0 = 1e-4.

    Parameters
    ----------
    par : Parameters
    stated : float, optional
        A span the sheet states, in standard deviations (None: none; 0 is none too, but for ``doubled``).
    doubled : bool, default False

    Returns
    -------
    float

    Examples
    --------
    >>> from linkelf.core.parameters import Parameters
    >>> par = Parameters()
    >>> par.signal.der_target = 1e-4
    >>> round(gaussian_half_span(par), 3), round(float(gaussian_half_span(par, doubled=True)), 3)
    (8.305, 7.438)
    >>> gaussian_half_span(par, 3.0), gaussian_half_span(par, 3.0, doubled=True)
    (3.0, 6.0)
    """
    if doubled:
        return 2 * (P.ber_to_q(par.signal.der_target) if stated is None else stated)
    given = stated is not None and float(stated) != 0
    return float(stated) if given else float(P.ber_to_q(GAUSSIAN_TAIL_FRACTION * par.signal.der_target / 2))


def _gaussian(sigma, half_span, bin_v, eps_floor=False):
    """Gaussian PDF of a noise term, truncated at +-``half_span`` standard deviations (:func:`gaussian_half_span`).

    ``eps_floor``: verification switch (``noise-gaussian-floor``), passed to
    :func:`linkelf.core.operators.distributions.pdf_gaussian`. True adds machine epsilon to 2 sigma^2 in the exponent."""
    return P.pdf_gaussian(sigma, half_span, bin_v, eps_floor=eps_floor)


def _peak(pdf, ber):
    return P.peak_at_probability_v(pdf.x_v, pdf.y, ber)


def _rx_cal_noise(fom, par, chans, sigma_bn, ns, q):
    f_hz = fvec(chans[1].faxis)
    k = int(fom.ctle) - 1
    table = lambda x: vec(x)[k]  # noqa: E731
    if par.ctle.kind == "CL93":
        g_lf_db, f_lf_hz = 0.0, np.inf
    elif par.ctle.kind == "CL120d":
        g = int(fom.best_G_high_pass) - 1
        g_lf_db, f_lf_hz = vec(par.ctle.g_dc2_db)[g], vec(par.ctle.f_hp_hz)[g]
    else:
        raise NotImplementedError(f"CTLE type {par.ctle.kind}")
    H_ctf = AF.rx_ctf(f_hz, table(par.ctle.g_dc_db), g_lf_db, table(par.ctle.f_z_hz), table(par.ctle.f_p1_hz),
                     table(par.ctle.f_p2_hz), f_lf_hz)
    sigma_ne, ns.sigma_hp = calibration_noise_sigma(H_ctf, par, chans, sigma_bn, hp_without_sqrt=q.hp_sigma_no_sqrt,
                                                    hr_twice=q.cal_noise_hr_twice)
    return sigma_ne


def _gaussian_budget(A_s, par, fom, sigma_bn, psd, ns):
    ns.sigma_N = fom.sigma_N
    if str(par.ffe.opt_method).lower() == "mmse" and truth(par.ffe.use):
        if truth(par.calibration.psd):
            ns.sigma_hp = sigma_bn
        ns.sigma_TX, ns.sigma_G = psd.S_tn_rms, psd.S_G_rms
        ns.sigma_rjit, ns.sigma_N = psd.S_rj_rms, psd.S_rn_rms
        return
    swing = (par.signal.n_levels - 1) * A_s / par.signal.rlm
    if truth(par.tx.snr_with_c0):
        swing = swing / vec(fom.txffe)[int(fom.cur) - 1]
    ns.sigma_TX = swing * 10 ** (-par.run.snr_tx_db / 20)
    h_j = fvec(fom.h_J)
    # random jitter through the pulse slope: the RMS of S_rj (Parseval gives sigma_RJ sigma_X |h_J|)
    ns.sigma_rjit = SLN.psd_rms_v(JV.jitter_to_voltage_psd(h_j, par.noise.sigma_rj_ui, par.signal.sigma_x ** 2, par.signal.f_baud_hz),
                                par.signal.f_baud_hz / h_j.size)
    ns.sigma_G = np.linalg.norm([ns.sigma_rjit, ns.sigma_N, ns.sigma_TX])


def _noise_at_adc(fom, ns, par):
    """RMS of the noise at the ADC for the reported clip probability: from the chosen candidate's spectra, which are
    before the Rx FFE, the noise the clip rule reads (:func:`_sigma_at_adc` with the run's switch ``clip_noise_dual_dirac`` of
    :class:`~linkelf.core.methods.TextSwitches`: the dual-Dirac jitter in it, Equation (178A-31), where the rule has it).
    A run with no MMSE Rx FFE has no such spectra, and the nearest it has is the Gaussian noise and the crosstalk's sigma of its
    budget (the crosstalk's peak at the target error ratio over Q, which the budget holds as a one-value array, :func:`_peak`)."""
    psd = fom.get("PSD_results")
    if isinstance(psd, dict) and "S_rn_rms" in psd:
        return float(_sigma_at_adc(psd, dual_dirac=annex178a(par).clip_noise_dual_dirac))
    return float(np.hypot(ns.sigma_G, ns.get("cci_sigma", 0.0)).item())


def _chain_results(ns, chain, signal, pdf, clip_v, level, fom, par, q, floor):
    """What a run with an ADC chain reports: the clip probability and sigma_c at the clip level in the
    at-the-ADC form, the signal PDF with Gaussian noise at the ADC, the range, the realized
    gain; and with ``adc_clipping="tail"`` the PDF of the saturation error at the clip level after the Rx
    FFE (None otherwise): Gaussian of RMS sigma_c ||c||, white at the symbol rate, the form the candidates
    use (:func:`_clip_noise`)."""
    noise = P.pdf_gaussian(_noise_at_adc(fom, ns, par), 8.0, signal.bin_v)
    tail = CL.adc_clip_tail(P.pdf_convolve(signal, noise), clip_v)
    ns.adc_clip_probability = tail.probability
    ns.adc_range_source = chain.source
    ns.adc_full_scale_v = chain.full_scale_v
    ns.vga_gain_db = level.gain_db
    ns.vga_gain_limited = level.limited
    ns.sigma_clip_at_adc = tail.sigma_v                                   # referred to the VGA's input
    if chain.clipping == "off":
        ns.sigma_clip = 0.0
        return None
    taps = vec(fom.RxFFE)
    ns.sigma_clip = tail.sigma_v * (float(np.linalg.norm(taps)) if np.any(taps) else 1.0)
    return _gaussian(ns.sigma_clip, ns.gaussian_half_span, pdf.bin_v, floor)


def input_noise_pdf(fom, chans, par, bin_v, half_span, q=None):
    """The noise at the input of the Rx FFE that sets the final quantization step, p_n of IEEE P802.3dj D3.3 178A.1.9.3 (a draft).

    The interference of each crosstalk path at the quantizer, its pulse (Tx FFE, channel and CTLE, no Rx FFE) sampled at its own
    phase of largest energy (178A.1.7.2), by the procedure of 93A.1.7.3; the dual-Dirac jitter there, A_DD times the slope of the
    victim's pulse at the quantizer (Equation (178A-23)); and a Gaussian of sigma_gn, Equation (178A-44): the receiver, transmitter
    and interference noise and the random jitter's part of S_jn at the input of the Rx FFE (178A.1.7), the chosen candidate's
    spectra (``fom.PSD_results``), never those after it. A search's record holds them there (:func:`psd_candidate`); a walk of a
    link builds them there (:func:`~linkelf.engines.statistical.walk.spectra_at_rxffe_input`). Every PDF on the bin
    ``bin_v``; the Gaussian truncated at +-``half_span`` sigma, as every Gaussian of the final PDF (:func:`gaussian_half_span`).

    It is what switch ``final_clip_from_input_noise`` of :class:`~linkelf.core.methods.TextSwitches` (on by default in a run whose annex
    is 178A) reads the step from, in place of the whole interference and noise at the output of the feed-forward
    filter.

    Parameters
    ----------
    fom : Rec
        The search's record of the chosen candidate: ``t_s`` (1-based) and ``PSD_results``, the spectra at the Rx FFE's input with
        ``S_rn_rms``, ``S_tn_rms``, ``S_rj_rms`` and ``S_in_rms``.
    chans : list of Rec
        After :func:`~linkelf.engines.statistical.report.apply_setting`: ``pulse_response_w_CFT_TXFFE_noRxFFE`` on each path.
    par : Parameters
    bin_v, half_span : float
    q : optional
        Verification switches (``noise-small-cursor-drop``, ``noise-conv-grid-snap``, ``noise-gaussian-floor``):
        ``drop_small_cursors``, ``conv_grid_snap`` and ``gaussian_eps_floor``; None takes the run's.

    Returns
    -------
    BinnedPdf
    """
    q = quirks(par) if q is None else q
    M, L, num_ui = int(par.signal.samples_per_ui), int(par.signal.n_levels), int(par.ffe.noise_ui)
    power = P.pam_power(L)
    out = P.pdf_delta(bin_v)
    if not truth(par.calibration.rx):
        for ch in chans[1: int(par.run.n_files)]:
            h = SLN.xtalk_psd(fvec(ch.pulse_response_w_CFT_TXFFE_noRxFFE), M, num_ui, power, par.signal.f_baud_hz).h_sym_v
            out = convolve(out, P.pdf_peak_distortion(h, L, bin_v, drop_small_cursors=q.drop_small_cursors), snap_to_grid=q.conv_grid_snap)
    span = int(par.dfe.n_taps) if truth(par.noise.limit_jitter_to_dfe_span) else None
    h_j = JV.jitter_response(fvec(chans[0].pulse_response_w_CFT_TXFFE_noRxFFE), int(fom.t_s) - 1, M, num_ui, dfe_span_ui=span)
    out = convolve(out, P.pdf_peak_distortion(par.noise.a_dd_ui * h_j, L, bin_v, drop_small_cursors=q.drop_small_cursors),
                   snap_to_grid=q.conv_grid_snap)
    r = fom.PSD_results
    sigma_gn = float(np.sqrt(r.S_rn_rms**2 + r.S_tn_rms**2 + r.S_rj_rms**2 + r.S_in_rms**2))
    return convolve(out, _gaussian(sigma_gn, half_span, bin_v, q.gaussian_eps_floor), snap_to_grid=q.conv_grid_snap)


def _adjust_for_quantization(pdf, ns, chans, fom, par, q, chain=None, floor=False):
    """ADC clip level from the signal and interference PDFs, then quantization noise through the Rx FFE.

    With ``chain`` (:class:`linkelf.core.signal.ams.adc.AdcChain`) the clip level is the chain's, the LSB comes
    from its full scale, and the run reports the clip probability at the clip level (:func:`_chain_results`). ``clip``, the rule, keeps its own form whatever is reported (see the module notes).

    Switches of :class:`~linkelf.core.methods.TextSwitches` (``par.run.text_switches``, both on by default in a run whose annex is 178A): ``clip_probability_halved`` reads the level at ``P_qc / 2`` (:func:`clip_probability`);
    ``final_clip_from_input_noise`` convolves the signal with the noise at the input of the Rx FFE (:func:`input_noise_pdf`,
    178A.1.9.3) in place of ``pdf``, the interference and noise after it."""
    signal = P.pdf_peak_distortion(chans[0].pulse_sampled_w_tx_ffe_ctle, int(par.signal.n_levels), par.run.delta_y_v,
                                   drop_small_cursors=q.drop_small_cursors)
    noise = pdf
    if annex178a(par).final_clip_from_input_noise and truth(par.ffe.use) and str(par.ffe.opt_method).upper() == "MMSE":
        noise = input_noise_pdf(fom, chans, par, pdf.bin_v, ns.gaussian_half_span, q)
    clip = CL.adc_clip_from_pdf(signal, noise, clip_probability(par), sequential_sum=q.rms_sequential_sum)
    level = None if chain is None else adc_chain_level(chain, clip.clip_v)
    clip_v, full_scale = (clip.clip_v, clip.clip_v) if level is None else (level.clip_v, level.full_scale_v)
    lsb = ND.quantization_noise(full_scale, par.rx.n_qb, par.signal.f_baud_hz, 1).lsb_v
    ns.sigma_Q = lsb / np.sqrt(12)
    ns.sigma_before_clip = clip.signal_rms_v
    ns.peak_clip = clip_v
    ns.p2ptosigma_clip = 2 * clip_v / clip.signal_rms_v
    ns.quantization_noise_pdf = _quantization_pdf(pdf, lsb, fom.RxFFE, par, q)
    clip_pdf = None if chain is None else _chain_results(ns, chain, signal, pdf, clip_v, level, fom, par, q, floor)
    if clip_pdf is not None:
        ns.clip_error_pdf = clip_pdf
    out = convolve(pdf, ns.quantization_noise_pdf, snap_to_grid=q.conv_grid_snap)
    return out if clip_pdf is None else convolve(out, clip_pdf, snap_to_grid=q.conv_grid_snap)


def noise_and_interference(A_s, par, fom, chans, sigma_bn, psd):
    """The combined interference-and-noise PDF COM is read from, its CDF and the noise budget.

    Gaussian noise (Tx, receiver, random jitter; with the MMSE Rx FFE from ``psd``), dual-Dirac
    jitter, the calibration noise in Rx calibration, the THRU's residual ISI PDF (``chans[0].pdfr``),
    the crosstalk PDFs and, with ``N_qb``, ADC quantization noise.

    Returns
    -------
    pdf : BinnedPdf
    cdf : numpy.ndarray
    ns : Rec
        The budget: sigma terms, the component PDFs and their peak values at the target BER.
    """
    ns = Rec()
    sigma_ne = _rx_cal_noise(fom, par, chans, sigma_bn, ns, quirks(par)) if truth(par.calibration.rx) else 0
    ns.sigma_ne = sigma_ne
    _gaussian_budget(A_s, par, fom, sigma_bn, psd, ns)
    pdf = pdf_of_budget(par, fom, chans, ns, sigma_ne)
    return pdf, np.cumsum(pdf.y), ns


def pdf_with_gaussian(ns, par, sigma_g):
    """The interference-and-noise PDF of a budget with its Gaussian noise of RMS ``sigma_g`` in place of ``ns.sigma_G``, every other
    term as :func:`pdf_of_budget` left it in ``ns``: the calibration noise, the dual-Dirac jitter, the residual ISI and crosstalk,
    the quantization noise (the same step) and, with an ADC chain's tail model, its clipping error.

    It is p_an of IEEE P802.3dj D3.3 178A.1.10.1 (a draft) for sigma_an of Equation (178A-53): the PDF of 178A.1.9.2 with the
    same parameter values, sigma_G replaced.

    Parameters
    ----------
    ns : Rec
        A budget :func:`pdf_of_budget` filled.
    par : Parameters
    sigma_g : float

    Returns
    -------
    BinnedPdf
    """
    qk = quirks(par)
    snap = qk.conv_grid_snap
    g = convolve(_gaussian(sigma_g, ns.gaussian_half_span, par.run.delta_y_v, qk.gaussian_eps_floor), ns.ne_noise_pdf,
                 snap_to_grid=snap)
    pdf = convolve(ns.isi_and_xtalk_pdf, convolve(g, ns.p_DD, snap_to_grid=snap), snap_to_grid=snap)
    if par.rx.n_qb != 0:
        pdf = convolve(pdf, ns.quantization_noise_pdf, snap_to_grid=snap)
        if ns.get("clip_error_pdf") is not None:
            pdf = convolve(pdf, ns.clip_error_pdf, snap_to_grid=snap)
    return pdf


def pdf_of_budget(par, fom, chans, ns, sigma_ne):
    """The combined interference-and-noise PDF from the Gaussian budget in ``ns`` and each channel's ``pdfr``.

    Fills ``ns`` with the component PDFs and their peak values at the target error ratio. It holds the decision of a run, whichever
    way the budget was reached. Its convolutions are the direct sums; a walk whose bin is held at its floor takes its large ones by
    FFT (:func:`_pdf_of_budget`)."""
    return _pdf_of_budget(par, fom, chans, ns, sigma_ne)


def _convolve_fast(a, b, *, snap_to_grid=False):
    """:func:`convolve`, but two PDFs whose sizes multiply to more than :data:`_FAST_SIZE_PRODUCT` are convolved by the FFTs that keep the
    tails (:func:`~linkelf.core.operators.distributions._tail_exact_convolve`): every tail within 1e-10 of itself, as far down as a double
    reaches. The walk of a link of blocks takes it; a sheet's stays with the direct sum, to the bit. A direct sum of 26,000 bins by
    133,000 takes 0.07 s on an Apple M-series chip and 5.3 s on x86 with the common BLAS, which starts its threads at each output bin once the
    shorter PDF passes about 10,000 (0.6 s with one thread); this one 0.04 and 0.25 s.

    ``snap_to_grid``: verification switch (``noise-conv-grid-snap``), as in :func:`convolve`."""
    if a.y.size * b.y.size <= _FAST_SIZE_PRODUCT:
        return P.pdf_convolve(a, b, snap_to_grid=snap_to_grid)
    return _placed(a, b, P._tail_exact_convolve, snap_to_grid)


def _placed(a, b, method, snap_to_grid):
    """The convolution of two PDFs by ``method`` on their masses, starting where the direct sum starts."""
    if a.bin_v != b.bin_v:
        raise ValueError("bin size must be equal")
    start = P.pdf_convolve(P.BinnedPdf(a.min_bin, np.ones(1), a.bin_v), P.BinnedPdf(b.min_bin, np.ones(1), b.bin_v),
                           snap_to_grid=snap_to_grid).min_bin
    return P.BinnedPdf(start, method(fvec(a.y), fvec(b.y)), a.bin_v)


def _pdf_of_budget(par, fom, chans, ns, sigma_ne, *, large=False, fast=False):
    """:func:`pdf_of_budget`; with ``large`` its convolutions of PDFs whose sizes multiply to more than :data:`_FFT_SIZE_PRODUCT` by
    FFT (:func:`_convolve_large`), as a walk whose PDFs' bin is held at its floor asks; with ``fast`` those above
    :data:`_FAST_SIZE_PRODUCT` by the FFTs that keep the tails (:func:`_convolve_fast`), as the walk of a link of blocks asks. The
    quantizer's adjustment after it is not changed."""
    convolve = _convolve_large if large else _convolve_fast if fast else globals()["convolve"]
    qk = quirks(par)
    snap, floor = qk.conv_grid_snap, qk.gaussian_eps_floor
    ber, delta_y = par.signal.der_target, par.run.delta_y_v
    q = P.ber_to_q(ber)
    crest = None if par.noise.crest_factor == 0 else par.noise.crest_factor
    ns.ber_q = q if crest is None else crest
    ns.gaussian_half_span = gaussian_half_span(par, crest, doubled=qk.gaussian_span_doubled)
    ns.ne_half_span = gaussian_half_span(par, par.calibration.bbn_q if truth(par.calibration.force_bbn_q) else crest,
                                         doubled=qk.gaussian_span_doubled)
    ns.gaussian_noise_pdf = _gaussian(ns.sigma_G, ns.gaussian_half_span, delta_y, floor)
    ns.ne_noise_pdf = _gaussian(sigma_ne, ns.ne_half_span, delta_y, floor)
    ns.gaussian_noise_pdf = convolve(ns.gaussian_noise_pdf, ns.ne_noise_pdf, snap_to_grid=snap)
    ns.p_DD = P.pdf_peak_distortion(par.noise.a_dd_ui * fvec(fom.h_J), int(par.signal.n_levels), delta_y,
                                    drop_small_cursors=qk.drop_small_cursors)
    ns.noise_pdf = convolve(ns.gaussian_noise_pdf, ns.p_DD, snap_to_grid=snap)
    ns.jitt_pdf = convolve(_gaussian(ns.sigma_rjit, ns.gaussian_half_span, delta_y, floor), ns.p_DD, snap_to_grid=snap)
    ns.sci_pdf = chans[0].pdfr
    ns.thru_peak_interference_at_BER = _peak(ns.sci_pdf, ber)
    ns.sci_sigma = ns.thru_peak_interference_at_BER / q
    if not truth(par.calibration.rx):
        groups = dict(NEXT=P.pdf_delta(delta_y), FEXT=P.pdf_delta(delta_y))
        for k in range(1, int(par.run.n_files)):
            kind = chans[k].type
            if kind not in groups:
                raise RuntimeError(f'crosstalk PDF is not defined for channel type "{kind}"')
            groups[kind] = convolve(groups[kind], chans[k].pdfr, snap_to_grid=snap)
        ns.MDNEXT_peak_interference = _peak(groups["NEXT"], ber)
        ns.MDFEXT_peak_interference = _peak(groups["FEXT"], ber)
        ns.cci_pdf = convolve(groups["FEXT"], groups["NEXT"], snap_to_grid=snap)
        ns.crosstalk_peak_interference_at_BER = _peak(ns.cci_pdf, ber)
        ns.cci_sigma = ns.crosstalk_peak_interference_at_BER / q
        ns.isi_and_xtalk_pdf = convolve(ns.sci_pdf, ns.cci_pdf, snap_to_grid=snap)
    else:
        ns.isi_and_xtalk_pdf = ns.sci_pdf
    ns.peak_interference_at_BER = _peak(ns.isi_and_xtalk_pdf, ber)
    pdf = convolve(ns.isi_and_xtalk_pdf, ns.noise_pdf, snap_to_grid=snap)
    ns.pdf_before_quantization = pdf
    if par.rx.n_qb != 0:
        pdf = _adjust_for_quantization(pdf, ns, chans, fom, par, qk, par.run.adc_chain, floor)
    return pdf
