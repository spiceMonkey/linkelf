"""What one package case of a statistical-engine run produced, for tools and figures.

With ``StatisticalEngine().run(conf, keep_records=True, optimizer=...)`` on a sheet's setup every package case's result carries a
:class:`CaseRecord`: the THRU's pulse and impulse responses, the chosen equalizer setting, the noise
spectra and sigma terms, the final interference-and-noise PDF and CDF (before and after quantization
noise) with the component PDFs behind them, and the parameter set used. In receiver-calibration mode
each calibration pass has its own record (:attr:`CaseRecord.passes`, the last one flagged
:attr:`CaseRecord.final`). :meth:`CaseRecord.eye_contours` recomputes the eye contours at another BER.

The engine's own working values (the channel data, a candidate's figures, a package case's report) are each a :class:`Rec`, a
``dict`` whose entries are also attributes; the module imports nothing of the engine's at its top, so that every module of the
engine can take :class:`Rec` from here (what builds a record and :meth:`CaseRecord.eye_contours` import what they call).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np

from linkelf.core.parameters import Parameters, fvec, truth, vec
from linkelf.core.operators.distributions import BinnedPdf

__all__ = ["EqualizerSetting", "CaseRecord", "Rec"]

#: component PDFs of the noise budget kept in :attr:`CaseRecord.components`
COMPONENTS = ("sci_pdf", "cci_pdf", "isi_and_xtalk_pdf", "gaussian_noise_pdf", "ne_noise_pdf", "p_DD", "jitt_pdf",
              "noise_pdf", "quantization_noise_pdf")
#: sigma terms of the noise budget kept in :attr:`CaseRecord.gaussian`
GAUSSIAN = ("sigma_N", "sigma_TX", "sigma_rjit", "sigma_G", "sigma_hp", "sigma_Q", "ber_q")
#: per-source noise spectra at the Rx FFE's input kept in :attr:`CaseRecord.input_spectra` (MMSE Rx FFE)
INPUT_SPECTRA = ("S_rn", "S_in", "S_xn", "S_tn", "S_jn", "S_rj_jn")
#: per-source noise spectra kept in :attr:`CaseRecord.psd` (MMSE Rx FFE)
SPECTRA = ("fvec", "S_rn", "S_in", "S_xn", "S_tn", "S_jn", "S_rj_jn", "S_qn", "S_n", "S_isi", "S_G", "Sn_rho",
           "H_rxffe_2")


class Rec(dict):
    """A record of named values: a ``dict`` whose entries are also attributes.

    The statistical engine keeps its working values as records: a channel's data (its frequency axis, S-parameters and pulse
    responses, :mod:`~linkelf.engines.statistical.channels`), a candidate setting's figures
    (:mod:`~linkelf.engines.statistical.candidate`), the noise spectra and sigma terms (:mod:`~linkelf.engines.statistical.noise`)
    and a package case's report (:func:`~linkelf.engines.statistical.report.fill_report`). An entry read as an attribute that the
    record does not hold raises ``AttributeError``; :meth:`copy` is a shallow copy that is again a :class:`Rec`.

    Examples
    --------
    >>> r = Rec(a=1)
    >>> r.b = 2
    >>> r.a + r["b"]
    3
    >>> type(r.copy()).__name__
    'Rec'
    """

    def __getattr__(self, name):
        try:
            return self[name]
        except KeyError as e:
            raise AttributeError(name) from e

    def __setattr__(self, name, value):
        self[name] = value

    def __delattr__(self, name):
        del self[name]

    def copy(self) -> "Rec":
        return Rec(self)


@dataclass(frozen=True)
class EqualizerSetting:
    """The reference receiver's chosen setting for one package case."""

    ctle_index: int  #: 1-based index into the CTLE gain table
    ctle_lf_index: int | None  #: 1-based index into the low-frequency gain table (CL120d), else None
    ctle_dc_gain_db: float
    ctle_lf_gain_db: float | None
    tx_ffe: np.ndarray  #: Tx FFE taps, cursor included
    tx_cursor_index: int  #: 1-based position of the Tx FFE cursor
    rx_ffe: np.ndarray  #: Rx FFE taps (empty without an Rx FFE)
    rx_ffe_precursors: int  #: Rx FFE taps before its cursor
    dfe_taps: np.ndarray  #: DFE taps relative to the cursor (fixed and floating)
    dfe_cancelled_v: np.ndarray  #: post-cursor values the DFE cancels, in V (within its limits)
    floating_tap_locations: np.ndarray  #: 1-based floating tap positions (floating DFE or Rx FFE)
    cursor_sample: int  #: 1-based sample of the sampling instant (COM's t_s)
    sampling_phase: int  #: 0-based sampling phase within the UI
    sample_offset: float  #: offset from the timing rule's instant, in samples (COM's itick)
    aggressor_phases: tuple  #: 0-based sampling phase of each crosstalk channel's interference PDF
    fom_db: float  #: the search's figure of merit
    #: where the sampling instant lies between grid samples, :attr:`ts_fraction` (a field apart, as :class:`CaseRecord`'s input spectra:
    #: the records' fields are what the regression gate's frozen leaves hold)
    _ts_fraction: float = field(default=0.0, repr=False)

    @property
    def ts_fraction(self) -> float:
        """Where the sampling instant lies between grid samples, in samples after :attr:`cursor_sample`: the root of Equation (93A-25)
        resolved between them (:func:`~linkelf.engines.statistical.candidate.instant_fraction`), 0 on the grid. A
        setting that is to reproduce the search carries it (:func:`~linkelf.system.reference.chosen_of_record`)."""
        return self._ts_fraction


@dataclass
class CaseRecord:
    """One package case (one Rx-calibration pass) of a statistical-engine run."""

    package_case: int  #: 1-based
    calibration_pass: int  #: 1-based pass of the Rx-calibration noise search (1 without calibration)
    final: bool  #: the pass whose results are reported
    sigma_bn: float  #: calibration noise level of this pass, in V
    margin_db: float
    A_s: float  #: available signal, in V
    A_ni: float  #: noise and interference amplitude at the target BER, in V
    samples_per_ui: int
    ui_s: float
    t_s: np.ndarray  #: time axis of the THRU responses, in s
    thru: dict  #: THRU responses: eq_pulse, uneq_pulse, eq_impulse, uneq_impulse (V per sample)
    setting: EqualizerSetting
    psd: dict  #: noise spectra after the Rx FFE (MMSE Rx FFE; empty otherwise) and their RMS values
    sigmas: dict  #: the report's sigma terms (``sgm_*``), in V
    gaussian: dict  #: the Gaussian budget behind sigma_G: sigma_N, sigma_TX, sigma_rjit, sigma_G, ber_q, ...
    pdf: BinnedPdf  #: final interference-and-noise PDF (after quantization noise when the ADC is modelled)
    cdf: np.ndarray  #: its CDF
    pdf_before_quantization: BinnedPdf  #: the same before quantization noise
    components: dict  #: component PDFs: ISI, crosstalk, Gaussian noise, dual-Dirac jitter, ...
    par: Parameters  #: the parameters as used for this package case
    passes: list = field(default_factory=list)  #: every calibration pass of this package case, in order
    _eye: Any = field(default=None, repr=False)
    #: the chosen candidate's noise spectra at the Rx FFE's input (MMSE Rx FFE; empty otherwise), for a walk of the run
    _input_spectra: dict = field(default_factory=dict, repr=False)

    @property
    def input_spectra(self) -> dict:
        """The chosen candidate's noise spectra at the Rx FFE's input and their RMS values (an MMSE Rx FFE; empty otherwise): the
        sources of IEEE P802.3dj D3.3 178A.1.7 (a draft) before the equalizer, as the search held them, which the final quantizer's
        step reads (178A.1.9.3, Equation (178A-44)). :attr:`psd` holds them after it. A source the run has none of is 0."""
        return dict(self._input_spectra)

    def eye_contours(self, ber=None):
        """Eye contours at a target BER (default the profile's ``specBER``).

        Returns
        -------
        linkelf.engines.statistical.eye.EyeResult
            ``contour`` (samples_for_C2M, 2 (L-1)): per eye its bottom and top contour in V; eye
            widths ``left`` / ``right`` in samples from the centre.
        """
        from linkelf.engines.statistical import eye as EY

        thru, delta_y, t_s, ns = self._eye
        par = self.par.copy()
        if ber is not None:
            par.signal.der_target = float(ber)
        return EY.eye_width(thru, delta_y, t_s, par, ns)


def _f(x):
    a = np.asarray(x)
    return float(np.real(a.ravel()[0])) if a.size else float("nan")


def _case_record(package_case, calibration_pass, sigma_bn, chans, fom, ns, figs, psd, par, aggressor_phases, report) -> CaseRecord:
    """Build the record of one package case from the flow's working values (used by the flow)."""
    from linkelf.engines.statistical import noise as SN

    M = int(par.signal.samples_per_ui)
    t_s = int(fom.t_s)
    thru = chans[0]
    sbr = fvec(thru.eq_pulse_response)
    try:
        cancelled = np.asarray(SN.cancelled_cursors(sbr, t_s - 1, M, par), dtype=float)[1:]
    except IndexError:  # the pulse ends inside the DFE span
        cancelled = np.zeros(0)
    k = int(fom.ctle)
    lf = int(fom.best_G_high_pass) if par.ctle.kind == "CL120d" else None
    rx = fvec(fom.get("RxFFE", np.zeros(0))) if truth(par.ffe.use) else np.zeros(0)
    setting = EqualizerSetting(
        ctle_index=k, ctle_lf_index=lf, ctle_dc_gain_db=float(vec(par.ctle.g_dc_db)[k - 1]),
        ctle_lf_gain_db=float(vec(par.ctle.g_dc2_db)[lf - 1]) if lf else None,
        tx_ffe=fvec(fom.txffe), tx_cursor_index=int(fom.cur), rx_ffe=rx, rx_ffe_precursors=int(par.ffe.cmx),
        dfe_taps=fvec(fom.DFE_taps), dfe_cancelled_v=cancelled,
        floating_tap_locations=fvec(fom.get("floating_tap_locations", np.zeros(0))),
        cursor_sample=t_s, sampling_phase=(t_s - 1) % M, sample_offset=_f(fom.itick),
        aggressor_phases=tuple(int(p) for p in aggressor_phases), fom_db=_f(fom.FOM),
        _ts_fraction=float(fom.get("ts_fraction", 0.0)))
    spectra = {}
    if isinstance(psd, dict):
        spectra = {name: np.asarray(psd[name]) for name in SPECTRA if name in psd and np.size(psd[name]) > 1}
        spectra.update({name: _f(v) for name, v in psd.items() if name.endswith("_rms")})
    dt = par.signal.ui_s / M
    return CaseRecord(
        package_case=int(package_case), calibration_pass=int(calibration_pass), final=True, sigma_bn=float(sigma_bn),
        margin_db=_f(figs.COM), A_s=_f(figs.A_s), A_ni=_f(figs.A_ni), samples_per_ui=M, ui_s=float(par.signal.ui_s),
        t_s=np.arange(sbr.size) * dt,
        thru={"eq_pulse": sbr, "uneq_pulse": fvec(thru.uneq_pulse_response), "eq_impulse": fvec(thru.eq_imp_response),
              "uneq_impulse": fvec(thru.uneq_imp_response)},
        setting=setting, psd=spectra,
        sigmas={name: _f(v) for name, v in report.items() if name.startswith("sgm_") and np.size(v)},
        gaussian={name: _f(ns[name]) for name in GAUSSIAN if name in ns},
        pdf=figs.combined_interference_and_noise_pdf, cdf=np.asarray(figs.combined_interference_and_noise_cdf),
        pdf_before_quantization=ns.get("pdf_before_quantization", figs.combined_interference_and_noise_pdf),
        components={name: ns[name] for name in COMPONENTS if isinstance(ns.get(name), BinnedPdf)},
        par=par.copy(), _eye=(Rec(thru), float(par.run.delta_y_v), t_s, Rec(ns)), _input_spectra=_input_spectra(fom, par))


def _input_spectra(fom, par) -> dict:
    """The chosen candidate's spectra at the Rx FFE's input with their RMS values (an MMSE Rx FFE), as its record holds them."""
    psd = fom.get("PSD_results")
    if not (str(par.ffe.opt_method).upper() == "MMSE" and truth(par.ffe.use)) or not isinstance(psd, dict):
        return {}
    out = {name: psd[name] for name in INPUT_SPECTRA if name in psd}
    out.update({name: psd[name] for name in ("S_rn_rms", "S_in_rms", "S_xn_rms", "S_tn_rms", "S_jn_rms", "S_rj_rms") if name in psd})
    return out
