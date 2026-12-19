"""Private: the switches that reproduce the IEEE 802.3 COM reference code, for LinkElf's internal benchmark.

Not part of the public API: no public docstring, manual page or ``__all__`` names this module or its names. A private caller
(the benchmark, the gate's adapter) switches them on with the keyword ``_quirks`` of
:func:`~linkelf.engines.statistical.setup.sheet_setup` and :func:`~linkelf.system.lower.lower` (``_quirks="4.17.0"`` or a list of
register ids); a run records the ids it had on in its provenance's private field ``_quirks`` (and the release in
``_quirks_reference``), and in words in its ``overrides``.

:class:`ComQuirks`: one switch per quirk family of the register.

Each field of :class:`ComQuirks` is one family of verification switches (a family is
one quirk id, or ids that only make sense together). Off (the default) is LinkElf's behaviour, which
follows the IEEE 802.3 text where the text says something; on reproduces the IEEE 802.3 COM reference
code :data:`COM_REFERENCE_VERSION`. The statistical engine hands
the switches explicitly to the functions it calls (keyword-only parameters, listed in
:data:`SWITCHES`); nothing is patched, so concurrent runs with different settings are safe.

Register ids that have no switch are listed in :data:`NOT_SWITCHABLE` with the reason (LinkElf
already does what COM does, no recorded call distinguishes the two, or COM's behaviour lives only
in the replay adapters' argument handling).

Examples
--------
>>> q = ComQuirks.com_4p17p0()
>>> q.drop_small_cursors, ComQuirks().drop_small_cursors
(True, False)
>>> ComQuirks.only(["noise-small-cursor-drop"]).applied_ids()
('noise-small-cursor-drop',)
>>> len(ComQuirks.com_4p17p0().without(["eq-circular-ffe"]).applied_ids()) == len(QUIRK_IDS) - 1
True
"""

from __future__ import annotations

from dataclasses import dataclass, fields, replace
from typing import Iterable

__all__ = ["COM_REFERENCE_VERSION", "ComQuirks", "as_com_quirks", "QUIRK_IDS", "FIELD_IDS", "ID_FIELDS",
           "SWITCHES", "NOT_SWITCHABLE", "PARAMETERS"]

#: The release of the IEEE 802.3 COM reference code LinkElf's functions are matched against (its recorded calls
#: replayed at 1e-10 relative; the statistical engine end to end at 1e-6 dB).
COM_REFERENCE_VERSION = "4.17.0"

#: field of :class:`ComQuirks` -> (register ids it switches, the product parameters it sets)
_TABLE = {
    "causality_gate": (("chan-causality-gate",),
                       "core.operators.transforms.causal_project(shifted_gate=True), core.operators.transforms.impulse_from_response(shifted_gate=True)"),
    "riln_offset": (("chan-riln-offset",), "engines.statistical.channels.riln_band_values(next_bin_riln=True)"),
    "ht_one_pass": (("chan-ht-one-pass",),
                    "core.signal.analog.filters.gaussian_response(passes=1) where engines.statistical.channels applies H_t "
                    "(package_s2p with IDEAL_TX_TERM and T_r_filter_type 0, to_time_domain's filtered responses, "
                    "the TD_ILN of frequency_domain_figures) with par.run._quirks.ht_one_pass"),
    "fom_ild_sum": (("chan-fom-ild-sum",),
                    "engines.statistical.channels.frequency_domain_figures with par.run._quirks.fom_ild_sum "
                    "(FOM_ILD from core.analysis.channel_fom.weighted_rms(delta_f / f_b times the sum) instead of "
                    "core.analysis.channel_fom.mean_weighted_rms)"),
    "td_fd_axis": (("chan-td-fd-axis",),
                   "core.signal.analog.channel.spectrum_frequencies(n_minus_one=True), core.signal.analog.channel.response_from_pulse(n_minus_one=True)"),
    "time_base": (("chan-time-base",),
                  "core.analysis.tdr.time_axis(f_step_hz=df), core.analysis.tdr.tdr_traces(f_step_hz=df), "
                  "core.analysis.tdr.average_port_impedance(f_step_hz=df); engines.statistical.chain.raw_impulse_response "
                  "with par.run._quirks.time_base"),
    "vma_offset": (("chan-vma-offset",), "core.analysis.measure.pam4_eye_levels(offset_bottom_window=True)"),
    "circular_ffe": (("eq-circular-ffe",),
                     "engines.statistical.candidate.ffe_on_pulse(circular=True), "
                     "engines.statistical.report.linear_ffe(circular=True)"),
    "mm_limit_residue": (("eq-mm-bmax", "eq-mm-post-cursor-floor"), "core.signal.dsp.taps.sample_point(mm_limit_residue=True)"),
    "mmse_signed_limits": (("eq-mmse-inverted-limits",), "core.signal.dsp.taps.mmse_ffe_dfe(limit_scale='signed')"),
    "cdf_next_bin": (("noise-colon-grid", "noise-der-dfe-bin-edge"), "core.analysis.eye.cdf_at_margin(next_bin=True)"),
    "conv_grid_snap": (("noise-conv-grid-snap",),
                       "core.operators.distributions.pdf_convolve(snap_to_grid=True); core.analysis.margin.eye_noise_pdf, level_pdfs, "
                       "burst_probability(snap_to_grid=True)"),
    "ctle_first_element": (("noise-ctle-first-element",),
                           "engines.statistical.noise.rx_ctf_and_lowpass and psd_rx_sources with "
                           "par.run._quirks.ctle_first_element"),
    "srn_cl120d_form": (("noise-srn-ctf-cl120e",),
                        "engines.statistical.noise.rx_noise_ctf(without_shelf=True), through rx_ctf_and_lowpass and psd_rx_sources "
                        "with par.run._quirks.srn_cl120d_form"),
    "cal_td_first_pass_only": (("cal-td-first-pass-only",),
                               "engines.statistical.flow.builds_responses(first_pass_only=True) with "
                               "par.run._quirks.cal_td_first_pass_only"),
    "eta0_shape_squared": (("noise-eta0-shape-squared",), "engines.statistical.noise.rx_noise_sigma(shape_squared=True)"),
    "gaussian_eps_floor": (("noise-gaussian-floor",),
                           "core.operators.distributions.pdf_gaussian(eps_floor=True), core.analysis.margin.eye_noise_pdf(eps_floor=True)"),
    "hp_sigma_no_sqrt": (("noise-hp-sigma-no-sqrt",),
                         "engines.statistical.noise.calibration_noise_sigma(hp_without_sqrt=True)"),
    "jitter_wrap_rows": (("noise-jitter-wrap-row",),
                         "core.analysis.jitter_to_voltage.jitter_response(trim_edge_uis=True), core.analysis.margin.eye_scan(jitter_trim_edge_uis=True)"),
    "stretch_overwrite_ends": (("noise-pdf-stretch-ends",),
                               "core.operators.distributions.pdf_stretch(overwrite_end_bins=True), "
                               "core.analysis.slicer_noise.quantization_noise_pdf(overwrite_end_bins=True)"),
    "phase_skip_edge_uis": (("noise-phase-window",),
                            "core.operators.transforms.phase_samples(skip_edge_uis=True), core.analysis.eye.worst_phase_pdf(skip_edge_uis=True), "
                            "core.analysis.margin.eye_scan(skip_edge_uis=True)"),
    "qn_skip_cursor": (("noise-qn-cursor-skip",), "core.analysis.slicer_noise.quantization_noise_pdf(skip_tap=n_pre)"),
    "qn_not_through_rxffe": (("noise-qn-not-rxffe",),
                             "engines.statistical.noise.psd_candidate and psd_through_rxffe with "
                             "par.run._quirks.qn_not_through_rxffe (S_qn not through the Rx FFE)"),
    "qn_stretched_uniform": (("noise-qn-stretched-uniform",),
                             "core.analysis.slicer_noise.quantization_noise_pdf(grid=<interference PDF>)"),
    "rms_sequential_sum": (("noise-rms-pairwise",),
                           "core.operators.distributions.pdf_rms_v(sequential_sum=True); core.analysis.eye.worst_phase_pdf, "
                           "core.analysis.clipping.adc_clip_from_pdf, adc_clip_at_probability, core.analysis.channel_fom.td_iln_fom(sequential_sum=True)"),
    "drop_small_cursors": (("noise-small-cursor-drop",),
                           "core.operators.distributions.pdf_peak_distortion(drop_small_cursors=True); the same keyword on "
                           "core.analysis.eye.worst_phase_pdf, core.analysis.clipping.adc_clip_at_probability, "
                           "core.analysis.budget.common_mode_peak_v, "
                           "core.analysis.margin eye_scan, eye_noise_pdf, burst_probability, core.analysis.tdr peak_at_probability_v, "
                           "worst_phase_peak_v, effective_return_loss, core.analysis.channel_fom.td_iln_fom"),
    "sndr_ref_whole_ui": (("noise-sndr-ref-whole-ui",), "engines.statistical.report.reference_samples(whole_ui_only=True)"),
    "xtalk_weight_unsquared": (("noise-xtalk-weight",), "core.analysis.slicer_noise.xtalk_power_weight(unsquared_equalizers=True)"),
    "tdr_avg_start_offset": (("tdr-avg-start-offset",), "core.analysis.tdr.average_port_impedance(record_start_s=-500e-12)"),
    "erl_window_extra_sample": (("tdr-erl-window-end",), "core.analysis.tdr.erl_weight(include_sample_after_window=True)"),
    "eye_without_cal_noise": (("noise-psdrxcal-eye-no-injected",),
                              "engines.statistical.eye.eye_width with par.run._quirks.eye_without_cal_noise "
                              "(PSDRXCAL eye contours without the injected calibration noise)"),
    "modal_erlrms_port1": (("tdr-modal-erlrms-port",), "engines.statistical.channels.modal_erl_port2(port1_values=True)"),
    "fom_xtalk_spectral": (("noise-fom-xtalk-icn",),
                           "engines.statistical.candidate.fom_xtalk_model with par.run._quirks.fom_xtalk_spectral "
                           "(noise.fom_xtalk_sigma_v(model='spectral') whatever the annex)"),
    "floating_bank_search": (("eq-floating-bank-search",),
                             "engines.statistical.candidate.dfe_bank_placement with par.run._quirks.floating_bank_search "
                             "(core.signal.dsp.taps.floating_dfe(placement='contiguous') whatever the annex)"),
    "cal_noise_no_rx_package": (("noise-cal-no-rx-package",),
                                "engines.statistical.channels.calibration_noise_path(without_rx_package=True) with "
                                "par.run._quirks.cal_noise_no_rx_package (the RX_CALIBRATION noise path read as the file gives it)"),
    "cal_noise_hr_twice": (("noise-cal-hr-twice",),
                           "engines.statistical.noise.calibration_noise_sigma(hr_twice=True) with par.run._quirks.cal_noise_hr_twice "
                           "(the noise path after the receiver filters, then H_r again)"),
    "injected_noise_tx_edge": (("noise-psdrxcal-tx-edge",),
                               "engines.statistical.channels.transmitter_closing(injected_noise_edge=True) with "
                               "par.run._quirks.injected_noise_tx_edge (the PSDRXCAL noise path closed with the transmitter's H_t)"),
    "injected_noise_tx_termination": (("noise-psdrxcal-tx-termination",),
                                      "engines.statistical.channels.transmitter_closing(injected_noise_termination=True) with "
                                      "par.run._quirks.injected_noise_tx_termination (the PSDRXCAL noise path closed with the "
                                      "transmitter's Gamma_1)"),
    # seven switches of Annex 178A follow the text in clean mode; each reference form is a quirk of its own
    "clip_at_full_pqc": (("a178-clip-probability-full-pqc",),
                         "core.methods.TextSwitches(clip_probability_halved=False) for a run whose annex is 178A, with "
                         "par.run._quirks.clip_at_full_pqc (engines.statistical.noise.clip_probability(halved=False): the "
                         "clipping amplitude where the lower tail reaches P_qc)"),
    "clip_noise_random_jitter_only": (("a178-clip-noise-random-jitter",),
                                      "core.methods.TextSwitches(clip_noise_dual_dirac=False) for a run whose annex is 178A, with "
                                      "par.run._quirks.clip_noise_random_jitter_only (engines.statistical.noise.clip_rule: the "
                                      "clipping amplitude's Gaussian noise without the dual-Dirac jitter)"),
    "final_clip_after_ffe": (("a178-final-clip-after-ffe",),
                             "core.methods.TextSwitches(final_clip_from_input_noise=False) for a run whose annex is 178A, with "
                             "par.run._quirks.final_clip_after_ffe (engines.statistical.noise: the final quantization step "
                             "from the interference and noise after the feed-forward filter)"),
    "isi_clipped_cursors": (("a178-isi-clipped-cursors",),
                            "core.methods.TextSwitches(isi_with_solved_dfe=False) for a run whose annex is 178A, with "
                            "par.run._quirks.isi_clipped_cursors (engines.statistical.report.solved_dfe_taps gives None: the "
                            "residual ISI without each post-cursor clipped to its feedback limit)"),
    "mlse_scaled_pdf": (("a178-mlse-scaled-pdf",),
                        "core.methods.TextSwitches(mlse_added_gaussian_noise=False) for a run whose annex is 178A, with "
                        "par.run._quirks.mlse_scaled_pdf (engines.statistical.report.mlse_gain: the added receiver noise as "
                        "the PDF scaled by Delta COM_an)"),
    "mlse_der_gate": (("a178-mlse-der-gate",),
                      "core.methods.TextSwitches(mlse_whatever_der=False) for a run whose annex is 178A, with "
                      "par.run._quirks.mlse_der_gate (engines.statistical.report.mlse_gain: the gain only where the DFE's "
                      "detector error ratio is at most DER_CDR)"),
    "mlse_sheet_feedback_taps": (("a178-mlse-nb",),
                                 "core.methods.TextSwitches(mlse_one_feedback_tap=False) for a run whose annex is 178A, with "
                                 "par.run._quirks.mlse_sheet_feedback_taps (engines.statistical.flow.one_feedback_tap not "
                                 "applied: COM_DFE with the parameter set's feedback taps)"),
    # the eighth, the joint placement of the floating Rx FFE groups, follows the text in clean mode too
    "rx_ffe_banks_one_at_a_time": (("a178-rxffe-banks-greedy",),
                                   "core.methods.TextSwitches(rx_ffe_banks_joint=False) for a run whose annex is 178A, with "
                                   "par.run._quirks.rx_ffe_banks_one_at_a_time (engines.statistical.candidate._floating_bank_search "
                                   "through core.signal.dsp.taps.greedy_bank_search: the floating Rx FFE groups placed one at a time, "
                                   "each where the figure of merit with tap limits is highest)"),
    # the text's forms in clean mode, each reference form a switch of its own
    "icn_f2_normalization": (("noise-icn-normalization",),
                             "engines.statistical.noise.xtalk_icn_v(normalize_by_f2=True) with par.run._quirks.icn_f2_normalization "
                             "(the integrated crosstalk noise normalized by the sheet's f_2 in place of the symbol rate f_b)"),
    "gaussian_span_doubled": (("noise-gaussian-span",),
                              "engines.statistical.noise.gaussian_half_span(doubled=True) with par.run._quirks.gaussian_span_doubled "
                              "(every Gaussian of the final PDF truncated at +-2 Q^-1(DER_0) sigma, or twice a stated crest factor)"),
    "ani_bin_centre": (("noise-ani-bin-centre",),
                       "core.analysis.eye.amplitude_at_probability_v(bin_centre=True) with par.run._quirks.ani_bin_centre (A_ni, "
                       "the added noise's A_ni and P_an^-1(DER_MLSD) at the centre of the first bin past the probability)"),
    "sigma_n_file_grid": (("noise-sigma-n-file-grid",),
                          "engines.statistical.noise.rx_noise_sigma(file_grid_only=True) with par.run._quirks.sigma_n_file_grid "
                          "(sigma_N integrated over the channel file's frequencies only)"),
    "ac_cm_noise_in_sigma_n": (("noise-ac-cm-in-sigma-n",),
                               "engines.statistical.noise.rx_noise_sigma(ac_cm_noise=True) with par.run._quirks.ac_cm_noise_in_sigma_n "
                               "(a sheet's AC_CM_RMS adds a common-mode noise term to sigma_N)"),
    "mlse_truncated_der": (("a178-mlse-truncated-der",),
                           "engines.statistical.report.mlse_gain with par.run._quirks.mlse_truncated_der (COM from the detector error "
                           "ratio truncated at N_tc, and DER_MLSE reported as the DFE's CDF at the equivalent amplitude)"),
    "erl_loss_gate_needs_dfe_span": (("tdr-erl-loss-needs-nbx",),
                                     "core.analysis.tdr.erl_weight(loss_only_with_dfe_span=True) with "
                                     "par.run._quirks.erl_loss_gate_needs_dfe_span (G_loss of Equation (93A-62) only when N_bx > 0)"),
    "ht_with_sheet_flags_only": (("chan-ht-sheet-flags-only",),
                                 "engines.statistical.channels.transmitter_closing(edge_with_flags_only=True) with "
                                 "par.run._quirks.ht_with_sheet_flags_only (H_t on the signal paths only with T_r_filter_type 1 or "
                                 "IDEAL_TX_TERM), and system.reference._edge with the same (the sheet's reference link's die port"
                                 ")"),
    "ts_on_grid": (("eq-ts-grid",),
                   "engines.statistical.candidate.instant_fraction(on_grid=True) with par.run._quirks.ts_on_grid (t_s of "
                   "Equation (93A-25) at the grid sample the rule chooses, not resolved between samples); under the same switch "
                   "a given setting's fraction is not read (engines.statistical.evaluate.Evaluator, a given instant: its grid "
                   "sample), nor a sampler's phase between grid samples in the statistical walk with no clock recovery "
                   "(engines.statistical.walk.walk: the nearest grid sample)"),
    "srn_butterworth_only": (("noise-srn-butterworth-only",),
                             "engines.statistical.noise.rx_noise_filter(butterworth_only=True) with par.run._quirks.srn_butterworth_only "
                             "(S_rn through the fourth-order Butterworth of Equation (93A-20) whatever filters the signal takes)"),
}

#: field -> register ids
FIELD_IDS: dict[str, tuple[str, ...]] = {k: v[0] for k, v in _TABLE.items()}
#: register id -> field
ID_FIELDS: dict[str, str] = {i: k for k, ids in FIELD_IDS.items() for i in ids}
#: register id -> the product parameter(s) that reproduce it
SWITCHES: dict[str, str] = {i: v[1] for k, v in _TABLE.items() for i in v[0]}
#: every register id with a switch
QUIRK_IDS: tuple[str, ...] = tuple(ID_FIELDS)

#: keyword-only parameter name (the same name wherever it appears) -> the register ids its non-default
#: value reproduces; the reference manual's "COM compatibility" notes are built from it
PARAMETERS: dict[str, tuple[str, ...]] = {
    "snap_to_grid": ("noise-conv-grid-snap",),
    "eps_floor": ("noise-gaussian-floor",),
    "drop_small_cursors": ("noise-small-cursor-drop",),
    "overwrite_end_bins": ("noise-pdf-stretch-ends",),
    "sequential_sum": ("noise-rms-pairwise",),
    "next_bin": ("noise-colon-grid", "noise-der-dfe-bin-edge"),
    "skip_edge_uis": ("noise-phase-window",),
    "trim_edge_uis": ("noise-jitter-wrap-row",),
    "jitter_trim_edge_uis": ("noise-jitter-wrap-row",),
    "unsquared_equalizers": ("noise-xtalk-weight",),
    "skip_tap": ("noise-qn-cursor-skip",),
    "grid": ("noise-qn-stretched-uniform",),
    "n_minus_one": ("chan-td-fd-axis",),
    "shifted_gate": ("chan-causality-gate",),
    "f_step_hz": ("chan-time-base",),
    "record_start_s": ("tdr-avg-start-offset",),
    "include_sample_after_window": ("tdr-erl-window-end",),
    "offset_bottom_window": ("chan-vma-offset",),
    "mm_limit_residue": ("eq-mm-bmax", "eq-mm-post-cursor-floor"),
    "limit_scale": ("eq-mmse-inverted-limits",),
    "circular": ("eq-circular-ffe",),
    "shape_squared": ("noise-eta0-shape-squared",),
    "hp_without_sqrt": ("noise-hp-sigma-no-sqrt",),
    "whole_ui_only": ("noise-sndr-ref-whole-ui",),
    "next_bin_riln": ("chan-riln-offset",),
    "port1_values": ("tdr-modal-erlrms-port",),
    "without_shelf": ("noise-srn-ctf-cl120e",),
    "first_element": ("noise-ctle-first-element",),
    "first_pass_only": ("cal-td-first-pass-only",),
    "without_rx_package": ("noise-cal-no-rx-package",),
    "hr_twice": ("noise-cal-hr-twice",),
    "injected_noise_edge": ("noise-psdrxcal-tx-edge",),
    "injected_noise_termination": ("noise-psdrxcal-tx-termination",),
    "normalize_by_f2": ("noise-icn-normalization",),
    "doubled": ("noise-gaussian-span",),
    "bin_centre": ("noise-ani-bin-centre",),
    "file_grid_only": ("noise-sigma-n-file-grid",),
    "ac_cm_noise": ("noise-ac-cm-in-sigma-n",),
    "truncated_der": ("a178-mlse-truncated-der",),
    "loss_only_with_dfe_span": ("tdr-erl-loss-needs-nbx",),
    "edge_with_flags_only": ("chan-ht-sheet-flags-only",),
    "butterworth_only": ("noise-srn-butterworth-only",),
    "on_grid": ("eq-ts-grid",),
}

_SAME = ("LinkElf already does what the COM reference code 4.17.0 does (kept: needed to match the reference code and accepted as "
         "the default)")
_NO_DIFF = "no recorded call of the COM reference code distinguishes its behaviour from LinkElf's, so there is nothing to switch"
_UNSEEN = "not exercised by the recordings; LinkElf's behaviour is the documented clean one"
_ADAPTER = ("reproduced in the replay adapters' COM argument handling; "
            "no product function computes it differently")

#: register id -> why it has no switch
NOT_SWITCHABLE: dict[str, str] = {
    "eq-mmse-sequential-clip": "a spec procedure, not a quirk: Annex 178A's sequential tap limits are LinkElf's "
                               "default (SheetSetup.mmse_tap_limits='sequential'), the same as COM",
    "eq-dfe-clipper-inverted-limits": _NO_DIFF,
    "eq-bank-removal-order": _NO_DIFF,
    "chan-rounded-butterworth": "not a quirk since 2026-11-03: Eq. (93A-20) prints the rounded "
                                "coefficients COM uses, and LinkElf's 4th-order Butterworth uses them by default",
    "eq-mm-rise-threshold": _SAME + " (core.signal.dsp.taps.sample_point(rise_fraction=0.01))",
    "eq-ffe-zero-scalar": _ADAPTER,
    "eq-tx-sweep-post-rule": _NO_DIFF,
    "eq-ts-anchor-oracle": "a COM config setting (ts_anchor), read from the config like any parameter",
    "eq-failed-best-missing-field": "the COM reference code stops with an error; there is no COM result to reproduce",
    "model-ctle-gain-invariance": "a modelling question, not a separate behaviour: COM's choice follows from "
                                  "noise-ctle-first-element (switch ctle_first_element)",
    "chan-ctle-pseudo-pole": _NO_DIFF,
    "chan-phase-exact-zero": _SAME,
    "chan-phase-integer-unwrap": _SAME,
    "chan-phase-lf-repair": _SAME,
    "chan-phase-hf-trend": _SAME,
    "chan-tline-zero-length": _SAME,
    "chan-mag-floor": _NO_DIFF,
    "chan-polyfit-qr": _NO_DIFF,
    "chan-pad-denormal": _NO_DIFF,
    "chan-pkg-freq-floor": _NO_DIFF,
    "chan-pam-zero-fill": _NO_DIFF,
    "chan-cicp-chol": _NO_DIFF,
    "noise-isi-tap-limit": _SAME,
    "noise-psd-no-mirror": _NO_DIFF,
    "noise-jitter-first-ui-shift-off": _NO_DIFF,
    "data-prbs13q": _SAME + " (core.signal.sources.symbols generates COM's 4,095-symbol PRBS13Q)",
    "data-skew-pn-swap": _ADAPTER + "; not exercised by the recordings",
    "data-td-keyword-case": _UNSEEN + " (a command-line detail)",
    "data-config2mat-start-blocks": _UNSEEN + " (a file-handling detail)",
    "data-m-r0-mandatory": _SAME,
    "data-ftr-fv": _ADAPTER,
    "chan-hf-trend-degenerate": "the impulse response matches COM; COM's NaN response (an empty average) is not "
                                "reproduced because it makes the causality loop run forever",
    "noise-slow-clip-renorm": _SAME,
    "chan-acbw-smooth-field": _UNSEEN,
    "chan-cd-cm-rms-sqrt-sigma": _SAME + " (reproduced unchanged, pending a decision against the Annex text)",
    "chan-td-fd-fillin-half": _SAME + " (reproduced unchanged, pending a decision against the Annex text)",
    "tdr-degenerate-erlrms-sign": _SAME + " (reproduced unchanged, pending a decision against the Annex text)",
    "noise-srn-cl93-empty-fhp": "the COM reference code stops with an error; there is no COM result to reproduce",
    "chan-cm-trace-impedance": _SAME + " (reproduced unchanged, pending a decision)",
    "chan-cm-pass-one-path": _SAME + " (reproduced unchanged, pending a decision)",
    "chan-td-ctf-grid": "the COM reference code outgrows the machine's memory in this step; there is no COM result to reproduce",
    "chan-td-fd-fillin-step": _SAME + " (reproduced unchanged; its only reader refuses pulse-response input)",
    "tdr-modal-erl-report-empty": _SAME + " (engines.statistical.channels.tdr_erl_report)",
}


@dataclass(frozen=True)
class ComQuirks:
    """Switches that reproduce the quirks of the IEEE 802.3 COM reference code 4.17.0, all off by default.

    Off is LinkElf's behaviour (the IEEE 802.3 text where it says something); on reproduces the COM
    reference code :data:`COM_REFERENCE_VERSION`. Each field is one family of verification switches
    (:data:`FIELD_IDS`) and sets the product parameters listed in :data:`SWITCHES`. With every field
    on, the statistical engine reproduces the reference code's results on the recorded cases (margin_db within
    1e-6 dB, every field at 1e-10 relative with the documented end-to-end exceptions). Clean mode, every
    switch off, is the default; this mode exists so the match with the reference code stays checkable.

    Build one with :meth:`none`, :meth:`com_4p17p0`, :meth:`only` or :meth:`without`, or pass
    ``_quirks="4.17.0"`` (or a list of register ids) to
    :func:`linkelf.engines.statistical.setup.sheet_setup`.

    Eight fields are the reference forms of the switches of Annex 178A (``clip_at_full_pqc`` to
    ``mlse_sheet_feedback_taps``; ``rx_ffe_banks_one_at_a_time``, the floating Rx FFE groups placed one at a
    time): they act through the switches a run takes when it names none, each turning its switch of
    :class:`linkelf.core.methods.TextSwitches` off (:func:`linkelf.core.methods.text_switches_default`); a run that names its
    ``text_switches`` takes those as given.

    Ten fields are the reference forms of the fixes toward the text: ``icn_f2_normalization`` to
    ``ts_on_grid``. Each is on in :meth:`com_4p17p0` and off by default, as every other.
    """

    causality_gate: bool = False  #: chan-causality-gate
    riln_offset: bool = False  #: chan-riln-offset
    ht_one_pass: bool = False  #: chan-ht-one-pass
    fom_ild_sum: bool = False  #: chan-fom-ild-sum
    td_fd_axis: bool = False  #: chan-td-fd-axis
    time_base: bool = False  #: chan-time-base
    vma_offset: bool = False  #: chan-vma-offset
    circular_ffe: bool = False  #: eq-circular-ffe
    mm_limit_residue: bool = False  #: eq-mm-bmax, eq-mm-post-cursor-floor
    mmse_signed_limits: bool = False  #: eq-mmse-inverted-limits
    cdf_next_bin: bool = False  #: noise-colon-grid, noise-der-dfe-bin-edge
    conv_grid_snap: bool = False  #: noise-conv-grid-snap
    ctle_first_element: bool = False  #: noise-ctle-first-element
    srn_cl120d_form: bool = False  #: noise-srn-ctf-cl120e
    cal_td_first_pass_only: bool = False  #: cal-td-first-pass-only
    eta0_shape_squared: bool = False  #: noise-eta0-shape-squared
    gaussian_eps_floor: bool = False  #: noise-gaussian-floor
    hp_sigma_no_sqrt: bool = False  #: noise-hp-sigma-no-sqrt
    jitter_wrap_rows: bool = False  #: noise-jitter-wrap-row
    stretch_overwrite_ends: bool = False  #: noise-pdf-stretch-ends
    phase_skip_edge_uis: bool = False  #: noise-phase-window
    qn_skip_cursor: bool = False  #: noise-qn-cursor-skip
    qn_not_through_rxffe: bool = False  #: noise-qn-not-rxffe
    qn_stretched_uniform: bool = False  #: noise-qn-stretched-uniform
    rms_sequential_sum: bool = False  #: noise-rms-pairwise
    drop_small_cursors: bool = False  #: noise-small-cursor-drop
    sndr_ref_whole_ui: bool = False  #: noise-sndr-ref-whole-ui
    xtalk_weight_unsquared: bool = False  #: noise-xtalk-weight
    tdr_avg_start_offset: bool = False  #: tdr-avg-start-offset
    erl_window_extra_sample: bool = False  #: tdr-erl-window-end
    eye_without_cal_noise: bool = False  #: noise-psdrxcal-eye-no-injected
    modal_erlrms_port1: bool = False  #: tdr-modal-erlrms-port
    fom_xtalk_spectral: bool = False  #: noise-fom-xtalk-icn
    floating_bank_search: bool = False  #: eq-floating-bank-search
    cal_noise_no_rx_package: bool = False  #: noise-cal-no-rx-package
    cal_noise_hr_twice: bool = False  #: noise-cal-hr-twice
    injected_noise_tx_edge: bool = False  #: noise-psdrxcal-tx-edge
    injected_noise_tx_termination: bool = False  #: noise-psdrxcal-tx-termination
    clip_at_full_pqc: bool = False  #: a178-clip-probability-full-pqc
    clip_noise_random_jitter_only: bool = False  #: a178-clip-noise-random-jitter
    final_clip_after_ffe: bool = False  #: a178-final-clip-after-ffe
    isi_clipped_cursors: bool = False  #: a178-isi-clipped-cursors
    mlse_scaled_pdf: bool = False  #: a178-mlse-scaled-pdf
    mlse_der_gate: bool = False  #: a178-mlse-der-gate
    mlse_sheet_feedback_taps: bool = False  #: a178-mlse-nb
    rx_ffe_banks_one_at_a_time: bool = False  #: a178-rxffe-banks-greedy
    icn_f2_normalization: bool = False  #: noise-icn-normalization
    gaussian_span_doubled: bool = False  #: noise-gaussian-span
    ani_bin_centre: bool = False  #: noise-ani-bin-centre
    sigma_n_file_grid: bool = False  #: noise-sigma-n-file-grid
    ac_cm_noise_in_sigma_n: bool = False  #: noise-ac-cm-in-sigma-n
    mlse_truncated_der: bool = False  #: a178-mlse-truncated-der
    erl_loss_gate_needs_dfe_span: bool = False  #: tdr-erl-loss-needs-nbx
    ht_with_sheet_flags_only: bool = False  #: chan-ht-sheet-flags-only
    srn_butterworth_only: bool = False  #: noise-srn-butterworth-only
    ts_on_grid: bool = False  #: eq-ts-grid

    @classmethod
    def none(cls) -> "ComQuirks":
        """Every switch off: LinkElf's behaviour (the default)."""
        return cls()

    @classmethod
    def com_4p17p0(cls) -> "ComQuirks":
        """Every switch on: the behaviour of the IEEE 802.3 COM reference code 4.17.0."""
        return cls(**{f.name: True for f in fields(cls)})

    @classmethod
    def only(cls, ids: Iterable[str]) -> "ComQuirks":
        """The switches of the given register ids (or field names) on, the rest off."""
        return cls(**{f: True for f in _fields_of(ids)})

    def without(self, ids: Iterable[str]) -> "ComQuirks":
        """This setting with the switches of the given register ids (or field names) off."""
        return replace(self, **{f: False for f in _fields_of(ids)})

    def with_(self, ids: Iterable[str]) -> "ComQuirks":
        """This setting with the switches of the given register ids (or field names) on."""
        return replace(self, **{f: True for f in _fields_of(ids)})

    def enabled_fields(self) -> tuple[str, ...]:
        """Names of the switches that are on."""
        return tuple(f.name for f in fields(self) if getattr(self, f.name))

    def applied_ids(self) -> tuple[str, ...]:
        """Register ids of the switches that are on, in :data:`QUIRK_IDS` order."""
        on = set(self.enabled_fields())
        return tuple(i for i in QUIRK_IDS if ID_FIELDS[i] in on)

    def __bool__(self) -> bool:
        return bool(self.enabled_fields())


def _fields_of(ids: Iterable[str]) -> list[str]:
    if isinstance(ids, str):
        ids = [ids]
    out = []
    for i in ids:
        for part in str(i).split("+"):  # a family named by its ids joined with '+'
            if part in FIELD_IDS:
                out.append(part)
            elif part in ID_FIELDS:
                out.append(ID_FIELDS[part])
            elif part in NOT_SWITCHABLE:
                raise ValueError(f"quirk {part!r} has no switch: {NOT_SWITCHABLE[part]}")
            else:
                raise ValueError(f"unknown COM quirk {part!r}")
    return out


def as_com_quirks(value) -> ComQuirks:
    """A :class:`ComQuirks` from what the engine options accept.

    ``None``, ``()``, ``"none"`` or ``False``: every switch off. ``"4.17.0"`` (or ``"all"``): every switch
    on. A :class:`ComQuirks`: itself. An iterable of register ids or field names: those on.

    Examples
    --------
    >>> as_com_quirks("4.17.0") == ComQuirks.com_4p17p0(), as_com_quirks(None) == ComQuirks()
    (True, True)
    """
    if isinstance(value, ComQuirks):
        return value
    if value is None or value is False or (isinstance(value, (tuple, list)) and not value):
        return ComQuirks()
    if isinstance(value, str):
        if value.lower() in ("none", ""):
            return ComQuirks()
        if value in (COM_REFERENCE_VERSION, "4p17p0", "all"):
            return ComQuirks.com_4p17p0()
        return ComQuirks.only([value])
    return ComQuirks.only(list(value))

