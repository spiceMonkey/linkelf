"""The statistical engine's parameters: typed, grouped by what they describe, each field with its unit and its source.

A run needs a few hundred numbers, switches and tables. :class:`Parameters` holds them in groups, one object each:
``signal``, ``tx``, ``file``, ``package``, ``board``, ``ctle``, ``ffe``, ``dfe``, ``rx``, ``noise``, ``response``, ``search``,
``calibration``, ``report``, ``display`` and ``run``. The first fifteen are read from a config sheet
(:func:`linkelf.io.com_params.parameters_from_sheet`), and ``run`` is what a run sets as it goes. A field that a sheet did not give
and has no default is None.

The fields carry their description as metadata, ``unit`` and ``source``: where the value comes from, a sheet entry by its name, or
how it is derived. :func:`parameter_fields` lists them. ``record`` is the name the value has in a command line's overrides
(``"param.<name>"``, ``"OP.<name>"``), so an override keeps its spelling: :func:`record_field` finds the field.

A value is held as the reader gives it. Nothing here converts a type or a unit.

Groups are plain mutable objects, because a run fills ``run`` and narrows a few others as it goes. :meth:`Parameters.copy` gives
working copies, group by group, and :meth:`Parameters.with_response` a view with other response steps that shares the rest.

Examples
--------
>>> p = Parameters()
>>> p.signal.f_baud_hz = 53.125e9
>>> q = p.copy()
>>> q.signal.f_baud_hz = 26.5625e9
>>> p.signal.f_baud_hz, q.signal.f_baud_hz
(53125000000.0, 26562500000.0)
>>> record_field("param.fb"), [f.unit for f in parameter_fields() if f.path == "signal.f_baud_hz"]
('signal.f_baud_hz', ['Hz'])
"""

from __future__ import annotations

import copy
from dataclasses import dataclass, field, fields
from typing import Any, NamedTuple

import numpy as np

__all__ = ["Signal", "Tx", "ChannelFile", "Package", "Board", "CtleTable", "RxFfe", "Dfe", "Rx", "Noise", "ResponseSteps", "Search", "Calibration", "Report", "Display", "Run",
           "Parameters", "ParameterField", "parameter_fields", "record_field", "get_record", "set_record", "to_records",
           "get_field", "set_field", "vec", "fvec", "truth"]


def vec(x) -> np.ndarray:
    """``x`` as a flat array (column-major for 2-D input).

    Examples
    --------
    >>> vec([[1, 2], [3, 4]]).tolist()
    [1, 3, 2, 4]
    """
    return np.atleast_1d(np.asarray(x)).ravel(order="F")


def fvec(x) -> np.ndarray:
    """``x`` as a flat float array.

    Examples
    --------
    >>> fvec(1).dtype.name
    'float64'
    """
    return vec(x).astype(float)


def truth(x) -> bool:
    """The truth of a switch as a sheet holds it: non-empty and all non-zero, or for text non-empty.

    Examples
    --------
    >>> truth(1), truth([]), truth([1, 0]), truth("on")
    (True, False, False, True)
    """
    if isinstance(x, str):
        return bool(x)
    a = np.asarray(x)
    return bool(a.size) and bool(np.all(a != 0))


def _f(record: str | None, unit: str, source: str) -> Any:
    """A field: its name in a command line's overrides, its unit, and where it comes from."""
    return field(default=None, metadata={"record": record, "unit": unit, "source": source})


@dataclass(slots=True)
class Signal:
    """The line code and the clock."""

    f_baud_hz: float = _f('param.fb', 'Hz', 'f_b, given in GHz')
    ui_s: float = _f('param.ui', 's', 'derived: 1 / f_b')
    samples_per_ui: float = _f('param.samples_per_ui', 'samples', 'M')
    sample_dt_s: float = _f('param.sample_dt', 's', 'derived: UI / M')
    n_levels: float = _f('param.levels', '', 'L')
    rlm: float = _f('param.R_LM', '', 'R_LM')
    sigma_x: float = _f('param.sigma_X', '', 'derived from L: the RMS symbol value at a unit peak')
    der_target: float = _f('param.specBER', '', 'DER_0')
    der_cdr: float = _f('param.DER_CDR', '', 'DER_CDR')
    der_peak: float = _f('param.P_peak', '', 'P_peak')


@dataclass(slots=True)
class Tx:
    """The transmitter: its FFE range, its swing and its edge."""

    ffe_steps: dict = field(default_factory=dict, metadata={"record": None, "unit": "", "source": 'c(-1), c(1) and on: the values of each tap, by "cm<k>" and "cp<k>"'})
    c0_min: float = _f('param.tx_ffe_c0_min', '', 'c(0)')
    dynamic_ffe: int = _f('op.dynamic_txffe', '', 'Dynamic TXFFE')
    presets: object = _f('param.preset', '', 'preset_txffe')
    a_v: np.ndarray = _f('param.a_thru', 'V', 'A_v, or the package blocks')
    a_fe: np.ndarray = _f('param.a_fext', 'V', 'A_fe, or the package blocks')
    a_ne: np.ndarray = _f('param.a_next', 'V', 'A_ne, or the package blocks')
    a_ft: float = _f('param.a_icn_fext', 'V', 'A_ft')
    a_nt: float = _f('param.a_icn_next', 'V', 'A_nt')
    snr_tx_db: np.ndarray = _f('param.SNDR', 'dB', 'SNR_TX')
    snr_tx_on_signal: float | int = _f('param.S_tn_w_AM', '', 'S_tn_w_AM')
    snr_with_c0: int = _f('op.SNR_TXwC0', '', 'SNR_TXwC0')
    t_r_ns: float = _f('op.transmitter_transition_time', 'ns', 'T_r')
    t_r_meas_point: int = _f('op.T_r_meas_point', '', 'T_r_meas_point')
    t_r_filter_type: int = _f('op.T_r_filter_type', '', 'T_r_filter_type')
    force_t_r: float = _f('op.FORCE_TR', '', 'FORCE_TR')


@dataclass(slots=True)
class ChannelFile:
    """How the channel files are read and over what band they count."""

    z0_ohm: float = _f('param.Z0', 'ohm', 'R_0')
    z_t_ohm: float = _f('param.Z_t', 'ohm', 'Z_t')
    f_lim_hz: float = _f('param.flim', 'Hz', 'flim')
    f_1_hz: float = _f('param.f1', 'Hz', 'f_1')
    f_2_hz: float = _f('param.f2', 'Hz', 'f_2')
    f_2_ild_hz: float = _f('param.f2_ild', 'Hz', 'f_2_ILD')
    f_min_hz: float = _f('param.max_start_freq', 'Hz', 'f_min')
    delta_f_hz: float = _f('param.max_freq_step', 'Hz', 'Delta_f')
    port_order: np.ndarray = _f('param.snpPortsOrder', '', 'Port Order, 1-based; a run fills it from the first file when the sheet does not')
    kappa1: int = _f('param.kappa1', '', 'kappa1')
    kappa2: int = _f('param.kappa2', '', 'kappa2')
    tx_p_skew_ps: float | int = _f('param.Txpskew', 'ps', 'Txpskew')
    tx_n_skew_ps: float | int = _f('param.Txnskew', 'ps', 'Txnskew')
    rx_p_skew_ps: float | int = _f('param.Rxpskew', 'ps', 'Rxpskew')
    rx_n_skew_ps: float | int = _f('param.Rxnskew', 'ps', 'Rxnskew')
    n_fext: float = _f('param.num_fext', '', 'the command line')
    n_next: float = _f('param.num_next', '', 'the command line')
    n_files: float = _f('param.num_s4p_files', '', 'the command line')
    f_v: float = _f('param.f_v', '', 'f_v')
    f_f: float = _f('param.f_f', '', 'f_f')
    f_n: float = _f('param.f_n', '', 'f_n')
    runtag: str = _f('op.RUNTAG', '', 'RUNTAG')
    td_input: bool = _f('op.TDMODE', '', 'TDMODE, or the command line')
    get_fd: bool = _f('op.GET_FD', '', 'Display frequency domain, or the command line')


@dataclass(slots=True)
class Package:
    """The packages and the dies, with their package cases."""

    blocks: dict = _f('param.PKG', '', ".START blocks: the reader's values of each, by its name")
    names: list = _f('param.PKG_NAME', '', 'PKG_NAME: the block of the Tx side and of the Rx side')
    r_die_ohm: np.ndarray = _f('param.R_diepad', 'ohm', 'R_d, or the package blocks')
    c_die_f: np.ndarray = _f('param.C_diepad', 'F', 'C_d, given in nF')
    l_comp_h: np.ndarray = _f('param.L_comp', 'H', 'L_s, given in nH')
    c_bump_f: np.ndarray = _f('param.C_bump', 'F', 'C_b, given in nF')
    c_ball_f: np.ndarray = _f('param.C_pkg_board', 'F', 'C_p, given in nF, or the package blocks')
    c_via_f: np.ndarray = _f('param.C_v', 'F', 'C_v, given in nF')
    z_c_ohm: np.ndarray = _f('param.pkg_Z_c', 'ohm', 'package_Z_c: a Tx row and an Rx row, or the package blocks')
    gamma_coeffs: np.ndarray = _f('param.pkg_gamma0_a1_a2', '', 'package_tl_gamma0_a1_a2, or the package blocks')
    tau_ns_per_mm: float = _f('param.pkg_tau', 'ns/mm', 'package_tl_tau, or the package blocks')
    lengths_tx_mm: np.ndarray = _f('param.z_p_tx_cases', 'mm', 'z_p (TX): one row per package case')
    lengths_next_mm: np.ndarray = _f('param.z_p_next_cases', 'mm', 'z_p (NEXT)')
    lengths_fext_mm: np.ndarray = _f('param.z_p_fext_cases', 'mm', 'z_p (FEXT)')
    lengths_rx_mm: np.ndarray = _f('param.z_p_rx_cases', 'mm', 'z_p (RX)')
    padded_tx_mm: np.ndarray = _f('param.z_p_tx_casesx', 'mm', 'derived: a two-segment z_p (TX), padded to four')
    padded_next_mm: np.ndarray = _f('param.z_p_next_casesx', 'mm', 'derived: the same, z_p (NEXT)')
    padded_fext_mm: np.ndarray = _f('param.z_p_fext_casesx', 'mm', 'derived: the same, z_p (FEXT)')
    padded_rx_mm: np.ndarray = _f('param.z_p_rx_casesx', 'mm', 'derived: the same, z_p (RX)')
    n_segments: int = _f('param.flex', '', 'derived: the columns of z_p (TX)')
    case_select: float | np.ndarray = _f('op.pkg_len_select', '', 'z_p select: the rows a run takes, 1-based')
    tx_ffe_preset: int = _f('param.PKG_Tx_FFE_preset', '', 'PKG_Tx_FFE_preset')
    tx_die_row: int = _f('param.Tx_rd_sel', '', 'derived: which entry of R_d is the Tx die, 1-based')
    rx_die_row: int = _f('param.Rx_rd_sel', '', 'derived: the same for the Rx die')
    include: bool = _f('op.INC_PACKAGE', '', 'INC_PACKAGE')
    ideal_tx: bool = _f('op.IDEAL_TX_TERM', '', 'IDEAL_TX_TERM')
    ideal_rx: bool = _f('op.IDEAL_RX_TERM', '', 'IDEAL_RX_TERM')
    worst_case_port_z: bool = _f('op.WC_PORTZ', '', 'WC_PORTZ')
    imbalance_z: int = _f('param.imb_Z_fctr', '', 'imb_Z_fctr')
    imbalance_c: int = _f('param.imb_C_fctr', '', 'imb_C_fctr')


@dataclass(slots=True)
class Board:
    """The board traces between a package and the channel."""

    include: float = _f('op.include_pcb', '', 'Include PCB: 0 none, 1 both sides, 2 the Rx side')
    c_near_f: np.ndarray = _f('param.C_0', 'F', 'C_0, given in nF')
    c_far_f: np.ndarray = _f('param.C_1', 'F', 'C_1, given in nF')
    gamma_coeffs: np.ndarray = _f('param.brd_gamma0_a1_a2', '', 'board_tl_gamma0_a1_a2')
    tau_ns_per_mm: float = _f('param.brd_tau', 'ns/mm', 'board_tl_tau')
    z_c_ohm: np.ndarray = _f('param.brd_Z_c', 'ohm', 'board_Z_c')
    length_tx_mm: float = _f('param.z_bp_tx', 'mm', 'z_bp (TX)')
    length_next_mm: float = _f('param.z_bp_next', 'mm', 'z_bp (NEXT)')
    length_fext_mm: float = _f('param.z_bp_fext', 'mm', 'z_bp (FEXT)')
    length_rx_mm: float = _f('param.z_bp_rx', 'mm', 'z_bp (RX)')
    inc_reflect: int = _f('op.inc_reflect_board', '', 'inc_reflect_board')


@dataclass(slots=True)
class CtleTable:
    """The CTLE's tables and the limits on them."""

    include: int = _f('op.INCLUDE_CTLE', '', 'INCLUDE_CTLE')
    kind: str = _f('param.CTLE_type', '', 'CTLE_type, or from which entries the sheet has')
    g_dc_db: float | np.ndarray = _f('param.ctle_gdc_values', 'dB', 'g_DC')
    f_z_hz: np.ndarray = _f('param.CTLE_fz', 'Hz', 'f_z, given in GHz; scaled by the gain for the CL120e form')
    f_p1_hz: np.ndarray = _f('param.CTLE_fp1', 'Hz', 'f_p1, given in GHz')
    f_p2_hz: np.ndarray = _f('param.CTLE_fp2', 'Hz', 'f_p2, given in GHz')
    g_dc2_db: np.ndarray = _f('param.g_DC_HP_values', 'dB', 'g_DC_HP')
    f_hp_hz: np.ndarray = _f('param.f_HP', 'Hz', 'f_HP_PZ, given in GHz')
    f_hp_z_hz: np.ndarray = _f('param.f_HP_Z', 'Hz', 'f_HP_Z, given in GHz')
    f_hp_p_hz: np.ndarray = _f('param.f_HP_P', 'Hz', 'f_HP_P, given in GHz')
    g_qual: np.ndarray = _f('param.gqual', 'dB', 'G_Qual')
    g2_qual: np.ndarray = _f('param.g2qual', 'dB', 'G2_Qual')
    gdc_min: float | int = _f('param.GDC_MIN', 'dB', 'GDC_MIN')


@dataclass(slots=True)
class RxFfe:
    """The receiver's FFE."""

    use: bool = _f('op.RxFFE', '', 'derived: a precursor or a postcursor tap asked for')
    pre_len: float | int = _f('param.ffe_pre_tap_len', '', 'ffe_pre_tap_len')
    post_len: float | int = _f('param.ffe_post_tap_len', '', 'ffe_post_tap_len')
    cmx: float | int = _f('param.RxFFE_cmx', '', 'ffe_pre_tap_len')
    cpx: float | int = _f('param.RxFFE_cpx', '', 'ffe_post_tap_len')
    step_size: int = _f('param.ffe_tap_step_size', '', 'ffe_tap_step_size')
    stepz: int = _f('param.RxFFE_stepz', '', 'ffe_tap_step_size')
    main_cursor_min: int = _f('param.ffe_main_cursor_min', '', 'ffe_main_cursor_min')
    pre_tap1_max: float = _f('param.ffe_pre_tap1_max', '', 'ffe_pre_tap1_max')
    post_tap1_max: float = _f('param.ffe_post_tap1_max', '', 'ffe_post_tap1_max')
    tapn_max: float = _f('param.ffe_tapn_max', '', 'ffe_tapn_max')
    backoff: int = _f('param.ffe_backoff', '', 'ffe_backoff')
    noise_ui: float | int = _f('param.num_ui_RXFF_noise', 'UI', 'num_ui_RXFF_noise')
    floating: bool = _f('param.Floating_RXFFE', '', 'derived: N_bg above 0 with an Rx FFE')
    cursor_gain: int | np.ndarray = _f('param.cursor_gain', '', 'crusor_gain, as a sheet spells it')
    opt_method: str = _f('op.FFE_OPT_METHOD', '', 'FFE_OPT_METHOD')
    float_ctl: str = _f('op.RXFFE_FLOAT_CTL', '', 'RXFFE FLOAT CTL')
    tap_constraint: str = _f('op.RXFFE_TAP_CONSTRAINT', '', 'RXFFE TAP CONSTRAINT')
    snr: int = _f('op.FFE_SNR', '', 'FFE_SNR')


@dataclass(slots=True)
class Dfe:
    """The DFE and its floating banks."""

    n_taps: float = _f('param.ndfe', '', 'N_b; a search takes N_f with floating banks')
    n_v: float = _f('param.N_v', '', 'N_v')
    n_bx: float = _f('param.N_bx', '', 'N_bx')
    n_bg: float = _f('param.N_bg', '', 'N_bg')
    n_bf: float = _f('param.N_bf', '', 'N_bf')
    n_bmax: float = _f('param.N_bmax', '', 'N_f, or N_b with no banks')
    n_f: float = _f('param.N_f', '', 'N_f')
    bmaxg: float = _f('param.bmaxg', '', 'bmaxg')
    b_float_rss_max: float | int = _f('param.B_float_RSS_MAX', '', 'B_float_RSS_MAX')
    n_tail_start: float | int = _f('param.N_tail_start', '', 'N_tail_start')
    step: int = _f('param.dfe_delta', '', 'N_b_step')
    bmax: float | np.ndarray = _f('param.bmax', '', 'b_max(1), b_max(2..N_b)')
    bmin: float | np.ndarray = _f('param.bmin', '', 'b_min(1), b_min(2..N_b)')
    floating: bool = _f('param.Floating_DFE', '', 'derived: N_bg above 0 with no Rx FFE')
    floating_development: int = _f('op.FloatingDFE_Development', '', 'FloatingDFE_Development')


@dataclass(slots=True)
class Rx:
    """The receiver around its equalizers: filters, sampling and the ADC."""

    f_r: float = _f('param.f_r', '', 'f_r')
    bt_cutoff: float = _f('param.fb_BT_cutoff', '', 'derived from f_r; a fraction of the baud rate')
    bw_cutoff: float = _f('param.fb_BW_cutoff', '', 'derived: f_r; a fraction of the baud rate')
    bt_order: int = _f('param.BTorder', '', 'BTorder')
    rc_start_hz: float = _f('param.RC_Start', 'Hz', 'RC_Start')
    rc_end_hz: float = _f('param.RC_end', 'Hz', 'RC_end')
    butterworth: float | int = _f('op.Butterworth', '', 'Butterworth')
    bessel_thomson: bool = _f('op.Bessel_Thomson', '', 'Bessel_Thomson')
    raised_cosine: int = _f('op.Raised_Cosine', '', 'Raised_Cosine')
    include_filter: int = _f('op.INCLUDE_FILTER', '', 'INCLUDE_TX_RX_FILTER')
    sample_adjust: np.ndarray = _f('param.ts_sample_adj_range', 'samples', 'sample_adjustment; a search takes one number as a range from 0')
    ts_anchor: float | int = _f('param.ts_anchor', '', 'ts_anchor')
    cdr: str = _f('op.CDR', '', 'CDR')
    n_qb: float | int = _f('param.N_qb', 'bit', 'N_qb')
    p_qc: float = _f('param.P_qc', '', 'P_qc')
    clip_method: str = _f('param.clip_method', '', 'Clip Method')
    mlse: float | int = _f('op.MLSE', '', 'MLSE')
    mlsd: int = _f('op.MLSD', '', 'MLSD')


@dataclass(slots=True)
class Noise:
    """The noise and the jitter a sheet states."""

    eta_0_v2_per_ghz: float = _f('param.eta_0', 'V^2/GHz', 'eta_0')
    sigma_rj_ui: float = _f('param.sigma_RJ', 'UI', 'sigma_RJ')
    a_dd_ui: float = _f('param.A_DD', 'UI', 'A_DD')
    ac_cm_rms_v: np.ndarray = _f('param.AC_CM_RMS', 'V', 'AC_CM_RMS')
    ac_cm_max_hz: float = _f('param.ACCM_MAX_Freq', 'Hz', 'ACCM_MAX_Freq')
    awgn_mv: float | int = _f('param.awgn_mv', 'mV', 'AC_CM_RMS')
    crest_factor: int = _f('param.Noise_Crest_Factor', '', 'Noise_Crest_Factor')
    icn_band_limit_hz: float = _f(None, 'Hz', "the band of the integrated crosstalk noise: its sum ends at the first frequency above it; "
                                              "None, the symbol rate f_b")
    f_hp_hz: float | int = _f('param.f_hp', 'Hz', 'f_hp')
    q: int = _f('param.Q', '', 'Q')
    q_budget_adj: int = _f('param.Q_budget_adj', '', 'Q_budget_adj')
    add_rx_noise: float | int = _f('param.add_rx_noise', 'dB', 'add_rx_noise, or the COM pass threshold')
    use_eta0_psd: int = _f('op.USE_ETA0_PSD', '', 'USE_ETA0_PSD')
    colored: int = _f('op.Do_Colored_Noise', '', 'Do_Colored_Noise')
    white: int = _f('op.Do_White_Noise', '', 'Do_White_Noise')
    crosstalk: int = _f('op.Do_XT_Noise', '', 'Do_XT_Noise')
    limit_jitter_to_dfe_span: bool = _f('op.LIMIT_JITTER_CONTRIB_TO_DFE_SPAN', '', 'LIMIT_JITTER_CONTRIB_TO_DFE_SPAN')
    bin_v: float = _f('op.BinSize', 'V', 'PDF bin size')
    force_bin: float | int = _f('op.force_pdf_bin_size', '', 'Force PDF bin size')


@dataclass(slots=True)
class ResponseSteps:
    """How a transfer function becomes a time response."""

    truncation_threshold: float = _f('op.impulse_response_truncation_threshold', '', 'Impulse response truncation threshold')
    interp_mag: str = _f('op.interp_sparam_mag', '', 'S-parameter magnitude extrapolation policy')
    interp_phase: str = _f('op.interp_sparam_phase', '', 'S-parameter phase extrapolation policy')
    zero_pad: float | int = _f('op.ZERO_PAD', '', 'ZERO_PAD')
    zero_pad_window_fb: float | int = _f('param.zero_pad_tukey_window_in_fb', '', 'zero_pad_tukey_window_in_fb')
    extrap_from: float = _f('op.fraction_of_F_range_start_extrap_from', '', 'fraction_of_F_range_start_extrap_from')
    enforce_causality: int = _f('op.ENFORCE_CAUSALITY', '', 'Enforce Causality')
    ec_rel_tol: float = _f('op.EC_REL_TOL', '', 'Enforce Causality REL_TOL')
    ec_diff_tol: float = _f('op.EC_DIFF_TOL', '', 'Enforce Causality DIFF_TOL')
    ec_pulse_tol: float = _f('op.EC_PULSE_TOL', '', 'Enforce Causality pulse start tolerance')


@dataclass(slots=True)
class Search:
    """The reference search and what stops it."""

    exe_mode: float | int = _f('op.EXE_MODE', '', 'EXE_MODE')
    ts_mode: str = _f('op.TS_SRCH_MODE', '', 'TS_SRCH_MODE')
    local: float = _f('param.LOCAL_SEARCH', '', 'Local Search')
    non_zero_local: float | int = _f('param.NonZeroLSMethod', '', 'Non-zero Local Search Method')
    min_radius: np.ndarray = _f('param.Overwrite_Min_Radius', '', 'Overwrite Minimum Radius')
    speed_up: float | int = _f('op.Optimize_loop_speed_up', '', 'Optimize_loop_speed_up')
    min_veo_v: float | int = _f('param.Min_VEO', 'V', 'EH_min')
    max_veo_v: float = _f('param.Max_VEO', 'V', 'EH_max')
    min_veo_test_mv: float | int = _f('param.Min_VEO_Test', 'mV', 'Min_VEO_Test or EH_min_test')
    do_not_compute_margin: float | int = _f('op.DO_NOT_COMPUTE_COM', '', 'NO_COM or DO_NOT_COMPUTE_COM')


@dataclass(slots=True)
class Calibration:
    """A receiver's calibration."""

    rx: float | int = _f('op.RX_CALIBRATION', '', 'RX_CALIBRATION')
    psd: bool | int = _f('op.PSDRXCAL', '', 'PSDRXCAL')
    rit_ref: str = _f('op.RIT_REF_PTR', '', 'RIT_REF_PTR')
    sigma_step_v: float = _f('op.sigma_bn_STEP', 'V', 'Sigma BBN step; a run halves it as it searches')
    bbn_q: int = _f('op.BBN_Q_factor', '', 'BBN Q factor')
    force_bbn_q: bool = _f('op.force_BBN_Q_factor', '', 'Force BBN Q factor')


@dataclass(slots=True)
class Report:
    """What a run reports: figures of merit, limits, TDR and ERL."""

    pass_threshold_db: float | int = _f('param.pass_threshold', 'dB', 'COM Pass threshold')
    erl_pass_threshold_db: float = _f('param.ERL_pass_threshold', 'dB', 'ERL Pass threshold')
    vec_pass_threshold_db: float | int = _f('param.VEC_pass_threshold', 'dB', 'VEC Pass threshold')
    d_p: int = _f('param.D_p', '', 'D_p')
    n_p: int = _f('param.N_p', '', 'N_p')
    trunc: int = _f('param.trunc', '', 'N_tc or trunc')
    t_o_mui: float | int = _f('param.T_O', 'mUI', 'T_O or T_h; 0 unless the interface is C2M')
    samples_for_c2m: float | int = _f('param.samples_for_C2M', '', 'samples_for_C2M')
    sigma_r: float = _f('param.sigma_r', '', 'sigma_r')
    qr: float = _f('param.Qr', '', 'Qr, or sigma_r')
    ql: float = _f('param.QL', '', 'QL, or T_O / Qr / 1000')
    skew_ps: int = _f('param.skew_ps', 'ps', 'skew_ps')
    tfx_ns: np.ndarray = _f('param.tfx', 'ns', 'fixture delay time; a run may fill it from the first file')
    tr_tdr_ns: float = _f('param.TR_TDR', 'ns', 'TR_TDR')
    beta_x: float = _f('param.beta_x', '', 'beta_x')
    rho_x: float = _f('param.rho_x', '', 'rho_x')
    grr: int = _f('param.Grr', '', 'Grr, or 2 when Gx is 1')
    grr_limit: int = _f('param.Grr_limit', '', 'Grr_limit')
    gx: int = _f('param.Gx', '', 'Gx')
    tukey_window: float = _f('param.Tukey_Window', '', 'the Tukey window entry of a sheet')
    delta_il: int = _f('param.delta_IL', '', 'delta_IL')
    t_dev: int = _f('param.T_dev', '', 'T_dev')
    flip: int = _f('param.flip', '', 'flip')
    erl: float = _f('op.ERL', '', 'ERL')
    erl_only: float = _f('op.ERL_ONLY', '', 'ERL_ONLY')
    ptdr: int = _f('op.PTDR', '', 'derived: 1 with ERL')
    tdr: float = _f('op.TDR', '', 'TDR, or 1 with WC_PORTZ')
    tdr_duration: int = _f('op.TDR_duration', '', 'TDR_duration')
    tdr_n: float = _f('op.N', 'UI', 'N')
    t_k_s: float = _f('op.T_k', 's', 'T_k, given in ns')
    tdr_with_tx_package: float = _f('op.TDR_W_TXPKG', '', 'TDR_W_TXPKG')
    tdr_butterworth: bool | float = _f('op.TDR_Butterworth', '', 'TDR_Butterworth')
    auto_tfx: float | int = _f('op.AUTO_TFX', '', 'AUTO_TFX')
    show_board: float | int = _f('op.SHOW_BRD', '', 'SHOW_BRD')
    rl_norm_test: int = _f('op.RL_norm_test', '', 'ERL_FOM')
    modal_erl: str = _f('op.Report_Modal_ERL', '', 'Report_Modal_ERL')
    cm_mask: float | int = _f('op.CM_MASK_REPORT', '', 'CM_MASK_REPORT')
    compute_riln: float | int = _f('op.COMPUTE_RILN', '', 'COMPUTE_RILN')
    compute_tdiln: float | int = _f('op.COMPUTE_TDILN', '', 'COMPUTE_TDILN, or COMPUTE_RILN')
    acbw: float | int = _f('op.ACBW', '', 'ACBW')
    sndr_ref: float | int = _f('op.SNDR_REF', '', 'SNDR_REF')
    simple_ep_model: bool = _f('op.use_simple_EP_model', '', 'Use simple error propagation model')
    nburst: float | int = _f('op.nburst', '', 'Max burst length calculated')
    error_propagation_margin: int = _f('op.COM_EP_margin', '', 'Error propagation COM margin')
    ew: bool | float = _f('op.EW', '', 'EW; on for C2M')
    phy: str = _f('op.PHY', '', 'PHY, or PMD_type')
    pmd_type: str = _f('op.PMD_type', '', 'PMD_type')
    tdecq: int | str = _f('op.TDECQ', '', 'TDECQ')
    histogram_window: str = _f('op.Histogram_Window_Weight', '', 'Histogram_Window_Weight')


@dataclass(slots=True)
class Display:
    """Entries of a sheet that set output, a display or an old model, and change no number here."""

    c: np.ndarray = _f('param.c', 'F', "a constant of the sheet's reader")
    alen: np.ndarray = _f('param.alen', 'mm', "a constant of the sheet's reader")
    az: np.ndarray = _f('param.az', 'ohm', "a constant of the sheet's reader")
    testing: int = _f('op.TESTING', '', 'the command line')
    config_to_mat_only: bool = _f('op.CONFIG2MAT_ONLY', '', 'the command line')
    save_config_to_mat: float = _f('op.SAVE_CONFIG2MAT', '', 'SAVE_CONFIG2MAT')
    save_keyword_file: int = _f('op.SAVE_KEYWORD_FILE', '', 'SAVE_KEYWORD_FILE')
    timestamp: int = _f('op.TIMESTAMP', '', 'TIMESTAMP')
    write_csv_transposed: float | int = _f('op.WRITE_CSV_TRANSPOSED', '', 'WRITE_CSV_TRANSPOSED')
    exit_if_deployed: int = _f('op.exit_if_deployed', '', 'exit if deployed')
    debug: float = _f('op.DEBUG', '', 'DIAGNOSTICS')
    display_window: float = _f('op.DISPLAY_WINDOW', '', 'DISPLAY_WINDOW')
    csv_report: float = _f('op.CSV_REPORT', '', 'CSV_REPORT')
    save_td: bool = _f('op.SAVE_TD', '', 'SAVE_TD')
    save_figures: float = _f('op.SAVE_FIGURES', '', 'SAVE_FIGURES')
    save_figure_to_csv: bool = _f('op.SAVE_FIGURE_to_CSV', '', 'SAVE_FIGURE_to_CSV')
    result_dir: str = _f('op.RESULT_DIR', '', 'RESULT_DIR')
    ft_coop: bool = _f('op.FT_COOP', '', 'FT_COOP')
    bread_crumbs: bool | float = _f('op.BREAD_CRUMBS', '', 'BREAD_CRUMBS')
    bread_crumbs_fields: str = _f('op.BREAD_CRUMBS_FIELDS', '', 'BREAD_CRUMBS_FIELDS')
    contribution_curves: float | int = _f('op.COM_CONTRIBUTION_CURVES', '', 'COM_CONTRIBUTION')
    time_axis: str = _f('op.TIME_AXIS', '', 'TIME_AXIS')
    plot_cm: float | int = _f('op.PLOT_CM', '', 'PLOT_CM')


@dataclass(slots=True)
class Run:
    """What a run sets as it goes: none of this comes from a sheet."""

    base: object = _f('param.base', '', "a run: the first file's display name")
    s2p: object = _f(None, '', 'a run: 1 when a file is a .s2p')
    package_case_i: object = _f('param.package_testcase_i', '', 'a run: which package case, 1-based')
    lengths_tx_mm: object = _f('param.Pkg_len_TX', 'mm', "a run: the package case's row")
    lengths_next_mm: object = _f('param.Pkg_len_NEXT', 'mm', "a run: the package case's row")
    lengths_fext_mm: object = _f('param.Pkg_len_FEXT', 'mm', "a run: the package case's row")
    lengths_rx_mm: object = _f('param.Pkg_len_RX', 'mm', "a run: the package case's row")
    z_c_ohm: object = _f('param.Pkg_Zc', 'ohm', "a run: the package's impedances")
    tx_ffe_preset: object = _f('param.Pkg_TXFFE_preset', '', "a run: the package case's preset")
    ac_cm_rms_v: object = _f('param.AC_CM_RMS_TX', 'V', "a run: the package case's AC_CM_RMS")
    snr_tx_db: object = _f('param.SNR_TX', 'dB', "a run: the package case's SNR_TX")
    rl_port: object = _f('param.RL_sel', '', 'a run: the port a TDR reads')
    n_files: object = _f('param.number_of_s4p_files', '', 'a run: the paths that enter the PDF')
    sigma_ns_v: object = _f('param.sigma_ns', 'V', 'a run: the calibration noise of this pass')
    bmax: object = _f('param.use_bmax', '', 'a run: the DFE limits the search settled on')
    bmin: object = _f('param.use_bmin', '', 'a run: the same')
    ffe_gain: object = _f('param.current_ffegain', '', 'a run: the Rx FFE gain the search settled on')
    delta_y_v: object = _f('param.delta_y', 'V', 'a run: the PDF bin')
    cursor_index: object = _f('param.cursor_index', '', "a run: the Tx FFE's cursor column")
    n_dfe_passed: object = _f('param.ndfe_passed', '', 'a run: N_b before floating banks')
    compute_margin: object = _f('op.COMPUTE_COM', '', 'a run: off during the search')
    rx_ffe_with_mmse: object = _f('op.RxFFE_with_MMSE', '', 'a run: the Rx FFE is solved by MMSE')
    annex: object = _f('op.annex', '', "a run: the annex of the run's procedures")
    fom_xtalk_model: object = _f('op.fom_xtalk_model', '', "a run: the annex's method")
    dfe_bank_placement: object = _f('op.dfe_bank_placement', '', "a run: the annex's method")
    mmse_tap_limits: object = _f('op.mmse_tap_limits', '', 'a run option')
    _quirks: object = _f('op.com_quirks', '', 'a run option: the verification switches')
    workers: object = _f('op.workers', '', 'a run option')
    workers_auto: object = _f('op.workers_auto', '', 'a run option')
    adc_chain: object = _f('op.adc_chain', '', "a run option: the ADC's range, from a profile")
    text_switches: object = _f('op.annex_178a', '', "a run option: the switches toward Annex 178A's text, set when one is on")

@dataclass(slots=True)
class Parameters:
    """Everything a statistical run reads, by what it describes. See the module notes.

    Attributes
    ----------
    signal : Signal
        The line code and the clock.
    tx : Tx
        The transmitter: its FFE range, its swing and its edge.
    file : ChannelFile
        How the channel files are read and over what band they count.
    package : Package
        The packages and the dies, with their package cases.
    board : Board
        The board traces between a package and the channel.
    ctle : CtleTable
        The CTLE's tables and the limits on them.
    ffe : RxFfe
        The receiver's FFE.
    dfe : Dfe
        The DFE and its floating banks.
    rx : Rx
        The receiver around its equalizers: filters, sampling and the ADC.
    noise : Noise
        The noise and the jitter a sheet states.
    response : ResponseSteps
        How a transfer function becomes a time response.
    search : Search
        The reference search and what stops it.
    calibration : Calibration
        A receiver's calibration.
    report : Report
        What a run reports: figures of merit, limits, TDR and ERL.
    display : Display
        Entries of a sheet that set output, a display or an old model, and change no number here.
    run : Run
        What a run sets as it goes: none of this comes from a sheet.
    """

    signal: Signal = field(default_factory=Signal)
    tx: Tx = field(default_factory=Tx)
    file: ChannelFile = field(default_factory=ChannelFile)
    package: Package = field(default_factory=Package)
    board: Board = field(default_factory=Board)
    ctle: CtleTable = field(default_factory=CtleTable)
    ffe: RxFfe = field(default_factory=RxFfe)
    dfe: Dfe = field(default_factory=Dfe)
    rx: Rx = field(default_factory=Rx)
    noise: Noise = field(default_factory=Noise)
    response: ResponseSteps = field(default_factory=ResponseSteps)
    search: Search = field(default_factory=Search)
    calibration: Calibration = field(default_factory=Calibration)
    report: Report = field(default_factory=Report)
    display: Display = field(default_factory=Display)
    run: Run = field(default_factory=Run)

    def copy(self) -> "Parameters":
        """Working copies of every group. Values stay shared, so a field set on the copy leaves this one as it was."""
        other = Parameters(**{f.name: copy.copy(getattr(self, f.name)) for f in fields(self)})
        other.tx.ffe_steps = dict(self.tx.ffe_steps)
        return other

    def with_response(self, **changes) -> "Parameters":
        """These parameters with other response steps. Every other group stays the same object, so what is set on it is set here too.

        Parameters
        ----------
        **changes
            Fields of :class:`ResponseSteps`.

        Returns
        -------
        Parameters
        """
        other = copy.copy(self)
        other.response = copy.copy(self.response)
        for name, value in changes.items():
            setattr(other.response, name, value)
        return other


class ParameterField(NamedTuple):
    """One field of :class:`Parameters`, as :func:`parameter_fields` lists it."""

    path: str                 #: ``"group.field"``
    unit: str                 #: empty for a number with no unit, a switch or a name
    source: str               #: where the value comes from
    record: str | None        #: its name in a command line's overrides, None for what has none


def reference_options(par) -> dict:
    """What a sheet says of its reference search, as the search's keywords. An ``EXE_MODE`` other than 1 or 2 stops nothing.

    Parameters
    ----------
    par : Parameters

    Returns
    -------
    dict
        ``local_radius``, ``adaptive``, ``min_radius``, ``sampler_order`` and ``early_stop``.

    Examples
    --------
    >>> par = Parameters()
    >>> par.search.exe_mode, par.search.local, par.search.non_zero_local, par.search.ts_mode = 3, 0, 0, "middle"
    >>> reference_options(par)["early_stop"]
    0
    """
    s = par.search
    return dict(local_radius=s.local, adaptive=s.non_zero_local == 1, min_radius=np.zeros(0) if s.min_radius is None else s.min_radius,
                sampler_order=s.ts_mode, early_stop=int(s.exe_mode) if int(s.exe_mode) in (1, 2) else 0)


def parameter_fields() -> tuple[ParameterField, ...]:
    """Every field of :class:`Parameters`, group by group.

    Examples
    --------
    >>> next(f for f in parameter_fields() if f.path == "package.c_die_f").source
    'C_d, given in nF'
    """
    return tuple(ParameterField(f"{g.name}.{f.name}", f.metadata["unit"], f.metadata["source"], f.metadata["record"])
                 for g in fields(Parameters) for f in fields(g.default_factory))


_BY_RECORD = {f.record: f.path for f in parameter_fields() if f.record}
_FFE_STEP = "param.tx_ffe_{}_values"
_S2P = "param.FLAG"


def record_field(record: str) -> str | None:
    """The field of :class:`Parameters` that a name of a command line's overrides stands for, None if there is none.

    Parameters
    ----------
    record : str
        ``"param.<name>"`` or ``"op.<name>"``.
    """
    return _BY_RECORD.get(record)


def _step(record: str) -> str | None:
    """The key of a Tx FFE tap's values in ``ffe_steps``, from its name in an override."""
    head, tail = "param.tx_ffe_", "_values"
    return record[len(head):-len(tail)] if record.startswith(head) and record.endswith(tail) else None


def get_field(par: Parameters, path: str):
    """The value of a field by its name, ``"group.field"``; ``"tx.ffe_steps.cm1"`` is one tap, None when the sheet has none.

    Examples
    --------
    >>> p = Parameters()
    >>> p.signal.n_levels = 4
    >>> set_field(p, "tx.ffe_steps.cm1", 0.5)
    >>> get_field(p, "signal.n_levels"), get_field(p, "tx.ffe_steps.cm1"), get_field(p, "tx.ffe_steps.cp1")
    (4, 0.5, None)
    """
    group, name, *key = path.split(".")
    value = getattr(getattr(par, group), name)
    return value.get(key[0]) if key else value


def set_field(par: Parameters, path: str, value) -> None:
    """Set a field by its name, as :func:`get_field` reads it."""
    group, name, *key = path.split(".")
    if key:
        getattr(getattr(par, group), name)[key[0]] = value
    else:
        setattr(getattr(par, group), name, value)


def get_record(par: Parameters, record: str):
    """The value an override's name stands for, None when there is none."""
    step = _step(record)
    if step is not None:
        return par.tx.ffe_steps.get(step)
    if record == _S2P:
        return None if par.run.s2p is None else {"S2P": par.run.s2p}
    path = _BY_RECORD.get(record)
    if path is None:
        return None
    group, name = path.split(".")
    return getattr(getattr(par, group), name)


def set_record(par: Parameters, record: str, value) -> None:
    """Set what an override's name stands for. The name must be one :func:`get_record` finds a value for."""
    step = _step(record)
    if step is not None:
        par.tx.ffe_steps[step] = value
        return
    if record == _S2P:
        par.run.s2p = value["S2P"]
        return
    group, name = _BY_RECORD[record].split(".")
    setattr(getattr(par, group), name, value)


def to_records(par: Parameters) -> tuple[dict, dict]:
    """The values by the names of a command line's overrides: ``(param, op)``, leaving out what is None.

    This is how results kept from before these groups are compared with a run, field by field.

    Returns
    -------
    param, op : dict
    """
    out: dict[str, dict] = {"param": {}, "op": {}}
    for f in parameter_fields():
        if f.record:
            value = get_record(par, f.record)
            if value is not None:
                kind, name = f.record.split(".")
                out[kind][name] = value
    for step, value in (par.tx.ffe_steps or {}).items():
        out["param"][f"tx_ffe_{step}_values"] = value
    if par.run.s2p is not None:
        out["param"]["FLAG"] = {"S2P": par.run.s2p}
    return out["param"], out["op"]
