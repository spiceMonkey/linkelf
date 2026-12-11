linkelf.core.parameters
=======================

.. automodule:: linkelf.core.parameters
   :no-members:

.. currentmodule:: linkelf.core.parameters

.. autosummary::
   :toctree: generated

   Signal
   Tx
   ChannelFile
   Package
   Board
   CtleTable
   RxFfe
   Dfe
   Rx
   Noise
   ResponseSteps
   Search
   Calibration
   Report
   Display
   Run
   Parameters
   ParameterField
   parameter_fields
   record_field
   get_record
   set_record
   to_records
   get_field
   set_field
   vec
   fvec
   truth

Fields
------

``par.signal``
~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 10 60

   * - Field
     - Unit
     - Where it comes from
   * - ``f_baud_hz``
     - Hz
     - f_b, given in GHz
   * - ``ui_s``
     - s
     - derived: 1 / f_b
   * - ``samples_per_ui``
     - samples
     - M
   * - ``sample_dt_s``
     - s
     - derived: UI / M
   * - ``n_levels``
     -  
     - L
   * - ``rlm``
     -  
     - R_LM
   * - ``sigma_x``
     -  
     - derived from L: the RMS symbol value at a unit peak
   * - ``der_target``
     -  
     - DER_0
   * - ``der_cdr``
     -  
     - DER_CDR
   * - ``der_peak``
     -  
     - P_peak

``par.tx``
~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 10 60

   * - Field
     - Unit
     - Where it comes from
   * - ``ffe_steps``
     -  
     - c(-1), c(1) and on: the values of each tap, by "cm<k>" and "cp<k>"
   * - ``c0_min``
     -  
     - c(0)
   * - ``dynamic_ffe``
     -  
     - Dynamic TXFFE
   * - ``presets``
     -  
     - preset_txffe
   * - ``a_v``
     - V
     - A_v, or the package blocks
   * - ``a_fe``
     - V
     - A_fe, or the package blocks
   * - ``a_ne``
     - V
     - A_ne, or the package blocks
   * - ``a_ft``
     - V
     - A_ft
   * - ``a_nt``
     - V
     - A_nt
   * - ``snr_tx_db``
     - dB
     - SNR_TX
   * - ``snr_tx_on_signal``
     -  
     - S_tn_w_AM
   * - ``snr_with_c0``
     -  
     - SNR_TXwC0
   * - ``t_r_ns``
     - ns
     - T_r
   * - ``t_r_meas_point``
     -  
     - T_r_meas_point
   * - ``t_r_filter_type``
     -  
     - T_r_filter_type
   * - ``force_t_r``
     -  
     - FORCE_TR

``par.file``
~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 10 60

   * - Field
     - Unit
     - Where it comes from
   * - ``z0_ohm``
     - ohm
     - R_0
   * - ``z_t_ohm``
     - ohm
     - Z_t
   * - ``f_lim_hz``
     - Hz
     - flim
   * - ``f_1_hz``
     - Hz
     - f_1
   * - ``f_2_hz``
     - Hz
     - f_2
   * - ``f_2_ild_hz``
     - Hz
     - f_2_ILD
   * - ``f_min_hz``
     - Hz
     - f_min
   * - ``delta_f_hz``
     - Hz
     - Delta_f
   * - ``port_order``
     -  
     - Port Order, 1-based; a run fills it from the first file when the sheet does not
   * - ``kappa1``
     -  
     - kappa1
   * - ``kappa2``
     -  
     - kappa2
   * - ``tx_p_skew_ps``
     - ps
     - Txpskew
   * - ``tx_n_skew_ps``
     - ps
     - Txnskew
   * - ``rx_p_skew_ps``
     - ps
     - Rxpskew
   * - ``rx_n_skew_ps``
     - ps
     - Rxnskew
   * - ``n_fext``
     -  
     - the command line
   * - ``n_next``
     -  
     - the command line
   * - ``n_files``
     -  
     - the command line
   * - ``f_v``
     -  
     - f_v
   * - ``f_f``
     -  
     - f_f
   * - ``f_n``
     -  
     - f_n
   * - ``runtag``
     -  
     - RUNTAG
   * - ``td_input``
     -  
     - TDMODE, or the command line
   * - ``get_fd``
     -  
     - Display frequency domain, or the command line

``par.package``
~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 10 60

   * - Field
     - Unit
     - Where it comes from
   * - ``blocks``
     -  
     - .START blocks: the reader's values of each, by its name
   * - ``names``
     -  
     - PKG_NAME: the block of the Tx side and of the Rx side
   * - ``r_die_ohm``
     - ohm
     - R_d, or the package blocks
   * - ``c_die_f``
     - F
     - C_d, given in nF
   * - ``l_comp_h``
     - H
     - L_s, given in nH
   * - ``c_bump_f``
     - F
     - C_b, given in nF
   * - ``c_ball_f``
     - F
     - C_p, given in nF, or the package blocks
   * - ``c_via_f``
     - F
     - C_v, given in nF
   * - ``z_c_ohm``
     - ohm
     - package_Z_c: a Tx row and an Rx row, or the package blocks
   * - ``gamma_coeffs``
     -  
     - package_tl_gamma0_a1_a2, or the package blocks
   * - ``tau_ns_per_mm``
     - ns/mm
     - package_tl_tau, or the package blocks
   * - ``lengths_tx_mm``
     - mm
     - z_p (TX): one row per package case
   * - ``lengths_next_mm``
     - mm
     - z_p (NEXT)
   * - ``lengths_fext_mm``
     - mm
     - z_p (FEXT)
   * - ``lengths_rx_mm``
     - mm
     - z_p (RX)
   * - ``padded_tx_mm``
     - mm
     - derived: a two-segment z_p (TX), padded to four
   * - ``padded_next_mm``
     - mm
     - derived: the same, z_p (NEXT)
   * - ``padded_fext_mm``
     - mm
     - derived: the same, z_p (FEXT)
   * - ``padded_rx_mm``
     - mm
     - derived: the same, z_p (RX)
   * - ``n_segments``
     -  
     - derived: the columns of z_p (TX)
   * - ``case_select``
     -  
     - z_p select: the rows a run takes, 1-based
   * - ``tx_ffe_preset``
     -  
     - PKG_Tx_FFE_preset
   * - ``tx_die_row``
     -  
     - derived: which entry of R_d is the Tx die, 1-based
   * - ``rx_die_row``
     -  
     - derived: the same for the Rx die
   * - ``include``
     -  
     - INC_PACKAGE
   * - ``ideal_tx``
     -  
     - IDEAL_TX_TERM
   * - ``ideal_rx``
     -  
     - IDEAL_RX_TERM
   * - ``worst_case_port_z``
     -  
     - WC_PORTZ
   * - ``imbalance_z``
     -  
     - imb_Z_fctr
   * - ``imbalance_c``
     -  
     - imb_C_fctr

``par.board``
~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 10 60

   * - Field
     - Unit
     - Where it comes from
   * - ``include``
     -  
     - Include PCB: 0 none, 1 both sides, 2 the Rx side
   * - ``c_near_f``
     - F
     - C_0, given in nF
   * - ``c_far_f``
     - F
     - C_1, given in nF
   * - ``gamma_coeffs``
     -  
     - board_tl_gamma0_a1_a2
   * - ``tau_ns_per_mm``
     - ns/mm
     - board_tl_tau
   * - ``z_c_ohm``
     - ohm
     - board_Z_c
   * - ``length_tx_mm``
     - mm
     - z_bp (TX)
   * - ``length_next_mm``
     - mm
     - z_bp (NEXT)
   * - ``length_fext_mm``
     - mm
     - z_bp (FEXT)
   * - ``length_rx_mm``
     - mm
     - z_bp (RX)
   * - ``inc_reflect``
     -  
     - inc_reflect_board

``par.ctle``
~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 10 60

   * - Field
     - Unit
     - Where it comes from
   * - ``include``
     -  
     - INCLUDE_CTLE
   * - ``kind``
     -  
     - CTLE_type, or from which entries the sheet has
   * - ``g_dc_db``
     - dB
     - g_DC
   * - ``f_z_hz``
     - Hz
     - f_z, given in GHz; scaled by the gain for the CL120e form
   * - ``f_p1_hz``
     - Hz
     - f_p1, given in GHz
   * - ``f_p2_hz``
     - Hz
     - f_p2, given in GHz
   * - ``g_dc2_db``
     - dB
     - g_DC_HP
   * - ``f_hp_hz``
     - Hz
     - f_HP_PZ, given in GHz
   * - ``f_hp_z_hz``
     - Hz
     - f_HP_Z, given in GHz
   * - ``f_hp_p_hz``
     - Hz
     - f_HP_P, given in GHz
   * - ``g_qual``
     - dB
     - G_Qual
   * - ``g2_qual``
     - dB
     - G2_Qual
   * - ``gdc_min``
     - dB
     - GDC_MIN

``par.ffe``
~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 10 60

   * - Field
     - Unit
     - Where it comes from
   * - ``use``
     -  
     - derived: a precursor or a postcursor tap asked for
   * - ``pre_len``
     -  
     - ffe_pre_tap_len
   * - ``post_len``
     -  
     - ffe_post_tap_len
   * - ``cmx``
     -  
     - ffe_pre_tap_len
   * - ``cpx``
     -  
     - ffe_post_tap_len
   * - ``step_size``
     -  
     - ffe_tap_step_size
   * - ``stepz``
     -  
     - ffe_tap_step_size
   * - ``main_cursor_min``
     -  
     - ffe_main_cursor_min
   * - ``pre_tap1_max``
     -  
     - ffe_pre_tap1_max
   * - ``post_tap1_max``
     -  
     - ffe_post_tap1_max
   * - ``tapn_max``
     -  
     - ffe_tapn_max
   * - ``backoff``
     -  
     - ffe_backoff
   * - ``noise_ui``
     - UI
     - num_ui_RXFF_noise
   * - ``floating``
     -  
     - derived: N_bg above 0 with an Rx FFE
   * - ``cursor_gain``
     -  
     - crusor_gain, as a sheet spells it
   * - ``opt_method``
     -  
     - FFE_OPT_METHOD
   * - ``float_ctl``
     -  
     - RXFFE FLOAT CTL
   * - ``tap_constraint``
     -  
     - RXFFE TAP CONSTRAINT
   * - ``snr``
     -  
     - FFE_SNR

``par.dfe``
~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 10 60

   * - Field
     - Unit
     - Where it comes from
   * - ``n_taps``
     -  
     - N_b; a search takes N_f with floating banks
   * - ``n_v``
     -  
     - N_v
   * - ``n_bx``
     -  
     - N_bx
   * - ``n_bg``
     -  
     - N_bg
   * - ``n_bf``
     -  
     - N_bf
   * - ``n_bmax``
     -  
     - N_f, or N_b with no banks
   * - ``n_f``
     -  
     - N_f
   * - ``bmaxg``
     -  
     - bmaxg
   * - ``b_float_rss_max``
     -  
     - B_float_RSS_MAX
   * - ``n_tail_start``
     -  
     - N_tail_start
   * - ``step``
     -  
     - N_b_step
   * - ``bmax``
     -  
     - b_max(1), b_max(2..N_b)
   * - ``bmin``
     -  
     - b_min(1), b_min(2..N_b)
   * - ``floating``
     -  
     - derived: N_bg above 0 with no Rx FFE
   * - ``floating_development``
     -  
     - FloatingDFE_Development

``par.rx``
~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 10 60

   * - Field
     - Unit
     - Where it comes from
   * - ``f_r``
     -  
     - f_r
   * - ``bt_cutoff``
     -  
     - derived from f_r; a fraction of the baud rate
   * - ``bw_cutoff``
     -  
     - derived: f_r; a fraction of the baud rate
   * - ``bt_order``
     -  
     - BTorder
   * - ``rc_start_hz``
     - Hz
     - RC_Start
   * - ``rc_end_hz``
     - Hz
     - RC_end
   * - ``butterworth``
     -  
     - Butterworth
   * - ``bessel_thomson``
     -  
     - Bessel_Thomson
   * - ``raised_cosine``
     -  
     - Raised_Cosine
   * - ``include_filter``
     -  
     - INCLUDE_TX_RX_FILTER
   * - ``sample_adjust``
     - samples
     - sample_adjustment; a search takes one number as a range from 0
   * - ``ts_anchor``
     -  
     - ts_anchor
   * - ``cdr``
     -  
     - CDR
   * - ``n_qb``
     - bit
     - N_qb
   * - ``p_qc``
     -  
     - P_qc
   * - ``clip_method``
     -  
     - Clip Method
   * - ``mlse``
     -  
     - MLSE
   * - ``mlsd``
     -  
     - MLSD

``par.noise``
~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 10 60

   * - Field
     - Unit
     - Where it comes from
   * - ``eta_0_v2_per_ghz``
     - V^2/GHz
     - eta_0
   * - ``sigma_rj_ui``
     - UI
     - sigma_RJ
   * - ``a_dd_ui``
     - UI
     - A_DD
   * - ``ac_cm_rms_v``
     - V
     - AC_CM_RMS
   * - ``ac_cm_max_hz``
     - Hz
     - ACCM_MAX_Freq
   * - ``awgn_mv``
     - mV
     - AC_CM_RMS
   * - ``crest_factor``
     -  
     - Noise_Crest_Factor
   * - ``icn_band_limit_hz``
     - Hz
     - the band of the integrated crosstalk noise: its sum ends at the first frequency above it; None, the symbol rate f_b
   * - ``f_hp_hz``
     - Hz
     - f_hp
   * - ``q``
     -  
     - Q
   * - ``q_budget_adj``
     -  
     - Q_budget_adj
   * - ``add_rx_noise``
     - dB
     - add_rx_noise, or the COM pass threshold
   * - ``use_eta0_psd``
     -  
     - USE_ETA0_PSD
   * - ``colored``
     -  
     - Do_Colored_Noise
   * - ``white``
     -  
     - Do_White_Noise
   * - ``crosstalk``
     -  
     - Do_XT_Noise
   * - ``limit_jitter_to_dfe_span``
     -  
     - LIMIT_JITTER_CONTRIB_TO_DFE_SPAN
   * - ``bin_v``
     - V
     - PDF bin size
   * - ``force_bin``
     -  
     - Force PDF bin size

``par.response``
~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 10 60

   * - Field
     - Unit
     - Where it comes from
   * - ``truncation_threshold``
     -  
     - Impulse response truncation threshold
   * - ``interp_mag``
     -  
     - S-parameter magnitude extrapolation policy
   * - ``interp_phase``
     -  
     - S-parameter phase extrapolation policy
   * - ``zero_pad``
     -  
     - ZERO_PAD
   * - ``zero_pad_window_fb``
     -  
     - zero_pad_tukey_window_in_fb
   * - ``extrap_from``
     -  
     - fraction_of_F_range_start_extrap_from
   * - ``enforce_causality``
     -  
     - Enforce Causality
   * - ``ec_rel_tol``
     -  
     - Enforce Causality REL_TOL
   * - ``ec_diff_tol``
     -  
     - Enforce Causality DIFF_TOL
   * - ``ec_pulse_tol``
     -  
     - Enforce Causality pulse start tolerance

``par.search``
~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 10 60

   * - Field
     - Unit
     - Where it comes from
   * - ``exe_mode``
     -  
     - EXE_MODE
   * - ``ts_mode``
     -  
     - TS_SRCH_MODE
   * - ``local``
     -  
     - Local Search
   * - ``non_zero_local``
     -  
     - Non-zero Local Search Method
   * - ``min_radius``
     -  
     - Overwrite Minimum Radius
   * - ``speed_up``
     -  
     - Optimize_loop_speed_up
   * - ``min_veo_v``
     - V
     - EH_min
   * - ``max_veo_v``
     - V
     - EH_max
   * - ``min_veo_test_mv``
     - mV
     - Min_VEO_Test or EH_min_test
   * - ``do_not_compute_margin``
     -  
     - NO_COM or DO_NOT_COMPUTE_COM

``par.calibration``
~~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 10 60

   * - Field
     - Unit
     - Where it comes from
   * - ``rx``
     -  
     - RX_CALIBRATION
   * - ``psd``
     -  
     - PSDRXCAL
   * - ``rit_ref``
     -  
     - RIT_REF_PTR
   * - ``sigma_step_v``
     - V
     - Sigma BBN step; a run halves it as it searches
   * - ``bbn_q``
     -  
     - BBN Q factor
   * - ``force_bbn_q``
     -  
     - Force BBN Q factor

``par.report``
~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 10 60

   * - Field
     - Unit
     - Where it comes from
   * - ``pass_threshold_db``
     - dB
     - COM Pass threshold
   * - ``erl_pass_threshold_db``
     - dB
     - ERL Pass threshold
   * - ``vec_pass_threshold_db``
     - dB
     - VEC Pass threshold
   * - ``d_p``
     -  
     - D_p
   * - ``n_p``
     -  
     - N_p
   * - ``trunc``
     -  
     - N_tc or trunc
   * - ``t_o_mui``
     - mUI
     - T_O or T_h; 0 unless the interface is C2M
   * - ``samples_for_c2m``
     -  
     - samples_for_C2M
   * - ``sigma_r``
     -  
     - sigma_r
   * - ``qr``
     -  
     - Qr, or sigma_r
   * - ``ql``
     -  
     - QL, or T_O / Qr / 1000
   * - ``skew_ps``
     - ps
     - skew_ps
   * - ``tfx_ns``
     - ns
     - fixture delay time; a run may fill it from the first file
   * - ``tr_tdr_ns``
     - ns
     - TR_TDR
   * - ``beta_x``
     -  
     - beta_x
   * - ``rho_x``
     -  
     - rho_x
   * - ``grr``
     -  
     - Grr, or 2 when Gx is 1
   * - ``grr_limit``
     -  
     - Grr_limit
   * - ``gx``
     -  
     - Gx
   * - ``tukey_window``
     -  
     - the Tukey window entry of a sheet
   * - ``delta_il``
     -  
     - delta_IL
   * - ``t_dev``
     -  
     - T_dev
   * - ``flip``
     -  
     - flip
   * - ``erl``
     -  
     - ERL
   * - ``erl_only``
     -  
     - ERL_ONLY
   * - ``ptdr``
     -  
     - derived: 1 with ERL
   * - ``tdr``
     -  
     - TDR, or 1 with WC_PORTZ
   * - ``tdr_duration``
     -  
     - TDR_duration
   * - ``tdr_n``
     - UI
     - N
   * - ``t_k_s``
     - s
     - T_k, given in ns
   * - ``tdr_with_tx_package``
     -  
     - TDR_W_TXPKG
   * - ``tdr_butterworth``
     -  
     - TDR_Butterworth
   * - ``auto_tfx``
     -  
     - AUTO_TFX
   * - ``show_board``
     -  
     - SHOW_BRD
   * - ``rl_norm_test``
     -  
     - ERL_FOM
   * - ``modal_erl``
     -  
     - Report_Modal_ERL
   * - ``cm_mask``
     -  
     - CM_MASK_REPORT
   * - ``compute_riln``
     -  
     - COMPUTE_RILN
   * - ``compute_tdiln``
     -  
     - COMPUTE_TDILN, or COMPUTE_RILN
   * - ``acbw``
     -  
     - ACBW
   * - ``sndr_ref``
     -  
     - SNDR_REF
   * - ``simple_ep_model``
     -  
     - Use simple error propagation model
   * - ``nburst``
     -  
     - Max burst length calculated
   * - ``error_propagation_margin``
     -  
     - Error propagation COM margin
   * - ``ew``
     -  
     - EW; on for C2M
   * - ``phy``
     -  
     - PHY, or PMD_type
   * - ``pmd_type``
     -  
     - PMD_type
   * - ``tdecq``
     -  
     - TDECQ
   * - ``histogram_window``
     -  
     - Histogram_Window_Weight

``par.display``
~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 10 60

   * - Field
     - Unit
     - Where it comes from
   * - ``c``
     - F
     - a constant of the sheet's reader
   * - ``alen``
     - mm
     - a constant of the sheet's reader
   * - ``az``
     - ohm
     - a constant of the sheet's reader
   * - ``testing``
     -  
     - the command line
   * - ``config_to_mat_only``
     -  
     - the command line
   * - ``save_config_to_mat``
     -  
     - SAVE_CONFIG2MAT
   * - ``save_keyword_file``
     -  
     - SAVE_KEYWORD_FILE
   * - ``timestamp``
     -  
     - TIMESTAMP
   * - ``write_csv_transposed``
     -  
     - WRITE_CSV_TRANSPOSED
   * - ``exit_if_deployed``
     -  
     - exit if deployed
   * - ``debug``
     -  
     - DIAGNOSTICS
   * - ``display_window``
     -  
     - DISPLAY_WINDOW
   * - ``csv_report``
     -  
     - CSV_REPORT
   * - ``save_td``
     -  
     - SAVE_TD
   * - ``save_figures``
     -  
     - SAVE_FIGURES
   * - ``save_figure_to_csv``
     -  
     - SAVE_FIGURE_to_CSV
   * - ``result_dir``
     -  
     - RESULT_DIR
   * - ``ft_coop``
     -  
     - FT_COOP
   * - ``bread_crumbs``
     -  
     - BREAD_CRUMBS
   * - ``bread_crumbs_fields``
     -  
     - BREAD_CRUMBS_FIELDS
   * - ``contribution_curves``
     -  
     - COM_CONTRIBUTION
   * - ``time_axis``
     -  
     - TIME_AXIS
   * - ``plot_cm``
     -  
     - PLOT_CM

``par.run``
~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 10 60

   * - Field
     - Unit
     - Where it comes from
   * - ``base``
     -  
     - a run: the first file's display name
   * - ``s2p``
     -  
     - a run: 1 when a file is a .s2p
   * - ``package_case_i``
     -  
     - a run: which package case, 1-based
   * - ``lengths_tx_mm``
     - mm
     - a run: the package case's row
   * - ``lengths_next_mm``
     - mm
     - a run: the package case's row
   * - ``lengths_fext_mm``
     - mm
     - a run: the package case's row
   * - ``lengths_rx_mm``
     - mm
     - a run: the package case's row
   * - ``z_c_ohm``
     - ohm
     - a run: the package's impedances
   * - ``tx_ffe_preset``
     -  
     - a run: the package case's preset
   * - ``ac_cm_rms_v``
     - V
     - a run: the package case's AC_CM_RMS
   * - ``snr_tx_db``
     - dB
     - a run: the package case's SNR_TX
   * - ``rl_port``
     -  
     - a run: the port a TDR reads
   * - ``n_files``
     -  
     - a run: the paths that enter the PDF
   * - ``sigma_ns_v``
     - V
     - a run: the calibration noise of this pass
   * - ``bmax``
     -  
     - a run: the DFE limits the search settled on
   * - ``bmin``
     -  
     - a run: the same
   * - ``ffe_gain``
     -  
     - a run: the Rx FFE gain the search settled on
   * - ``delta_y_v``
     - V
     - a run: the PDF bin
   * - ``cursor_index``
     -  
     - a run: the Tx FFE's cursor column
   * - ``n_dfe_passed``
     -  
     - a run: N_b before floating banks
   * - ``compute_margin``
     -  
     - a run: off during the search
   * - ``rx_ffe_with_mmse``
     -  
     - a run: the Rx FFE is solved by MMSE
   * - ``annex``
     -  
     - a run: the annex of the run's procedures
   * - ``fom_xtalk_model``
     -  
     - a run: the annex's method
   * - ``dfe_bank_placement``
     -  
     - a run: the annex's method
   * - ``mmse_tap_limits``
     -  
     - a run option
   * - ``workers``
     -  
     - a run option
   * - ``workers_auto``
     -  
     - a run option
   * - ``adc_chain``
     -  
     - a run option: the ADC's range, from a profile
   * - ``text_switches``
     -  
     - a run option: the switches toward Annex 178A's text, set when one is on

Methods
-------

.. autosummary::
   :toctree: generated

   Parameters.copy
   Parameters.with_response
