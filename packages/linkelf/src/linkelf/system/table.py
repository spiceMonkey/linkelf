"""The mapping table: where each parameter of a profile goes.

A profile keeps the names it was given, which for a standard are the names of a COM config sheet, and a block has knobs.
A :class:`Binding` joins the two for one parameter: the profile's name, the field of the statistical engine's
:class:`~linkelf.core.parameters.Parameters` that holds the same value, the place on a link it goes, and its role. :data:`SHEET_BINDINGS` holds the signal path:
transmitter, channel, CTLE, VGA, ADC, sampler, network sections and noise, and a row for every other name a sheet's reader looks up:
the receiver's equalizers, the search, the figure of merit, analysis and display. Those have no place on a link, so
:func:`~linkelf.system.config.configure` reports them in :attr:`~linkelf.system.config.ConfigRecord.unused`, and they reach the
statistical engine as the sheet gave them (:func:`~linkelf.system.lower.lower`).

A target is ``"block.field"``. The block is a part of a link, not a name in one, since a link built by hand may call its
blocks anything: ``tx`` is the through path's transmitter, ``tx_fext`` and ``tx_next`` are the aggressors' by kind, and
``ctle``, ``vga``, ``adc`` and ``sampler`` are those blocks on the through path. ``section`` is a network section, which a
run builds from the link, so nothing on the link holds its rules, unless a :class:`~linkelf.blocks.channel.PackagedChannel` stands
there, which is a section already. ``channel`` is every path of a :class:`~linkelf.blocks.channel.PackagedChannel`.

What a role does at :func:`~linkelf.system.config.configure`:

================  ==================================================================================================
Role              What happens
================  ==================================================================================================
``value``         The block's field is compared with the profile's value. A difference is a conflict.
``structure``     The same, but a difference is always a conflict: a block is built with it, and nothing replaces it.
``axis``          What a search may vary, an axis of the setting space. Not a value of a block.
``solved``        A knob a named solver computes, with the range the profile allows.
``constraint``    A rule across knobs, a constraint of the setting space.
``table``         Part of a block's table of settings, which is built into the block.
``channel``       What a :class:`~linkelf.blocks.channel.PackagedChannel` is built from. The sheet derives a lot here, and a package
                  block overrides a plain entry, so the sheet's reader gives the value, not its cell, and a path is compared
                  with what the reader gives as a whole (:func:`~linkelf.system.reference.channel_differences`). A difference
                  is always a conflict.
``noise``         Declared noise. It reaches a run as declarations, not as a value of a block.
``solver``        An input of a named solver, and ``engine`` an option of an engine's procedure: not a block's.
================  ==================================================================================================

The remaining roles of :data:`Role` (``optimizer``, ``objective``, ``analysis``, ``display``) are for the rest of a sheet, which
configure leaves alone.

Every field of :class:`~linkelf.core.parameters.Parameters` that a sheet fills is named by a row, or by :data:`READER_FIELDS`, what the
reader works out itself. So a row is read: what lowers a link copies only what the rows name, and a row that named the wrong field
would leave the right one empty.

Examples
--------
>>> sorted({b.role for b in SHEET_BINDINGS})
['analysis', 'axis', 'channel', 'constraint', 'display', 'engine', 'noise', 'objective', 'optimizer', 'solved', 'solver', 'structure', 'table', 'value']
>>> b = next(b for b in SHEET_BINDINGS if b.parameter == "N_qb")
>>> b.target, b.role, b.to_block(0.0), b.to_block(6.0)
('adc.n_bits', 'value', None, 6.0)
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Literal, NamedTuple

import numpy as np

from linkelf.blocks.linear import AcCoupling
from linkelf.profiles.standard import _numbers

__all__ = ["Role", "Binding", "BindingTable", "SHEET_BINDINGS", "READER_FIELDS", "LowerContext"]

#: what a parameter is to a run
Role = Literal["value", "table", "channel", "axis", "solved", "constraint", "structure", "noise", "solver", "optimizer", "objective",
               "engine", "analysis", "display"]


@dataclass(frozen=True)
class Binding:
    """Where one parameter of a profile goes.

    Parameters
    ----------
    parameter : str
        The profile's name, which for a standard is the COM config sheet's. Compared without regard to case, as a sheet's
        names are.
    engine_field : str
        The field of :class:`~linkelf.core.parameters.Parameters` that holds the same value, ``"group.field"``. Empty for a name
        that has none.
    target : str
        Where it goes on a link, ``"block.field"`` (see the module notes). Empty for what is not on a link.
    role : Role
    to_block : callable, optional
        The profile's value to the block's. None: the value as it is.
    to_field : callable, optional
        Back, from what the link says to the field's value, ``to_field(value, held, context)``: ``held`` is the value the sheet gave
        the field and ``context`` a :class:`LowerContext`. None: the field stays as the sheet gave it, which is a row with no place
        on a link, and a ``channel`` row, whose values a path is checked against as a whole.
    source : str
        The clause or decision behind the binding.
    also : tuple of str
        Other fields the same entry fills.
    """

    parameter: str
    engine_field: str = ""
    target: str = ""
    role: Role = "value"
    to_block: Callable | None = None
    to_field: Callable | None = None
    source: str = ""
    also: tuple[str, ...] = ()


#: A table of bindings, one per parameter.
BindingTable = tuple[Binding, ...]


class LowerContext(NamedTuple):
    """What a row's ``to_field`` may need beyond the value: the row of the sheet's package table, and the CTLE's type."""

    row: int = 0
    ctle_kind: str = ""


def _bits(value) -> float | None:
    """A sheet's 0 bits is no quantization, which a block says with None."""
    return None if float(value) == 0 else float(value)


def _listed(value) -> np.ndarray | None:
    """The values a sheet lists, or None when it lists none."""
    a = _numbers(value)
    return None if a is None or a.size == 0 else np.atleast_1d(a).astype(float).ravel()


def _offsets(value) -> np.ndarray | None:
    """A sampling range as its whole offsets: one number counts from 0."""
    a = _listed(value)
    if a is None:
        return None
    lo, hi = (0.0, a[0]) if a.size == 1 else a[:2]
    return np.arange(lo, hi + 0.5)


def _rule(value):
    """A constraint's numbers as the sheet lays them out, or None when it holds none."""
    a = _numbers(value)
    return None if a is None or a.size == 0 else a


_T93A1 = "802.3 Table 93A-1"
_T93A3 = "802.3 Table 93A-3"
_FLOW = "802.3 93A.1.4"


def _as_held(value, held, context=None):
    """A value of a block, or an axis's list, in the type and shape the reader gave the field.

    Examples
    --------
    >>> _as_held(np.array([2.0]), 1.0), _as_held([1.0, 2.0], np.array([[0.0, 0.0]])).tolist()
    (2.0, [[1.0, 2.0]])
    """
    v = np.asarray(value)
    if isinstance(held, np.ndarray):
        v = v.astype(held.dtype)
        if v.size == held.size:
            return v.reshape(held.shape)
        return v.reshape(1, -1) if held.ndim == 2 and held.shape[0] == 1 else v.reshape(-1)
    if v.size == 1 and isinstance(held, (bool, int, float, np.generic)):
        return type(held)(v.ravel()[0].item())
    return v


def _at_row(value, held, context):
    """One package case's value, on its row of a per-case field."""
    out = np.array(held, dtype=float, copy=True)
    out[context.row] = value
    return out


def _bits_back(value, held, context):
    """A block's no quantization, as a sheet says it."""
    return _as_held(0.0 if value is None else value, held)


def _no_pole_back(value, held, context):
    """A block's infinite pole, as the huge number a sheet says it with."""
    return _as_held(np.where(np.isinf(np.asarray(value, dtype=float)), np.asarray(held, dtype=float), value), held)


def _offsets_back(value, held, context):
    """A sampling axis as its range: one number counts from 0."""
    v = np.asarray(value, dtype=float)
    return _as_held(v[-1:] if np.size(held) == 1 else np.array([v[0], v[-1]]), held)


def _shelf_of(kind):
    """``to_field`` of a shelf stage's table, which another type of CTLE leaves as the sheet gave it."""
    return lambda value, held, context: _as_held(value, held) if context.ctle_kind == kind else held


def _ac_stated(value):
    """What a profile says of AC coupling: off, or the capacitor and the load. A yes alone does not say where the corner is.

    Examples
    --------
    >>> _ac_stated(False), _ac_stated({"c_f": 1e-7, "z_d_ohm": 90.0}).z_d_ohm, _ac_stated(1e-7).c_f
    (False, 90.0, 1e-07)
    >>> _ac_stated(True)
    Traceback (most recent call last):
    ValueError: ac_coupled needs the capacitor and the load, not only yes or no
    """
    if value is True:
        raise ValueError("ac_coupled needs the capacitor and the load, not only yes or no")
    if value is False or isinstance(value, AcCoupling):
        return value
    if isinstance(value, dict):
        return AcCoupling(**value)
    return AcCoupling(*np.atleast_1d(np.asarray(value, dtype=float)).tolist())


def _channel(*rows) -> BindingTable:
    """Rows of the role ``channel``: (parameter, engine field, target), with their source last."""
    return tuple(Binding(parameter, engine_field, target, "channel", source=source) for parameter, engine_field, target, source in rows)


def _rest(role, *rows) -> BindingTable:
    """Rows with no place on a link: (parameter, engine field), and any other fields the entry fills."""
    return tuple(Binding(row[0], row[1], "", role, also=row[2] if len(row) > 2 else ()) for row in rows)


#: The signal path of a COM config sheet: transmitter, channel, CTLE, VGA, ADC, sampler, network sections and noise.
_SIGNAL_PATH: BindingTable = (
    # the Tx FFE: many parameters, one knob, with the cursor what the others leave
    Binding("c(-5)", "tx.ffe_steps.cm5", "tx.ffe_taps", "axis", _listed, _as_held, source=_T93A1),
    Binding("c(-4)", "tx.ffe_steps.cm4", "tx.ffe_taps", "axis", _listed, _as_held, source=_T93A1),
    Binding("c(-3)", "tx.ffe_steps.cm3", "tx.ffe_taps", "axis", _listed, _as_held, source=_T93A1),
    Binding("c(-2)", "tx.ffe_steps.cm2", "tx.ffe_taps", "axis", _listed, _as_held, source=_T93A1),
    Binding("c(-1)", "tx.ffe_steps.cm1", "tx.ffe_taps", "axis", _listed, _as_held, source=_T93A1),
    Binding("c(1)", "tx.ffe_steps.cp1", "tx.ffe_taps", "axis", _listed, _as_held, source=_T93A1),
    Binding("c(2)", "tx.ffe_steps.cp2", "tx.ffe_taps", "axis", _listed, _as_held, source=_T93A1),
    Binding("c(3)", "tx.ffe_steps.cp3", "tx.ffe_taps", "axis", _listed, _as_held, source=_T93A1),
    Binding("c(4)", "tx.ffe_steps.cp4", "tx.ffe_taps", "axis", _listed, _as_held, source=_T93A1),
    Binding("c(0)", "tx.c0_min", "tx.ffe_taps", "constraint", _rule, _as_held, source=_T93A1),
    # levels and amplitudes
    Binding("A_v", "tx.a_v", "tx.amplitude_v", "value", float, _at_row, source=_T93A1),
    Binding("A_fe", "tx.a_fe", "tx_fext.amplitude_v", "value", float, _at_row, source=_T93A1),
    Binding("A_ne", "tx.a_ne", "tx_next.amplitude_v", "value", float, _at_row, source=_T93A1),
    Binding("L", "signal.n_levels", "tx.n_levels", "structure", int, _as_held, source=_T93A1),
    # the factor 93A.1.6 c) puts on A_s, every eye alike and for any number of levels, not a block's levels
    Binding("R_LM", "signal.rlm", "", "engine", source=_T93A1),
    # the CTLE
    Binding("g_DC", "ctle.g_dc_db", "ctle.main.dc_gain_db", "axis", _listed, _as_held, source=_T93A1),
    Binding("f_z", "ctle.f_z_hz", "ctle.main.f_zero_hz", "table", None, _as_held, source=_T93A1),
    Binding("f_p1", "ctle.f_p1_hz", "ctle.main.f_pole1_hz", "table", None, _as_held, source=_T93A1),
    Binding("f_p2", "ctle.f_p2_hz", "ctle.main.f_pole2_hz", "table", None, _no_pole_back, source=_T93A1),
    Binding("g_DC_HP", "ctle.g_dc2_db", "ctle.shelf.dc_gain_db", "axis", _listed, _as_held, source="Annex 120D"),
    Binding("f_HP_PZ", "ctle.f_hp_hz", "ctle.shelf.f_zero_hz", "table", None, _shelf_of("CL120d"), source="Annex 120D"),
    Binding("f_HP_Z", "ctle.f_hp_z_hz", "ctle.shelf.f_zero_hz", "table", None, _shelf_of("CL120e"), source="Annex 120E"),
    Binding("f_HP_P", "ctle.f_hp_p_hz", "ctle.shelf.f_pole1_hz", "table", None, _shelf_of("CL120e"), source="Annex 120E"),
    Binding("G_Qual", "ctle.g_qual", "ctle.main.dc_gain_db", "constraint", _rule, _as_held),
    Binding("G2_Qual", "ctle.g2_qual", "ctle.shelf.dc_gain_db", "constraint", _rule, _as_held),
    Binding("GDC_MIN", "ctle.gdc_min", "ctle.main.dc_gain_db", "constraint", _rule, _as_held),
    # the ADC and the VGA, one chain
    Binding("N_qb", "rx.n_qb", "adc.n_bits", "value", _bits, _bits_back, source="802.3dj Table 178A-9"),
    Binding("adc_full_scale_v", "", "adc.full_scale_v", "value", float, source="LinkElf's choice"),
    Binding("adc_clip_backoff_db", "", "adc.clip_backoff_db", "value", float, source="LinkElf's choice"),
    Binding("vga_gain_db", "", "vga.gain_db", "solved", source="LinkElf's choice"),
    Binding("vga_gain_min_db", "", "vga.gain_min_db", "value", float, source="LinkElf's choice"),
    Binding("vga_gain_max_db", "", "vga.gain_max_db", "value", float, source="LinkElf's choice"),
    Binding("vga_gain_step_db", "", "vga.gain_step_db", "value", float, source="LinkElf's choice"),
    Binding("P_qc", "rx.p_qc", "", "solver"),
    Binding("Clip Method", "rx.clip_method", "", "solver"),
    Binding("adc_clipping", "", "", "engine", source="LinkElf's choice"),
    # the sampler
    Binding("sample_adjustment", "rx.sample_adjust", "sampler.phase_samples", "axis", _offsets, _offsets_back),
    Binding("ts_anchor", "rx.ts_anchor", "", "solver"),
    Binding("CDR", "rx.cdr", "", "solver"),
    Binding("M", "signal.samples_per_ui", "tx.timebase.samples_per_ui", "structure", int, _as_held, source=_T93A1),
    # noise, as declarations
    Binding("eta_0", "noise.eta_0_v2_per_ghz", "", "noise", source=_T93A1),
    Binding("SNR_TX", "tx.snr_tx_db", "", "noise", source=_T93A1),
    Binding("S_tn_w_AM", "tx.snr_tx_on_signal", "", "noise"),
    Binding("sigma_RJ", "noise.sigma_rj_ui", "", "noise", source=_T93A1),
    Binding("A_DD", "noise.a_dd_ui", "", "noise", source=_T93A1),
    Binding("AC_CM_RMS", "noise.ac_cm_rms_v", "", "noise", also=("noise.awgn_mv",)),
    Binding("ACCM_MAX_Freq", "noise.ac_cm_max_hz", "", "noise"),
    # network sections
    Binding("section_truncation_threshold", "", "section.truncation_threshold", "value", float, source="LinkElf's choice"),
    Binding("section_truncation_length_ui", "", "section.truncation_length_ui", "value", source="LinkElf's choice"),
    Binding("Impulse response truncation threshold", "response.truncation_threshold", "section.truncation_threshold", "value", float,
            source="LinkElf's choice"),
    # AC coupling inside measured data: stated, since it cannot be detected
    Binding("ac_coupled", "", "network.ac_coupled", "value", _ac_stated, source="LinkElf's choice"),
    # the channel: the file, its boards and packages, the die terminations, and what is on the path's H(f)
    *_channel(("Port Order", "file.port_order", "channel.file.port_order", ""),
              ("flim", "file.f_lim_hz", "channel.file.f_max_hz", ""),
              ("Txpskew", "file.tx_p_skew_ps", "channel.file.port_delay_s", ""), ("Txnskew", "file.tx_n_skew_ps", "channel.file.port_delay_s", ""),
              ("Rxpskew", "file.rx_p_skew_ps", "channel.file.port_delay_s", ""), ("Rxnskew", "file.rx_n_skew_ps", "channel.file.port_delay_s", ""),
              ("kappa1", "file.kappa1", "channel.boarded.kappa1", _FLOW), ("kappa2", "file.kappa2", "channel.boarded.kappa2", _FLOW),
              ("Include PCB", "board.include", "channel.boarded.blocks", _FLOW),
              ("C_0", "board.c_near_f", "channel.tx_board.c_near_f", "Annex 120D"), ("C_1", "board.c_far_f", "channel.tx_board.c_far_f", "Annex 120D"),
              ("board_tl_gamma0_a1_a2", "board.gamma_coeffs", "channel.tx_board.gamma_coeffs_per_mm", _T93A3),
              ("board_tl_tau", "board.tau_ns_per_mm", "channel.tx_board.tau_ns_per_mm", _T93A3),
              ("board_Z_c", "board.z_c_ohm", "channel.tx_board.z_c_ohm", _T93A3),
              ("z_bp (TX)", "board.length_tx_mm", "channel.tx_board.length_mm", ""), ("z_bp (NEXT)", "board.length_next_mm", "channel.rx_board.length_mm", ""),
              ("z_bp (FEXT)", "board.length_fext_mm", "channel.tx_board.length_mm", ""), ("z_bp (RX)", "board.length_rx_mm", "channel.rx_board.length_mm", ""),
              ("R_0", "file.z0_ohm", "channel.source.z0_ohm", _T93A1), ("R_d", "package.r_die_ohm", "channel.source.r_ohm", _T93A1),
              ("C_d", "package.c_die_f", "channel.tx_package.c_pad_f", _T93A1), ("L_s", "package.l_comp_h", "channel.tx_package.l_comp_h", _T93A1),
              ("C_b", "package.c_bump_f", "channel.tx_package.c_bump_f", _T93A1), ("C_p", "package.c_ball_f", "channel.tx_package.c_ball_f", _T93A1),
              ("C_v", "package.c_via_f", "channel.tx_package.c_ball_f", "Annex 178A"),
              ("z_p (TX)", "package.lengths_tx_mm", "channel.package_lengths_mm", _T93A1), ("z_p (NEXT)", "package.lengths_next_mm", "channel.package_lengths_mm", _T93A1),
              ("z_p (FEXT)", "package.lengths_fext_mm", "channel.package_lengths_mm", _T93A1), ("z_p (RX)", "package.lengths_rx_mm", "channel.package_lengths_mm", _T93A1),
              ("z_p select", "package.case_select", "channel.package_case", ""),
              ("package_Z_c", "package.z_c_ohm", "channel.tx_package.z_pkg_ohm", _T93A3),
              ("package_tl_gamma0_a1_a2", "package.gamma_coeffs", "channel.tx_package.gamma_coeffs_per_mm", _T93A3),
              ("package_tl_tau", "package.tau_ns_per_mm", "channel.tx_package.tau_ns_per_mm", _T93A3),
              ("PKG_NAME", "package.names", "channel.tx_package", ""), ("INC_PACKAGE", "package.include", "channel.tx_package", ""),
              ("IDEAL_TX_TERM", "package.ideal_tx", "channel.source", ""), ("IDEAL_RX_TERM", "package.ideal_rx", "channel.load", ""),
              ("T_r", "tx.t_r_ns", "channel.source.edge.t_r_ns", "802.3 Eq. (93A-46)"),
              ("T_r_filter_type", "tx.t_r_filter_type", "channel.source.edge", ""), ("T_r_meas_point", "tx.t_r_meas_point", "channel.source.edge", ""),
              ("INCLUDE_TX_RX_FILTER", "rx.include_filter", "channel.rx_filter", ""),
              ("f_b", "signal.f_baud_hz", "channel.f_baud_hz", _T93A1), ("f_r", "rx.f_r", "channel.rx_filter.butterworth_hz", _T93A1),
              ("Butterworth", "rx.butterworth", "channel.rx_filter.butterworth_hz", "802.3 Eq. (93A-20)"),
              ("Bessel_Thomson", "rx.bessel_thomson", "channel.rx_filter.bessel_hz", ""), ("BTorder", "rx.bt_order", "channel.rx_filter.bessel_order", ""),
              ("Raised_Cosine", "rx.raised_cosine", "channel.rx_filter.rc_start_hz", ""), ("RC_Start", "rx.rc_start_hz", "channel.rx_filter.rc_start_hz", ""),
              ("RC_end", "rx.rc_end_hz", "channel.rx_filter.rc_end_hz", ""), ("PKG_Tx_FFE_preset", "package.tx_ffe_preset", "channel.tx_ffe_presets", ""),
              ("S-parameter magnitude extrapolation policy", "response.interp_mag", "channel.rules", "LinkElf's choice"),
              ("S-parameter phase extrapolation policy", "response.interp_phase", "channel.rules", "LinkElf's choice"),
              ("ZERO_PAD", "response.zero_pad", "channel.rules.zero_pad_span_hz", ""),
              ("zero_pad_tukey_window_in_fb", "response.zero_pad_window_fb", "channel.rules.zero_pad_span_hz", ""),
              ("Enforce Causality", "response.enforce_causality", "channel.rules.enforce_causality", ""),
              ("Enforce Causality REL_TOL", "response.ec_rel_tol", "channel.rules.rel_tol", ""),
              ("Enforce Causality DIFF_TOL", "response.ec_diff_tol", "channel.rules.diff_tol", ""),
              ("Enforce Causality pulse start tolerance", "response.ec_pulse_tol", "channel.rules.pulse_tol", "")),
)

#: One row for each other name a sheet's reader looks up: what a run reads of the sheet that no block holds.
_REST: BindingTable = (
    *_rest('objective',
           ("COM Pass threshold", "report.pass_threshold_db"), ("DER_0", "signal.der_target"), ("DER_CDR", "signal.der_cdr"),
           ("ERL Pass threshold", "report.erl_pass_threshold_db"), ("P_peak", "signal.der_peak"), ("T_h", "report.t_o_mui"),
           ("T_O", "report.t_o_mui", ("report.ql",)), ("VEC Pass threshold", "report.vec_pass_threshold_db")),
    *_rest('solver',
           ("B_float_RSS_MAX", "dfe.b_float_rss_max"), ("b_max(1)", "dfe.bmax"), ("b_max(2..N_b)", "dfe.bmax"),
           ("b_min(1)", "dfe.bmin"), ("b_min(2..N_b)", "dfe.bmin"), ("bmaxg", "dfe.bmaxg"), ("crusor_gain", "ffe.cursor_gain"),
           ("ffe_backoff", "ffe.backoff"), ("ffe_main_cursor_min", "ffe.main_cursor_min"), ("FFE_OPT_METHOD", "ffe.opt_method"),
           ("ffe_post_tap1_max", "ffe.post_tap1_max"), ("ffe_post_tap_len", "ffe.post_len", ("ffe.cpx",)),
           ("ffe_pre_tap1_max", "ffe.pre_tap1_max"), ("ffe_pre_tap_len", "ffe.pre_len", ("ffe.cmx",)), ("FFE_SNR", "ffe.snr"),
           ("ffe_tap_step_size", "ffe.step_size", ("ffe.stepz",)), ("ffe_tapn_max", "ffe.tapn_max"),
           ("FloatingDFE_Development", "dfe.floating_development"), ("N_b", "dfe.n_taps"), ("N_b_step", "dfe.step"),
           ("N_bf", "dfe.n_bf"), ("N_bg", "dfe.n_bg"), ("N_bx", "dfe.n_bx"), ("N_f", "dfe.n_bmax", ("dfe.n_f",)),
           ("N_tail_start", "dfe.n_tail_start"), ("N_v", "dfe.n_v"), ("num_ui_RXFF_noise", "ffe.noise_ui"),
           ("RXFFE FLOAT CTL", "ffe.float_ctl"), ("RXFFE TAP CONSTRAINT", "ffe.tap_constraint")),
    *_rest('optimizer',
           ("DO_NOT_COMPUTE_COM", "search.do_not_compute_margin"), ("EH_max", "search.max_veo_v"), ("EH_min", "search.min_veo_v"),
           ("EH_min_test", "search.min_veo_test_mv"), ("EXE_MODE", "search.exe_mode"), ("Local Search", "search.local"),
           ("Min_VEO_Test", "search.min_veo_test_mv"), ("NO_COM", "search.do_not_compute_margin"),
           ("Non-zero Local Search Method", "search.non_zero_local"), ("Optimize_loop_speed_up", "search.speed_up"),
           ("Overwrite Minimum Radius", "search.min_radius"), ("TS_SRCH_MODE", "search.ts_mode")),
    *_rest('noise',
           ("add_rx_noise", "noise.add_rx_noise"), ("Do_Colored_Noise", "noise.colored"), ("Do_White_Noise", "noise.white"),
           ("Do_XT_Noise", "noise.crosstalk"), ("f_hp", "noise.f_hp_hz"),
           ("LIMIT_JITTER_CONTRIB_TO_DFE_SPAN", "noise.limit_jitter_to_dfe_span"), ("Noise_Crest_Factor", "noise.crest_factor"),
           ("Q", "noise.q"), ("Q_budget_adj", "noise.q_budget_adj"), ("SNR_TXwC0", "tx.snr_with_c0"),
           ("USE_ETA0_PSD", "noise.use_eta0_psd")),
    *_rest('engine',
           ("BBN Q factor", "calibration.bbn_q"), ("CTLE_type", "ctle.kind"), ("Dynamic TXFFE", "tx.dynamic_ffe"),
           ("Force BBN Q factor", "calibration.force_bbn_q"), ("Force PDF bin size", "noise.force_bin"),
           ("FORCE_TR", "tx.force_t_r"), ("fraction_of_F_range_start_extrap_from", "response.extrap_from"),
           ("INCLUDE_CTLE", "ctle.include"), ("MLSD", "rx.mlsd"), ("MLSE", "rx.mlse"), ("PDF bin size", "noise.bin_v"),
           ("preset_txffe", "tx.presets"), ("PSDRXCAL", "calibration.psd"), ("RIT_REF_PTR", "calibration.rit_ref"),
           ("RX_CALIBRATION", "calibration.rx"), ("Sigma BBN step", "calibration.sigma_step_v")),
    *_rest('analysis',
           ("A_ft", "tx.a_ft"), ("A_nt", "tx.a_nt"), ("ACBW", "report.acbw"), ("AUTO_TFX", "report.auto_tfx"),
           ("beta_x", "report.beta_x"), ("CM_MASK_REPORT", "report.cm_mask"), ("COMPUTE_RILN", "report.compute_riln"),
           ("COMPUTE_TDILN", "report.compute_tdiln"), ("D_p", "report.d_p"), ("Delta_f", "file.delta_f_hz"),
           ("delta_IL", "report.delta_il"), ("Display frequency domain", "file.get_fd"), ("ERL", "report.erl"),
           ("ERL_FOM", "report.rl_norm_test"), ("ERL_ONLY", "report.erl_only"),
           ("Error propagation COM margin", "report.error_propagation_margin"), ("EW", "report.ew"), ("f_1", "file.f_1_hz"),
           ("f_2", "file.f_2_hz"), ("f_2_ILD", "file.f_2_ild_hz"), ("f_f", "file.f_f"), ("f_min", "file.f_min_hz"),
           ("f_n", "file.f_n"), ("f_v", "file.f_v"), ("fixture delay time", "report.tfx_ns"), ("flip", "report.flip"),
           ("Grr", "report.grr"), ("Grr_limit", "report.grr_limit"), ("Gx", "report.gx"),
           ("Histogram_Window_Weight", "report.histogram_window"), ("imb_C_fctr", "package.imbalance_c"),
           ("imb_Z_fctr", "package.imbalance_z"), ("inc_reflect_board", "board.inc_reflect"),
           ("Max burst length calculated", "report.nburst"), ("N", "report.tdr_n"), ("N_p", "report.n_p"),
           ("N_tc", "report.trunc"), ("PHY", "report.phy"), ("PMD_type", "report.pmd_type"), ("QL", "report.ql"),
           ("Qr", "report.qr"), ("Report_Modal_ERL", "report.modal_erl"), ("rho_x", "report.rho_x"), ("RUNTAG", "file.runtag"),
           ("samples_for_C2M", "report.samples_for_c2m"), ("SHOW_BRD", "report.show_board"), ("sigma_r", "report.sigma_r"),
           ("skew_ps", "report.skew_ps"), ("SNDR_REF", "report.sndr_ref"), ("T_dev", "report.t_dev"), ("T_k", "report.t_k_s"),
           ("TDECQ", "report.tdecq"), ("TDMODE", "file.td_input"), ("TDR", "report.tdr"),
           ("TDR_Butterworth", "report.tdr_butterworth"), ("TDR_duration", "report.tdr_duration"),
           ("TDR_f_BT_3db", "rx.bt_cutoff"), ("TDR_W_TXPKG", "report.tdr_with_tx_package"), ("TR_TDR", "report.tr_tdr_ns"),
           ("trunc", "report.trunc"), ("Tukey_Window", "report.tukey_window"),
           ("Use simple error propagation model", "report.simple_ep_model"), ("WC_PORTZ", "package.worst_case_port_z"),
           ("Z_t", "file.z_t_ohm")),
    *_rest('display',
           ("BREAD_CRUMBS", "display.bread_crumbs"), ("BREAD_CRUMBS_FIELDS", "display.bread_crumbs_fields"),
           ("COM_CONTRIBUTION", "display.contribution_curves"), ("CSV_REPORT", "display.csv_report"),
           ("DIAGNOSTICS", "display.debug"), ("DISPLAY_WINDOW", "display.display_window"),
           ("exit if deployed", "display.exit_if_deployed"), ("FT_COOP", "display.ft_coop"), ("PLOT_CM", "display.plot_cm"),
           ("RESULT_DIR", "display.result_dir"), ("SAVE_CONFIG2MAT", "display.save_config_to_mat"),
           ("SAVE_FIGURE_to_CSV", "display.save_figure_to_csv"), ("SAVE_FIGURES", "display.save_figures"),
           ("SAVE_KEYWORD_FILE", "display.save_keyword_file"), ("SAVE_TD", "display.save_td"),
           ("TIME_AXIS", "display.time_axis"), ("TIMESTAMP", "display.timestamp"),
           ("WRITE_CSV_TRANSPOSED", "display.write_csv_transposed")),
)

#: A row for every name a sheet's reader looks up: the signal path, then the rest of a sheet.
SHEET_BINDINGS: BindingTable = (*_SIGNAL_PATH, *_REST)

#: Fields the reader fills that no one name stands for: it works them out from others, or takes them from the command line.
READER_FIELDS = ("package.blocks", "package.padded_tx_mm", "package.padded_next_mm", "package.padded_fext_mm", "package.padded_rx_mm",
                 "package.n_segments", "ffe.use", "ffe.floating", "dfe.floating", "report.ptdr", "display.c", "display.alen", "display.az",
                 "display.testing", "display.config_to_mat_only")
