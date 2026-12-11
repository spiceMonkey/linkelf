"""Channel set preparation for the statistical engine: read, package, TDR/ERL, frequency and time domain.

For each package case the engine turns the channel files into the records the search needs:

1. :func:`channel_set` names and classifies the files (THRU, FEXT, NEXT, noise);
2. :func:`load_channels` reads the S-parameters once (:mod:`linkelf.io.com_channels`), adds the
   boards and, per package case, the Tx/Rx packages with their dies (:mod:`linkelf.core.signal.analog.channel`);
   in time-domain mode it reads the pulse responses and fills in their spectra;
3. :func:`tdr_erl` runs the TDR and effective return loss (:mod:`linkelf.core.analysis.tdr`) on the THRU;
4. :func:`frequency_domain_figures` computes ICN, ILD, fitted loss and the other frequency-domain
   figures and sets every channel's amplitude;
5. :func:`to_time_domain` converts every channel to impulse, pulse and step responses and computes
   the common-mode figures.

A channel is a :class:`~linkelf.engines.statistical.records.Rec` with named fields (``faxis``,
``sdd21``, ``uneq_pulse_response``, ...), because the engine reports them under those names.
"""

from __future__ import annotations

import numpy as np

from linkelf.core.signal.analog import channel as C
from linkelf.core.analysis import channel_fom as FOM
from linkelf.core.signal.analog import filters as AF
from linkelf.core.operators import filters as F
from linkelf.core.analysis import loss_fits as L
from linkelf.core.operators import distributions as P
from linkelf.core.operators import transforms as R
from linkelf.core.analysis import tdr as T
from linkelf.core.signal.analog.sparams import S2p, lin_interp, through_s2p
from linkelf.engines.statistical import chain
from linkelf.engines.statistical._records import empty, fvec, is_empty, quirks, truth, vec
from linkelf.engines.statistical.records import Rec
from linkelf.io import com_channels as IO

__all__ = ["channel_set", "load_channels", "transmitter_closing", "calibration_noise_path", "calibration_noise_path_form",
           "CALIBRATION_NOISE_PATH_FORMS", "tdr_erl_report", "frequency_domain_figures",
           "to_time_domain"]


def _db(x):
    with np.errstate(divide="ignore"):
        return 20 * np.log10(np.abs(x))


def _pad_fields(chans):
    """Every channel record carries the same fields (``[]`` where unset)."""
    names = list(dict.fromkeys(k for ch in chans for k in ch))
    for ch in chans:
        for k in names:
            ch.setdefault(k, empty())
    return chans


# ------------------------------------------------------------------ files

def channel_set(setup, par=None) -> list[Rec]:
    """The run's channel records (name, role, file) and ``par.run.base`` / ``par.run.s2p``.

    Each record has ``filename``, ``path`` (opened), ``ext``, ``base`` (display name), ``type`` and
    ``ftr`` (the transmitter's reference frequency for ICN, ``fb * f_v`` or per role in TD mode).
    """
    par = setup.par if par is None else par
    td = truth(par.file.td_input)
    entries = IO.channel_file_set(setup.files, setup.n_fext, setup.n_next, par.file.runtag,
                                  noise=truth(par.calibration.psd) and not td)
    f_v, f_f, f_n = par.file.f_v, par.file.f_f, par.file.f_n
    ftr = {"THRU": f_v, "FEXT": f_f if td else f_v, "NEXT": f_n if td else f_v, "NOISE": f_v}
    chans = [Rec(e, path=setup.path(e["filename"]), ftr=par.signal.f_baud_hz * ftr[e["type"]]) for e in entries]
    par.run.base = chans[0].base
    par.run.s2p = 1 if (not td and any(c.ext.lower() == ".s2p" for c in chans)) else 0
    return chans


# ------------------------------------------------------------------ packages and boards

def _rows(x):
    a = np.asarray(x, dtype=float)
    return a.reshape(1, -1) if a.ndim <= 1 else a


def package_s2p(side, f_hz, par, channel_type, mode="dd", include_die=True):
    """The Tx or Rx package (with die pad, bump and ball) of one package case, as an S2p."""
    gamma, tau = par.package.gamma_coeffs, par.package.tau_ns_per_mm
    if par.package.names is not None and np.size(par.package.names) > 0:  # per-side package: its own loss and delay
        pkg = par.package.blocks[par.package.names[0 if side.lower() == "tx" else 1]]
        gamma, tau = pkg["pkg_gamma0_a1_a2"], pkg["pkg_tau"]
    die = 1.0 if include_die else 0.0
    c_die, l_comp = _rows(par.package.c_die_f) * die, _rows(par.package.l_comp_h) * die
    c_bump = fvec(par.package.c_bump_f) * die
    n_seg = np.shape(np.atleast_2d(par.package.lengths_next_mm))[1]
    k = 0 if side == "TX" else 1
    if np.asarray(par.package.c_die_f).ndim <= 1:  # one die value per side
        c_pad, l_c = np.array([fvec(par.package.c_die_f)[k] * die]), np.array([fvec(par.package.l_comp_h)[k] * die])
    else:  # a chain of die values per side, ahead of the package segments
        c_pad, l_c = c_die[k], l_comp[k]
    extra = np.zeros(c_pad.size - 1)
    if n_seg == 4:
        c_pad, l_c = np.r_[c_pad, 0, 0, 0], np.r_[l_c, 0, 0, 0]
        c_bump = np.r_[extra, c_bump[k], 0, 0, 0]
        c_ball = np.r_[extra, 0, 0, fvec(par.package.c_via_f)[k], fvec(par.package.c_ball_f)[k]]
        z_pkg = np.r_[extra, _rows(par.package.z_c_ohm)[k]]
    elif n_seg == 1:
        c_bump = np.r_[extra, c_bump[k]]
        c_ball = np.r_[extra, fvec(par.package.c_ball_f)[k]]
        z_pkg = np.r_[extra, fvec(par.package.z_c_ohm)[k]]
    else:
        raise ValueError("package syntax error: 1 or 4 package segments")
    if side == "TX":
        length = {"THRU": par.run.lengths_tx_mm, "NEXT": par.run.lengths_next_mm, "FEXT": par.run.lengths_fext_mm,
                  "NOISE": par.run.lengths_tx_mm}[channel_type.upper()]
    else:
        length = par.run.lengths_rx_mm
    return C.package_chain_s2p(fvec(f_hz), np.r_[extra, fvec(length)], c_pad, c_ball, z_pkg, par.file.z0_ohm, gamma, tau,
                               l_c, c_bump, common_mode=mode.lower() in ("dc", "cd"))


def _ht_passes(par) -> float:
    """Exponent factor of the transmitter filter H_t: 2, Eq. (93A-46).
    A verification switch (``chan-ht-one-pass``): it gives 1."""
    return 1.0 if quirks(par).ht_one_pass else 2.0


def _noise_paths(par, channel_number):
    """Whether a channel is a receiver calibration's noise path (``RX_CALIBRATION``, the second channel) or the injected noise's
    (``PSDRXCAL``, the last): (calibration, injected)."""
    return (par.calibration.rx == 1 and channel_number == 2,
            truth(par.calibration.psd) and channel_number == par.file.n_files)


def transmitter_closing(par, f_hz, channel_number, *, injected_noise_edge=False, injected_noise_termination=False,
                        edge_with_flags_only=False):
    """What closes a channel at its transmitter's end: the reflection Gamma_1 of Equation (93A-17) and the transmitter filter H_t.

    - A receiver calibration's noise path (``RX_CALIBRATION``, the second channel; IEEE Std 802.3-2022 93A.2, Equation (93A-47))
      and the injected noise's path (``PSDRXCAL``, the last channel; P802.3dj D3.3 178A.1.7.5, Equations (178A-25) to (178A-27),
      a draft) start at a noise generator, not at a transmitter: Gamma_1 = 0 (Equation (178A-3) with Gamma_1 set to 0) and no H_t.
    - Any other channel: Gamma_1 of the transmitter's die termination R_d, or 0 with ``IDEAL_TX_TERM`` (an instrument-grade
      transmitter, 93A.2) or a board on the receiver's side only (``include_pcb`` 2); H_t whenever the parameters give T_r
      (``T_r`` above 0): IEEE Std 802.3-2022 93A.1.4, Equation (93A-19), puts H_t of Equation (93A-46) in every signal path,
      with T_r 0 unless the invoking clause defines it. With ``T_r_filter_type`` 0 it is
      Equation (93A-46) (its exponent factor :func:`_ht_passes`), and with ``T_r_filter_type`` 1 the same Gaussian with a 3 T_r
      delay.

    Parameters
    ----------
    par : Parameters
    f_hz : array_like
        Frequencies in Hz.
    channel_number : int
        1-based, in the run's channel order.
    injected_noise_edge : bool, default False
        Verification switch (``noise-psdrxcal-tx-edge``). True closes the injected noise's path with the
        transmitter's H_t, as any channel.
    injected_noise_termination : bool, default False
        Verification switch (``noise-psdrxcal-tx-termination``). True closes the injected noise's path with the
        transmitter's Gamma_1, as any channel.
    edge_with_flags_only : bool, default False
        Verification switch (``chan-ht-sheet-flags-only``). True gives a signal path H_t only with
        ``IDEAL_TX_TERM`` or ``T_r_filter_type`` 1, whatever T_r is.

    Returns
    -------
    gamma_tx : float
    h_t : float or numpy.ndarray
        1.0 for no filter.

    Raises
    ------
    NotImplementedError
        The Bessel-Thomson transmitter edge (``T_r_meas_point`` 1).

    Examples
    --------
    >>> from linkelf.core.parameters import Parameters
    >>> par = Parameters()
    >>> par.calibration.rx, par.calibration.psd, par.file.n_files = 0, 1, 2.0
    >>> par.package.r_die_ohm, par.package.tx_die_row, par.file.z0_ohm = [55.0], 1, 50.0
    >>> par.package.ideal_tx, par.board.include, par.tx.t_r_filter_type, par.tx.t_r_ns = False, 0, 1, 0.005
    >>> round(float(transmitter_closing(par, [10e9], 1)[0]), 6)            # the through: R_d = 55 ohm in 50 ohm
    0.047619
    >>> transmitter_closing(par, [10e9], 2)                                # the injected noise's path: no transmitter
    (0.0, 1.0)
    >>> g, h = transmitter_closing(par, [10e9], 2, injected_noise_edge=True, injected_noise_termination=True)
    >>> round(float(g), 6), round(float(abs(h[0])), 6)
    (0.047619, 0.982733)
    """
    calibration, injected = _noise_paths(par, channel_number)
    if calibration:
        return 0.0, 1.0
    f = np.asarray(f_hz, dtype=float)
    ideal_tx = truth(par.package.ideal_tx) or par.board.include == 2
    r_tx = fvec(par.package.r_die_ohm)[int(par.package.tx_die_row) - 1]
    gamma_tx = 0.0 if ideal_tx or (injected and not injected_noise_termination) else C.termination_reflection(r_tx, par.file.z0_ohm)
    h_t = 1.0
    flagged = truth(par.package.ideal_tx) or par.tx.t_r_filter_type == 1
    gives_t_r = par.tx.t_r_ns is not None and float(np.max(fvec(par.tx.t_r_ns))) > 0
    if (flagged or (gives_t_r and not edge_with_flags_only)) and not (injected and not injected_noise_edge):
        tr = par.tx.t_r_ns
        if par.tx.t_r_filter_type == 0:
            h_t = AF.gaussian_response(f / 1e9, tr, passes=_ht_passes(par))
        elif par.tx.t_r_meas_point == 1:
            raise NotImplementedError("Bessel transmitter edge (T_r_meas_point 1)")
        else:
            h_t = AF.gaussian_response(f / 1e9, tr, passes=2, delays_ns=3 * tr)
    return gamma_tx, h_t


def _packaged(ch, par, channel_number, mode="dd", include_die=True):
    """The channel with its packages and die terminations: (s21 seen by the receiver, packaged S2p).

    The transmitter's end is closed by :func:`transmitter_closing`; a noise path has no transmitter package (the injected noise's
    a through in its place)."""
    lmode = mode.lower()
    f = fvec(ch.faxis)
    s = S2p(*(vec(ch[f"s{lmode}{ij}_raw"]) for ij in ("11", "12", "21", "22")))
    kappa = (par.file.kappa1, par.file.kappa2) if lmode == "dd" else (1.0, 1.0)
    calibration, injected = _noise_paths(par, channel_number)
    if injected:
        tx = through_s2p(f.size)
    else:
        tx = package_s2p("TX", f, par, ch.type, "dd", include_die)
    rx = package_s2p("RX", f, par, ch.type, "cd" if lmode == "cd" else "dd", include_die)
    r_rx = fvec(par.package.r_die_ohm)[int(par.package.rx_die_row) - 1]
    z_rx = par.file.z0_ohm
    if lmode == "cd":
        r_rx, z_rx = r_rx / 2, par.file.z0_ohm / 2
    q = quirks(par)
    gamma_tx, h_t = transmitter_closing(par, f, channel_number, injected_noise_edge=q.injected_noise_tx_edge,
                                        injected_noise_termination=q.injected_noise_tx_termination,
                                        edge_with_flags_only=q.ht_with_sheet_flags_only)
    gamma_rx = 0.0 if truth(par.package.ideal_rx) else C.termination_reflection(r_rx, z_rx)
    no_tx = calibration or truth(par.package.ideal_tx)
    sch = C.packaged_channel_s2p(s, None if no_tx else tx, None if truth(par.package.ideal_rx) else rx, *kappa)
    s21 = C.voltage_transfer(sch, gamma_tx, gamma_rx, h_t) if include_die else sch.s21
    return s21, sch


#: the forms of a receiver calibration's noise path (:func:`calibration_noise_path`)
CALIBRATION_NOISE_PATH_FORMS = ("product", "cascade")


def calibration_noise_path_form(par) -> str:
    """The form of a receiver calibration's noise path a run takes by its annex (``par.run.annex``, else the one its parameters
    infer): ``"product"`` for Annex 93A (IEEE Std 802.3-2022 Equation (93A-47) as printed), ``"cascade"`` for Annex 178A
    (P802.3dj D3.3 178A.1.7.5, a draft). See :func:`calibration_noise_path`.

    Examples
    --------
    >>> from linkelf.core.parameters import Parameters
    >>> par = Parameters()
    >>> par.run.annex = "93A+ck"
    >>> calibration_noise_path_form(par)
    'product'
    >>> par.run.annex = "178A"
    >>> calibration_noise_path_form(par)
    'cascade'
    """
    from linkelf.core.methods import infer_annex

    annex = par.run.annex or infer_annex(par)
    return "cascade" if annex == "178A" else "product"


def calibration_noise_path(ch, par, *, without_rx_package=False, form=None):
    """A receiver calibration's noise path at the receiver's die, before the receiver's filters, in one of two forms.

    ``"product"``, an Annex 93A run's (IEEE Std 802.3-2022 93A.2): Equation (93A-47) as
    printed, H^(ne)(f) = s21^(nc)(f) s21^(rp)(f) H_r(f) H_ctf(f), the s21 of the noise network S^(nc) (the run's second channel
    file, TPn to the TP5 replica) times the s21 of the receiver package S^(rp) (:func:`package_s2p`, the through channel's
    package, segment lengths and die for the package case; none with ``IDEAL_RX_TERM``), with no termination and no reflection
    between them. The annex calls this transfer approximate.

    ``"cascade"``, an Annex 178A run's (P802.3dj D3.3 178A.1.7.5, a draft): the noise network cascaded with the
    receiver's model, Equation (178A-25), and closed by Equation (178A-3) with Gamma_1 = 0: the two cascaded (Equations (93A-4)
    to (93A-7)) and closed as every channel is, by Equation (93A-18) with the receiver's die termination Gamma_2 and with
    Gamma_1 = 0 and no H_t (:func:`transmitter_closing`: a noise generator, no transmitter).

    H_r and H_ctf follow once, in :func:`~linkelf.engines.statistical.noise.calibration_noise_sigma`.

    Parameters
    ----------
    ch : Rec
        The noise path's channel record, with its S-parameters read (``sdd11_raw`` ... ``sdd22_raw``, ``faxis``).
    par : Parameters
        With the package case's lengths set (``par.run.lengths_rx_mm``).
    without_rx_package : bool, default False
        Verification switch (``noise-cal-no-rx-package``). True gives the noise network's s21 as read: no
        receiver package and no termination.
    form : {"product", "cascade"} or None, default None
        None takes the run's annex's (:func:`calibration_noise_path_form`): ``"product"`` for Annex 93A, ``"cascade"`` for
        Annex 178A. ``"cascade"`` gives an Annex 93A run the closed form.

    Returns
    -------
    numpy.ndarray
        s21 per frequency of ``ch.faxis``.

    Raises
    ------
    ValueError
        A run that calibrates no receiver this way (``RX_CALIBRATION`` off): its second channel is not a noise path; or a form
        that is not one of :data:`CALIBRATION_NOISE_PATH_FORMS`.

    Notes
    -----
    The closed cascade differs from the product by the reflections between the two networks and by the termination's
    (1 + Gamma_2) / (1 - s22 Gamma_2): on the recorded calibration sheets (R_d 46.25 ohm in 50 ohm) the cascade's sigma_ne is
    0.966 times the product's for the same sigma_bn, so a calibrated sigma_bn is about 3.5 % lower with the product.
    """
    if par.calibration.rx != 1:
        raise ValueError("RX_CALIBRATION is off: the run's second channel is not a calibration noise path")
    form = calibration_noise_path_form(par) if form is None else form
    if form not in CALIBRATION_NOISE_PATH_FORMS:
        raise ValueError(f"form must be one of {CALIBRATION_NOISE_PATH_FORMS}, not {form!r}")
    if without_rx_package:
        return vec(ch.sdd21_raw)
    if form == "cascade":
        s21, _ = _packaged(ch, par, 2)
        return s21
    s21 = vec(ch.sdd21_raw)
    if truth(par.package.ideal_rx):
        return s21
    return s21 * vec(package_s2p("RX", fvec(ch.faxis), par, ch.type, "dd").s21)


def _board(f, par, length, side):
    return C.board_s2p(f, length, fvec(par.board.c_near_f)[side], fvec(par.board.c_far_f)[side], vec(par.board.z_c_ohm)[side], par.file.z0_ohm,
                       par.board.gamma_coeffs, par.board.tau_ns_per_mm)


def _add_boards(ch, par):
    b = par.board
    z_tx, z_rx = {"THRU": (b.length_tx_mm, b.length_rx_mm), "NOISE": (b.length_tx_mm, b.length_rx_mm),
                  "NEXT": (b.length_rx_mm, b.length_next_mm), "FEXT": (b.length_fext_mm, b.length_rx_mm)}[ch.type]
    f = fvec(ch.faxis)
    s = S2p(*(vec(ch[f"sdd{ij}_raw"]) for ij in ("11", "12", "21", "22")))
    rx = _board(f, par, z_rx, 1)
    if par.board.include == 1:
        return C.packaged_channel_s2p(s, _board(f, par, z_tx, 0), rx)
    if par.board.include == 2:
        return C.packaged_channel_s2p(s, None, rx)
    raise ValueError(f"unsupported OP.include_pcb {par.board.include!r}")


_PAIRS = {"11": (0, 0), "12": (0, 1), "21": (1, 0), "22": (1, 1)}


def _read_sparameters(ch, par):
    if ch.ext.lower() == ".s2p":
        c = IO.read_channel_sparameters(ch.path, par.file.z0_ohm, par.file.f_lim_hz)
        parts = {"11": (0, 0)}
    elif ch.ext.lower() == ".s4p":
        ports = par.file.port_order
        # COM applies its Tx/Rx p/n skews (ps, phase advance) to ports 2, 1, 4, 3 in this order
        delay = -1e-12 * np.array([par.file.tx_n_skew_ps, par.file.tx_p_skew_ps, par.file.rx_n_skew_ps, par.file.rx_p_skew_ps], dtype=float)
        c = IO.read_channel_sparameters(ch.path, par.file.z0_ohm, par.file.f_lim_hz,
                                        None if np.size(ports) == 0 else fvec(ports).astype(int) - 1, delay)
        if np.size(ports) == 0:
            par.file.port_order = c.port_order + 1.0
        parts = _PAIRS
    else:
        raise ValueError(f'Extension "{ch.ext}" in file "{ch.filename}" is not supported')
    ch.fmaxi, ch.faxis = float(c.f_hz.size), c.f_hz
    for mode, x in zip(("sdd", "sdc", "scc", "scd"), c.mixed):
        for ij, (a, b) in parts.items():
            ch[f"{mode}{ij}_raw"] = x[:, a, b]
            ch[f"{mode}{ij}_orig"] = x[:, a, b]
    if len(parts) > 1 and truth(par.board.include):
        b = _add_boards(ch, par)
        ch.sdd11_raw, ch.sdd12_raw, ch.sdd21_raw, ch.sdd22_raw = b
    ch.sdd11 = ch.sdd11_raw
    if len(parts) > 1:
        ch.sdd22 = ch.sdd22_raw


def _fill_td_spectra(chans, par):
    """Time-domain input: each pulse response's spectrum stands in for every S-parameter field."""
    q = quirks(par)
    for ch in chans:
        pulse, t = fvec(ch.uneq_pulse_response), fvec(ch.t)
        dt = t[1] - t[0]
        f = C.spectrum_frequencies(pulse.size, dt, n_minus_one=q.td_fd_axis)
        h_rx = (chain.butterworth(par, f, par.rx.butterworth)
                * chain.bessel_thomson(par, f, par.rx.bessel_thomson))
        il = C.response_from_pulse(pulse, dt, int(par.signal.samples_per_ui), 0.75 * par.signal.f_baud_hz, h_rx,
                                   n_minus_one=q.td_fd_axis)
        ch.faxis, ch.fmaxi = f, float(f.size)
        for name in ("sdd12_raw", "sdd21_raw", "sdd12_orig", "sdd21_orig", "sdd12", "sdd21", "sdd21p", "sdd21f"):
            ch[name] = il
        for name in ("sdd22_raw", "sdd11_raw", "sdc12_raw", "sdc21_raw", "sdc22_raw", "sdc11_raw", "sdd11_orig",
                     "sdd22_orig", "sdd11", "sdd22", "sdc12", "sdc21", "sdc11", "sdc22", "sdc21p"):
            ch[name] = np.zeros(il.size)
        for name in ("TX_RL", "TDR11", "PDTR11", "TDR22", "PDTR22"):
            ch[name] = empty()


def load_channels(chans, par, out) -> list[Rec]:
    """Read (first package case only), board and package every channel for the current package case.

    Updates ``par.file.port_order`` (when detected) and writes ``port_order``, ``fstop_GHz``,
    ``flim_GHz`` to the report ``out``.
    """
    if truth(par.file.td_input):
        for ch in chans:
            if ch.ext == ".csv" and is_empty(ch.get("uneq_pulse_response")):
                pr = IO.read_pulse_response_file(ch.path, int(par.signal.samples_per_ui))
                ch.uneq_pulse_response, ch.t, ch.uneq_imp_response = pr.pulse, pr.t_s, pr.impulse
        _fill_td_spectra(chans, par)
        return _pad_fields(chans)
    s2p = truth(par.run.s2p)
    read = []
    for i, ch in enumerate(chans, start=1):
        if is_empty(ch.get("faxis")):
            _read_sparameters(ch, par)
            read.append(ch)
        ch.sigma_ACCM_at_tp0 = 0.0
        if s2p:
            continue
        if par.calibration.rx == 1 and i == 2:  # a receiver calibration's noise path (93A.2)
            ch.sdd21p = calibration_noise_path(ch, par, without_rx_package=quirks(par).cal_noise_no_rx_package
                                               or par.package.include == 0)
            ch.sdd21 = ch.sdd21p
        elif par.package.include != 0 or (par.calibration.rx == 1 and i == 1):
            ch.sdd21p, _ = _packaged(ch, par, i)
            ch.sdd21p_nodie, _ = _packaged(ch, par, i, "dd", include_die=False)
            ch.sdd21 = ch.sdd21p
            ch.sdc21p, _ = _packaged(ch, par, i, "cd")
            ch.sdc21 = ch.sdc21p
        else:
            ch.sdd21 = ch.sdd21_raw
        ch.sdd21f = ch.sdd21_orig  # frequency-domain figures: without boards and packages
    if read:
        others = [c for c in read if c is not chans[0]]
        IO.check_frequency_axes([chans[0].faxis] + [c.faxis for c in others], par.file.delta_f_hz,
                                [chans[0].filename] + [c.filename for c in others])
    out.port_order = par.file.port_order
    out.fstop_GHz = min(par.file.f_lim_hz, fvec(chans[0].faxis)[-1]) / 1e9
    out.flim_GHz = par.file.f_lim_hz / 1e9
    return _pad_fields(chans)


# ------------------------------------------------------------------ TDR and ERL

def _s2p_of(parameters):
    p = np.asarray(parameters)
    return S2p(p[0, 0], p[0, 1], p[1, 0], p[1, 1])


def tdr_record(S, par, z_t, port_index):
    """TDR and pulse-TDR of one port at the termination ``z_t``.

    ``S`` is a record with ``Frequencies``, ``Impedance``, ``Parameters`` (2x2xN, or N for a
    one-port) and ``NumPorts``; ``par.run.rl_port`` selects the port.
    """
    duration = 5 if par.report.tdr_duration is None else par.report.tdr_duration
    q = quirks(par)
    f = fvec(S.Frequencies)
    f_step = f[2] - f[1] if q.time_base else None  # COM's time axis (quirk chan-time-base)
    out = Rec(f=f)
    port = int(par.run.rl_port)
    if truth(par.run.s2p):
        rl = T.one_port_renormalized(vec(S.Parameters), S.Impedance, 2 * z_t)
    else:
        s = _s2p_of(S.Parameters)
        rl = T.renormalized_reflection(s if port == 1 else C.reverse_s2p(s), S.Impedance, 2 * z_t)
    tr_ns, delay_s = par.report.tr_tdr_ns, 500e-12
    out.delay = delay_s
    max_time = par.report.tdr_n * par.signal.ui_s if par.report.tdr_n is not None else 2e-9
    if par.report.tdr_n is not None and par.report.tdr_n == 0 and S.NumPorts != 1:
        fir, tu = chain.raw_impulse_response(_s2p_of(S.Parameters).s21, f, par)
        max_time = min(tu[int(np.argmax(fir))] * duration + delay_s, tu[-1])
    h_t = AF.gaussian_response(f / 1e9, tr_ns, passes=2, delays_ns=(delay_s / 1e-9, 3 * tr_ns))
    h_bw = (chain.butterworth(par, f, par.report.tdr_butterworth) if par.report.tdr_butterworth is not None
            else np.ones(f.size))
    h_tw = F.tukey_response(f, par.rx.f_r * par.signal.f_baud_hz, par.signal.f_baud_hz) if par.report.tukey_window != 0 else np.ones(f.size)
    out.Rx_filter = chain.bessel_thomson(par, f, 0) * h_bw * h_tw
    out.tx_filter = h_t
    if np.mean(np.abs(rl)) < 1e-6:  # no reflection (e.g. a mode conversion of 0)
        dt, m = par.signal.sample_dt_s, int(par.signal.samples_per_ui)
        out.update(delay=0.0, tdr=np.ones(1000), t=dt * np.arange(1000), x=0.0, y=0.0, avgZport=0.0,
                   RL=np.zeros(1000), ptdr_RL=np.zeros(1000), WC_ptdr_samples_t=dt * m * np.arange(999 // m + 1),
                   ERL=np.inf, ERLRMS=-300.0)
        out.WC_ptdr_samples = np.zeros(out.WC_ptdr_samples_t.size)
        return out
    ir, _, _, _ = chain.impulse_response(rl * h_t * out.Rx_filter, f, par.signal.sample_dt_s, par)
    tfx = fvec(par.report.tfx_ns)[port_index - 1]
    m = int(par.signal.samples_per_ui)
    tr = T.tdr_traces(ir, par.signal.sample_dt_s, m, z_t, tr_ns * 1e-9, max_time + tfx, -delay_s, f_step_hz=f_step)
    out.tdr, out.t = tr.impedance_ohm, tr.t_s
    if truth(par.report.tdr) or truth(par.report.ptdr):
        out.x, out.y = tr.impedance_ohm, tr.t_s
        try:
            out.avgZport = T.average_port_impedance(tr.t_s, tr.impedance_ohm, 3 * tr_ns * 1e-9, par.report.t_k_s,
                                                    record_start_s=-delay_s if q.tdr_avg_start_offset else None,
                                                    f_step_hz=f_step)
        except (IndexError, ValueError):
            out.avgZport = 0
        out.RL = rl
    if truth(par.report.ptdr):
        if par.report.grr != 1:
            raise NotImplementedError(f"ERL weighting Grr = {par.report.grr}")
        w = T.erl_weight(tr.t_s, tfx + 3 * tr_ns * 1e-9, par.signal.ui_s, par.dfe.n_bx, par.report.rho_x, par.report.beta_x,
                         include_sample_after_window=q.erl_window_extra_sample,
                         loss_only_with_dfe_span=q.erl_loss_gate_needs_dfe_span)
        pulse = tr.reflected_pulse * w
        erl = T.effective_return_loss(pulse, m, int(par.signal.n_levels), par.noise.bin_v * 10, par.signal.der_target,
                                      "norm" if truth(par.report.rl_norm_test) else "peak",
                                      drop_small_cursors=q.drop_small_cursors)
        out.ptdr_RL = pulse
        out.WC_ptdr_samples_t = tr.t_s[erl.phase::m]
        out.WC_ptdr_samples = pulse[erl.phase::m]
        out.ERL, out.ERLRMS = erl.erl_db, erl.erl_rms_db
    return out


def _modal_masks(par, ch):
    if not truth(par.report.cm_mask):
        return None
    end = "_raw" if truth(par.report.show_board) else "_orig"
    f_ghz = fvec(ch.faxis) / 1e9
    r = Rec()
    for name, mask, s in (("Rlcc_179mm", T.rlcc_mask_db, "scc11"), ("Rlcc_178mm", T.rlcc_flat_mask_db, "scc11"),
                          ("Rlcd_179mm", T.rldc_mask_db, "scd22"), ("Rldc_179mm", T.rldc_mask_db, "sdc22")):
        r[name] = mask(f_ghz) - _db(vec(ch[s + end]))
        r[name + "_fail"] = bool(np.min(r[name]) < 0)
    return r


def _mode_record(ch, z, prefix, end, s2p):
    if s2p:
        p = vec(ch[f"{prefix}11{end}"])
    else:
        p = np.empty((2, 2, np.size(ch[f"{prefix}11{end}"])), dtype=complex)
        for ij, (a, b) in _PAIRS.items():
            p[a, b] = vec(ch[f"{prefix}{ij}{end}"])
    return Rec(Frequencies=ch.faxis, Impedance=z, Parameters=p, NumPorts=1 if s2p else 2)


def _tx_package_view(S, par):
    """The THRU seen from the Rx side with the Tx package and die: (S with that view, its s22)."""
    s = _s2p_of(S.Parameters)
    tx = package_s2p("TX", S.Frequencies, par, "THRU", "dd")
    seen = C.tx_package_view_s2p(s, tx, fvec(par.package.r_die_ohm)[0] * 2, par.file.z0_ohm * 2)
    p = np.empty((2, 2, np.size(seen.s11)), dtype=complex)
    p[0, 0], p[0, 1], p[1, 0], p[1, 1] = seen
    return Rec(S, Parameters=p), np.asarray(seen.s22)


_MODAL = ("ERL_CD", "ERL_DC", "ERL_CC", "ERLRMS_CD", "ERLRMS_DC", "ERLRMS_CC")
#: the report's mode-conversion ERL fields of both ports, in the order the report lists them when they are empty
_MODAL_REPORT = ("ERL11_CD", "ERL22_CD", "ERL11_DC", "ERL22_DC", "ERL11_CC", "ERL22_CC")


def modal_erl_port2(rec11, rec22, *, port1_values=False):
    """The modal ERL figures reported for port 2: port 2's own.

    ``port1_values``: verification switch (``tdr-modal-erlrms-port``). True reports port 1's modal
    ERLRMS_CD/DC/CC for port 2."""
    if not port1_values:
        return rec22
    out = type(rec22)(rec22)
    for key in ("ERLRMS_CD", "ERLRMS_DC", "ERLRMS_CC"):
        if key in out:
            out[key] = rec11[key]
    return out


def tdr_records(chans, par):
    """TDR, pulse TDR and ERL of the THRU's ports, first package case only."""
    ch = chans[0]
    if not (par.run.package_case_i == 1 and truth(par.report.tdr)):
        return
    par = par.with_response()  # what the records below set on the response steps stays here
    s2p = truth(par.run.s2p)
    end = "_raw" if truth(par.report.show_board) else "_orig"
    S = _mode_record(ch, par.file.z0_ohm * 2, "sdd", end, s2p)
    modes = {"CD": _mode_record(ch, par.file.z0_ohm * 2, "scd", end, s2p),
             "DC": _mode_record(ch, par.file.z0_ohm / 2, "sdc", end, s2p),
             "CC": _mode_record(ch, par.file.z0_ohm / 2, "scc", end, s2p)}
    masks = _modal_masks(par, ch)
    if masks:
        ch.update(masks)
    if truth(par.report.tdr_with_tx_package):
        S, ch.TX_RL = _tx_package_view(S, par)
    ports = [1] if s2p else [1, 2]
    if not s2p and truth(par.report.auto_tfx):
        fir, tu = chain.raw_impulse_response(vec(ch.sdd12_orig), S.Frequencies, par)
        tfx = fvec(par.report.tfx_ns).copy()
        tfx[1] = 2 * tu[int(np.argmax(fir))]
        par.report.tfx_ns = tfx
    par.response.truncation_threshold = 1e-5
    par.response.interp_mag, par.response.interp_phase = "linear_trend_to_DC", "extrap_cubic_to_dc_linear_to_inf"
    modal = str(par.report.modal_erl).lower() in ("enable", "provisional")
    tdr = Rec()
    for port in ports:
        par.run.rl_port = float(port)
        records = []
        for z in fvec(par.file.z_t_ohm):
            res = tdr_record(S, par, z, port)
            modal_res = {"CC": tdr_record(modes["CC"], par, z / 4, port)}
            if z == par.file.z0_ohm:  # mode conversions only at the reference impedance
                modal_res["CD"] = tdr_record(modes["CD"], par, z, port)
                modal_res["DC"] = tdr_record(modes["DC"], par, z / 4, port)
            else:
                modal_res["CD"] = modal_res["DC"] = Rec(ERL=np.nan, ERLRMS=np.nan)
            rec = Rec(ZSR=res.tdr, t=res.t, avgZport=res.avgZport)
            if truth(par.report.ptdr):
                rec.ERL, rec.ERLRMS = res.ERL, res.ERLRMS
                if modal:
                    for key in _MODAL:
                        rec[key] = modal_res[key[-2:]]["ERLRMS" if key.startswith("ERLRMS") else "ERL"]
            records.append((rec, res))
        tdr[port] = records
    for port, records in tdr.items():
        tag = f"{port}{port}"
        if port == 2 and modal and truth(par.report.ptdr):
            for (r11, _), (r22, _) in zip(tdr[1], records):
                r22.update(modal_erl_port2(r11, Rec(r22), port1_values=quirks(par).modal_erlrms_port1))
        ch[f"TDR{tag}"] = [r for r, _ in records] if len(records) > 1 else records[0][0]
        if truth(par.report.ptdr):
            pd = [Rec(ptdr=res.ptdr_RL) for _, res in records]
            ch[f"PDTR{tag}"] = pd if len(pd) > 1 else pd[0]
    _pad_fields(chans)


def tdr_erl_report(chans, par, out, package_case):
    """The TDR/ERL report fields of the THRU (after :func:`tdr_records`). Returns ``(erl, min_erl)``.

    With ERL off, ``ERL11`` and ``ERL22`` are reported empty, and so are the six mode-conversion fields (``ERL11_CD`` to
    ``ERL22_CC``) where modal ERL is not reported (``Report_Modal_ERL`` neither enable nor provisional); with it reported they are
    left out. In both modes: the fields carry no value, and no standard text defines the report's fields (modal ERL is not an
    Annex 93A quantity), so the report keeps one field set."""
    ch = chans[0]
    s2p = truth(par.run.s2p)
    modal = str(par.report.modal_erl).lower() in ("enable", "provisional")
    if package_case == 1:
        if truth(par.report.tdr):
            out.Z11est = ch.TDR11.avgZport
            out.Z22est = empty() if s2p else ch.TDR22.avgZport
            out.tfx_estimate = fvec(par.report.tfx_ns)[1] if truth(par.report.auto_tfx) else empty()
        else:
            out.Z11est = out.Z22est = out.tfx_estimate = empty()
        if truth(par.report.erl):
            out.ERL11 = ch.TDR11.ERL
            if modal:
                out.ERL11_CD, out.ERL11_DC, out.ERL11_CC = ch.TDR11.ERL_CD, ch.TDR11.ERL_DC, ch.TDR11.ERL_CC
            if not s2p:
                out.ERL22 = ch.TDR22.ERL
                if modal:
                    out.ERL22_CD, out.ERL22_DC, out.ERL22_CC = ch.TDR22.ERL_CD, ch.TDR22.ERL_DC, ch.TDR22.ERL_CC
            else:
                out.ERL22 = out.ERL22_CD = out.ERL22_DC = out.ERL22_CC = empty()
        else:
            out.ERL11 = out.ERL22 = empty()
            if not modal:  # with no ERL and no modal reporting, the six mode-conversion fields are reported empty
                for key in _MODAL_REPORT:
                    out[key] = empty()
    if not truth(par.report.erl):
        out.ERL = empty()
        return empty(), empty()
    erl11, erl22 = fvec(out.ERL11), fvec(out.get("ERL22", empty()))
    if truth(par.report.tdr_with_tx_package):
        min_erl, erl = out.ERL22, np.r_[np.nan, erl22]
    elif erl22.size == 0:
        min_erl, erl = out.ERL11, np.r_[erl11, np.nan]
    else:
        min_erl, erl = float(min(erl11[0], erl22[0])), np.r_[erl11, erl22]
    out.ERL = min_erl
    if truth(par.report.erl_only):
        out.Z_t = par.file.z_t_ohm
        out.file_names = f'"{str(ch.base).rstrip()}"'
    return erl, min_erl


# ------------------------------------------------------------------ frequency-domain figures

def _reflectionless_loss(ch):
    """Reflectionless insertion loss of the THRU (without boards and packages) and its deviation."""
    f = fvec(ch.faxis)
    skip = 1 if f[0] == 0 else 0
    s = S2p(*(np.asarray(x, dtype=complex).ravel(order="F")[skip:]
              for x in (ch.sdd11_orig, ch.sdd12_orig, ch.sdd21_orig, ch.sdd22_orig)))
    r = L.reflectionless_loss(s)
    return Rec(RIL=r.ril, RILN_dB=_db(s.s21) - _db(r.ril), freq=f[skip:])


def _iln(s21, f):
    s, f = vec(s21), fvec(f)
    alpha = L.fit_loss_coeffs(_db(s), f, np.abs(s))
    efit = L.loss_basis(f) @ alpha
    return _db(s) - efit, efit


def _td_iln(sdd21, f, par):
    h, f = vec(sdd21), fvec(f)
    fit = np.exp(L.loss_basis(f) @ FOM.fit_complex_loss(h, f))
    o = par.with_response(interp_mag="trend_to_DC", interp_phase="interp_to_DC", truncation_threshold=1e-7)
    h_tx = chain.bessel_thomson(par, f, 1) * AF.gaussian_response(f / 1e9, o.tx.t_r_ns,
                                                                   passes=_ht_passes(par))
    m = int(par.signal.samples_per_ui)
    td = Rec()
    for name, x in (("REF", h), ("FIT", fit)):
        ir, t, cc, tr = chain.impulse_response(x * h_tx, f, par.signal.sample_dt_s, o)
        td[name] = Rec(FIR=ir, t=t, causality_correction_dB=cc, truncation_dB=tr, PR=R.drive_response(ir, np.ones(m)))
    q = quirks(par)
    r = FOM.td_iln_fom(td.REF.PR, td.FIT.PR, m, int(par.signal.n_levels), par.noise.bin_v, par.signal.der_target,
                     drop_small_cursors=q.drop_small_cursors, sequential_sum=q.rms_sequential_sum)
    td.ILN = r.iln_v
    td.t = fvec(td.FIT.t)[r.start:r.start + r.iln_v.size]
    td.FOM, td.FOM_PDF = r.fom_v, r.fom_pdf_v
    td.PDF = Rec(BinSize=r.pdf.bin_v, Min=float(r.pdf.min_bin), y=r.pdf.y, x=r.pdf.x_v)
    td.SNR_ISI_FOM, td.SNR_ISI_FOM_PDF = r.snr_db, r.snr_pdf_db
    return td


def riln_band_values(ril, band, f, *, next_bin_riln=False):
    """RILN on the band's frequencies, and the frequency indices it is weighted at: weights and RILN aligned in
    frequency (as FOM_ILD, 93A-56/93A-57).

    ``next_bin_riln``: verification switch (``chan-riln-offset``). True indexes RILN, which has no
    DC point, on the full frequency axis, so each weight pairs with the next frequency's RILN."""
    if next_bin_riln:
        riln = vec(ril.RILN_dB)
        riln = np.r_[riln, np.zeros(f.size - riln.size)]
        idx = np.arange(band.start, band.stop - 1)
        return riln[idx], idx
    riln_band = np.arange(band.start, band.stop - 1)  # COM sums f1 up to the point below f2
    skip = f.size - vec(ril.RILN_dB).size  # the reflectionless loss leaves out DC
    riln_band = riln_band[riln_band >= skip]
    return vec(ril.RILN_dB)[riln_band - skip], riln_band


def _tx_ffe_filter(par, f):
    preset = fvec([1.0] if par.run.tx_ffe_preset is None else par.run.tx_ffe_preset)
    if not truth(preset):
        return np.ones(f.size)
    from linkelf.core.signal.dsp import taps as E
    return E.tx_ffe_response(preset, f, par.signal.f_baud_hz)


def frequency_domain_figures(chans, out, par, first_pass):
    """Channel amplitudes, the receiver filters on ``sdd21`` and the frequency-domain report figures."""
    case = int(vec(par.package.case_select)[int(par.run.package_case_i) - 1])
    sel = int(par.package.tx_die_row) if truth(par.package.worst_case_port_z) else case
    a_thru, a_fext, a_next = (vec(a)[sel - 1] for a in (par.tx.a_v, par.tx.a_fe, par.tx.a_ne))
    n_files = int(par.run.n_files)
    amplitudes = {"THRU": (a_thru, a_thru), "FEXT": (a_fext, par.tx.a_ft), "NEXT": (a_next, par.tx.a_nt),
                  "NOISE": (1.0, 1.0)}
    for ch in chans[:n_files]:
        if ch.type in amplitudes:
            ch.A, ch.Aicn = amplitudes[ch.type]
    if truth(par.file.td_input):
        for ch in chans[:n_files]:
            ch.delta_f = fvec(ch.faxis)[10] - fvec(ch.faxis)[9]
    if not first_pass:
        return
    for name in ("fitted_IL_dB_at_Fnq", "cable__assembley_loss", "loss_with_PCB", "VIP_to_VMP_IL_dB_at_Fnq",
                 "IL_dB_channel_only_at_Fnq", "VTF_loss_dB_at_Fnq", "IL_db_die_to_die_at_Fnq", "FOM_TDILN", "TD_ILN",
                 "FOM_RILN", "FOM_ILD"):
        out[name] = empty()
    if not truth(par.file.get_fd):
        return
    if truth(par.rx.include_filter):
        for ch in chans[:n_files]:
            f = fvec(ch.faxis)
            ch.sdd21 = vec(ch.sdd21) * (chain.butterworth(par, f, par.rx.butterworth)
                                        * chain.bessel_thomson(par, f, par.rx.bessel_thomson)
                                        * chain.raised_cosine(par, f, par.rx.raised_cosine) * _tx_ffe_filter(par, f))
    fb, f_nq = par.signal.f_baud_hz, 1 / par.signal.ui_s / 2
    psxt = mdfext = mdnext = None
    p_signal = None
    for i, ch in enumerate(chans[:n_files]):
        f = fvec(ch.faxis)
        s21f = vec(ch.sdd21f)
        if i == 1:
            psxt = mdfext = mdnext = np.zeros(s21f.size)
        band, band_ild = C.band_slice(f, par.file.f_1_hz, par.file.f_2_hz), C.band_slice(f, par.file.f_1_hz, par.file.f_2_ild_hz)
        weight = FOM.icn_power_weight(f, fb, ch.ftr, par.rx.f_r * fb)
        delta_f = f[10] - f[9]
        ch.delta_f = delta_f
        if ch.type == "THRU":
            p_signal = FOM.weighted_signal_power(s21f[band], weight[band], delta_f, fb)
            out.P_signal_sigma_FD, out.P_signal_FD = np.sqrt(p_signal), p_signal
            q = float(P.ber_to_q(par.signal.der_peak))
            for mode, name in (("scd21_orig", "SCMR_FD_CD_ch_dB"), ("sdc21_orig", "SCMR_FD_DC_ch_dB")):
                out[name] = FOM.power_ratio_db(p_signal, vec(ch[mode])[band], weight[band], delta_f, fb, par.signal.sigma_x * q)
            if truth(0 if par.report.acbw is None else par.report.acbw):
                d = Rec(T_dev=1.0 if par.report.t_dev is None else par.report.t_dev, f_fit_min_GHz=10.0, f_upper_min_GHz=20.0,
                        f_upper_max_GHz=130.0, f_test_min_GHz=20.0, f_test_max_GHz=60.0, step_GHz=5.0, smooth_window_GHz=2.0)
                n_up = int(np.floor((d.f_upper_max_GHz - d.f_upper_min_GHz) / d.step_GHz + 1e-10)) + 1
                bw = FOM.apparent_channel_bandwidth(s21f, f / 1e9, t_dev_db_per_ghz=d.T_dev, f_fit_min_ghz=d.f_fit_min_GHz,
                                                  f_upper_ghz=d.f_upper_min_GHz + d.step_GHz * np.arange(n_up),
                                                  f_test_min_ghz=d.f_test_min_GHz, f_test_max_ghz=d.f_test_max_GHz,
                                                  smooth_window_ghz=d.smooth_window_GHz)
                ch.Bch_GHz, ch.CICP_db, ch.CICP_residual, ch.CICP_alpha = (bw.bandwidth_ghz, bw.cicp_db,
                                                                           bw.fit.residual_db, bw.fit.coeffs)
                out.ACBW_GHz = bw.bandwidth_ghz
            ild, fit_ild = _iln(s21f[band_ild], f[band_ild])
            ch.fit_f2_ild = fit_ild
            ch.fit_orig = _iln(s21f, f)[1]
            fit_nq = float(lin_interp(f, -ch.fit_orig, f_nq)) if f[band.stop - 1] >= f_nq else empty()
            ch.fit_ILatNq = fit_nq
            out.fitted_IL_dB_at_Fnq = fit_nq
            out.fitted_IL_dB_at_F2_ild = -fit_ild[-1]
            ch.ILatNq = float(FOM.loss_db_at(f, s21f, f_nq)) if f[-1] >= f_nq else empty()
            if truth(par.board.include):
                out.cable__assembley_loss = float(FOM.loss_db_at(f, ch.sdd21_orig, f_nq))
                out.loss_with_PCB = float(FOM.loss_db_at(f, ch.sdd21_raw, f_nq))
            out.IL_dB_channel_only_at_Fnq = ch.ILatNq
            if truth(par.report.compute_tdiln) or truth(par.report.compute_riln):
                ch.fit = _iln(s21f[band], f[band])[1]
                td_iln = _td_iln(s21f[band], f[band], par)
            if truth(par.report.compute_tdiln):
                out.FOM_TDILN, out.TD_ILN = td_iln.SNR_ISI_FOM_PDF, td_iln
            if truth(par.report.compute_riln):
                values, riln_band = riln_band_values(_reflectionless_loss(ch), band, f,
                                                     next_bin_riln=quirks(par).riln_offset)
                out.FOM_RILN = FOM.weighted_rms(values, weight[riln_band], delta_f, par.file.f_2_hz - par.file.f_1_hz)
            # FOM_ILD (93A-56): the 1/N average over the fitted frequencies; the COM reference
            # code 4.17.0 uses delta_f / f_b times the sum (quirk chan-fom-ild-sum)
            out.FOM_ILD = (FOM.weighted_rms(ild, weight[band_ild], delta_f, fb) if quirks(par).fom_ild_sum
                           else FOM.mean_weighted_rms(ild, weight[band_ild]))
        elif ch.type in ("FEXT", "NEXT"):
            if ch.type == "FEXT":
                mdfext = FOM.power_sum([mdfext, s21f])
                out.MDFEXT_ICN_92_47_mV = FOM.icn_rms_v(ch.Aicn * mdfext[band], weight[band], delta_f, fb) * 1000
                out.SNR_MDFEXT = FOM.power_ratio_db(p_signal, mdfext[band], weight[band], delta_f, fb, par.signal.sigma_x)
            else:
                mdnext = FOM.power_sum([mdnext, s21f])
                out.MDNEXT_ICN_92_46_mV = FOM.icn_rms_v(ch.Aicn * mdnext[band], weight[band], delta_f, fb) * 1000
            psxt = FOM.power_sum([psxt, s21f], [1.0, ch.Aicn])
            out.ICN_mV = FOM.icn_rms_v(psxt[band], weight[band], delta_f, fb) * 1000
    f_last = fvec(chans[n_files - 1].faxis)
    out.VTF_loss_dB_at_Fnq = float(FOM.loss_db_at(f_last, chans[0].sdd21, f_nq))
    out.IL_db_die_to_die_at_Fnq = float(FOM.loss_db_at(f_last, chans[0].sdd21p_nodie, f_nq))
    out.VIP_to_VMP_IL_dB_at_Fnq = float(FOM.loss_db_at(f_last, chans[0].sdd21p, f_nq))


# ------------------------------------------------------------------ time domain

def _peak_cm(samples, n_levels, bin_v, ber, drop_small_cursors=False):
    return T.peak_at_probability_v(samples, int(n_levels), bin_v, ber, drop_small_cursors=drop_small_cursors)


def _common_mode_noise(pulse, samples_per_ui, n_levels, ber, par=None):
    """Peak common-mode noise of a common-mode pulse response at a probability."""
    pr, m = fvec(pulse), int(samples_per_ui)
    res = Rec()
    bin_v = 1e-4  # COM's bin for common-mode noise
    drop = quirks(par).drop_small_cursors
    res.CMn = max(-np.inf, *(np.nan_to_num(_peak_cm(pr[k::m], n_levels, bin_v, ber, drop), nan=-np.inf)
                             for k in range(m)))
    res.CMn_p2p = float(np.max(pr) - np.min(pr))
    return res


def to_time_domain(chans, par):
    """Impulse, pulse and step responses of every channel, and the common-mode figures."""
    m = int(par.signal.samples_per_ui)
    f1 = fvec(chans[0].faxis)
    h_r = (chain.butterworth(par, f1, par.rx.butterworth)
           * chain.bessel_thomson(par, f1, par.rx.bessel_thomson))
    h_filters = h_r * AF.gaussian_response(f1 / 1e9, par.tx.t_r_ns, passes=_ht_passes(par))
    ones = np.ones(m)

    def responses(ch, h, imp, t_name, pulse, step=None, cc="causality_correction_dB", trunc="truncation_dB"):
        ir, t, c, tr = chain.impulse_response(h, fvec(ch.faxis), par.signal.sample_dt_s, par)
        ch[imp], ch[t_name], ch[cc], ch[trunc] = ir, t, c, tr
        ch[pulse] = R.drive_response(ir, ones)
        if step:
            ch[step] = C.ui_step_from_pulse(ch[pulse], m)

    for i, ch in enumerate(chans):
        responses(ch, vec(ch.sdd21), "uneq_imp_response", "t", "uneq_pulse_response", "uneq_step_response")
        responses(ch, vec(ch.sdd21_raw), "uneq_imp_response_raw", "t_raw", "uneq_pulse_response_raw",
                  "uneq_step_response_raw")
        responses(ch, vec(ch.sdd21_raw) * h_filters, "uneq_imp_response_raw_filtered", "t_raw_fltr",
                  "uneq_pulse_response_raw_filtered", "uneq_step_response_raw_filtered")
        responses(ch, vec(ch.sdd21_orig), "uneq_imp_response_orig", "t_orig", "uneq_pulse_response_orig",
                  "uneq_step_response_orig")
        responses(ch, vec(ch.sdd21_orig) * h_filters, "uneq_imp_response_orig_filtered", "t_orig_fltr",
                  "uneq_pulse_response_orig_filtered", "uneq_step_response_orig_filtered")
        use_amplitude = not (truth(par.calibration.rx) and i > 0) and not (truth(par.calibration.psd) and i == len(chans) - 1)
        if use_amplitude:
            for name in ("uneq_imp_response", "uneq_pulse_response", "uneq_step_response"):
                ch[name] = ch[name] * ch.A
        for mode, name in (("scd21_orig", "CD"), ("sdc21_orig", "DC")):
            if np.mean(np.abs(vec(ch[mode]))) > 1e-6:
                responses(ch, vec(ch[mode]) * h_filters, f"uneq_{name}_imp_response_filtered", f"t_{name}_fltr",
                          f"uneq_pulse_{name}_response_filtered", cc=f"causality_correction_{name}_dB",
                          trunc=f"truncation_{name}_dB")
            else:
                ch[f"t_{name}_fltr"] = ch.t_raw
                ch[f"uneq_pulse_{name}_response_filtered"] = np.zeros(np.size(ch.t_raw))
        pcd = fvec(ch.uneq_pulse_CD_response_filtered)
        rss = max(float(np.linalg.norm(pcd[k::m])) for k in range(m))
        ch.CD_CM_RMS = rss * np.sqrt(par.signal.sigma_x)  # COM's (not vetted) scaling, reported only
        ch.VCM_CD_HF_struct = _common_mode_noise(ch.uneq_pulse_CD_response_filtered, m, par.signal.n_levels, par.signal.der_peak, par)
        ch.VCM_DC_HF_struct = _common_mode_noise(ch.uneq_pulse_DC_response_filtered, m, par.signal.n_levels, par.signal.der_peak, par)
        ref = fvec(chans[0].uneq_pulse_response_orig_filtered)
        v_peak = np.max(ref)
        ch.P_signal = FOM.pulse_signal_power(ref, m)
        cmn_cd, cmn_dc = np.float64(ch.VCM_CD_HF_struct.CMn), np.float64(ch.VCM_DC_HF_struct.CMn)
        with np.errstate(divide="ignore", invalid="ignore"):
            ch.SCMR_CD_ch_pk = 10 * np.log10(v_peak**2 / cmn_cd**2)
            ch.SCMR_CD_ch = 10 * np.log10(ch.P_signal / cmn_cd**2)
            ch.SCMR_DC_ch_pk = 10 * np.log10(v_peak**2 / cmn_dc**2)
            ch.SCMR_DC_ch = 10 * np.log10(ch.P_signal / cmn_dc**2)
    return _pad_fields(chans)


__all__ += ["package_s2p", "tdr_record", "tdr_records", "modal_erl_port2", "riln_band_values"]
