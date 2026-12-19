"""The reference link: a standard's sheet as blocks, and a search's choice as their settings.

A standard profile holds a config sheet's entries under the sheet's names. This module turns those into a
:class:`~linkelf.blocks.link.Link`, by the same reader the statistical engine uses, since the sheet derives a lot:

- :func:`sheet_parameters`: a profile's sheet as :class:`~linkelf.core.parameters.Parameters`;
- :func:`packaged_channel`: the sheet's channel, boards and packages as a :class:`~linkelf.blocks.channel.PackagedChannel`;
- :func:`reference_link`: the structure the profile describes, which sets no setting a search would choose;
- :func:`to_time_domain_settings`: what a search chose, as settings of that link;
- :func:`package_case_settings`: a package case, as settings, and :func:`package_scenarios`: all of them.

Nothing here starts a search or runs anything. What the settings of a profile do to a link afterwards is
:func:`~linkelf.system.config.configure`'s. The rows of the mapping table with the role ``channel`` say which entries of a sheet
the channel is built from.

**Names.** The blocks are ``tx``, ``channel``, ``ctle``, ``sampler``, ``rxffe``, ``dfe``, and for crosstalk path i ``tx_<i>``,
``delay_<i>``, ``xt_<i>``, on a path called ``fext_<i>`` or ``next_<i>``. A run's seeded streams go by the sorted names of the
blocks, so a block added or renamed moves them.

**Not here.** An ADC and a VGA: a sheet's ADC has a full scale solved from the chosen settings, and an ``adc`` that only passed
through would still take a stream. A sheet's ADC parameters therefore stay in the record's ``unused``. Noise, which a run gets
as declarations (:func:`~linkelf.blocks.noise.place_noise`). A calibration path, for the same reason.
"""

from __future__ import annotations

from dataclasses import dataclass, fields
from pathlib import Path
from typing import Mapping, NamedTuple, Sequence

import numpy as np

from linkelf.blocks.analog import Ctle, CtleStage
from linkelf.blocks.channel import PackagedChannel, Crosstalk, RxFilter
from linkelf.blocks.link import Link
from linkelf.blocks.linear import SampleDelay
from linkelf.blocks.network import (BoardNetwork, GaussianEdge, NetworkGroup, PackageNetwork, RxPort, TouchstoneNetwork, TxPort)
from linkelf.blocks.receiver import DecisionFeedback, Sampler, SymbolFFE
from linkelf.blocks.transmitter import PamTransmitter
from linkelf._reference import ComQuirks
from linkelf.core.signal.analog.network import MAG_RULES, PHASE_RULES, ResponseRules
from linkelf.core.parameters import Parameters, fvec, truth, vec
from linkelf.core.operators.distributions import pam_levels
from linkelf.core.types import TimeBase
from linkelf.engines.space import Scenario
from linkelf.io import com_channels as IO
from linkelf.io import com_params as CP
from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.profiles.standard import RESERVED, SWEPT, _cell_value, _numbers

__all__ = ["ChannelFiles", "ChosenSettings", "sheet_parameters", "sheet_cells", "sheet_rules", "packaged_channel", "channel_differences",
           "reference_link", "neutral_phase", "path_amplitudes", "chosen_settings", "chosen_of_record", "to_time_domain_settings",
           "package_case_settings", "package_scenarios"]


class ChannelFiles(NamedTuple):
    """The files of a channel.

    Attributes
    ----------
    thru : str or Path
    fext, next : sequence of str or Path, default ()
        One file per crosstalk path.
    """
    thru: str | Path
    fext: Sequence = ()
    next: Sequence = ()


#: the command line a sheet is read with here: frequency domain
_COMMAND = {"TESTING": 0, "TDMODE": False, "GET_FD": True, "CONFIG2MAT_ONLY": False}


def _sheet_cells(profile: Profile) -> np.ndarray:
    """A settings cell from a profile's entries: plain ones first, then each package block. A sheet's names have no case, so a name
    given again in another one replaces the first, where it stood."""
    plain, blocks = {}, {}
    for key, p in profile.parameters.items():
        if key in RESERVED:
            continue
        block, _, name = key.rpartition("/")
        rows = blocks.setdefault(block, {}) if block else plain
        value = _cell_value(p.value) if isinstance(p.value, (int, np.integer, list, tuple)) else p.value    # as a sheet would hold a design's
        rows[name.lower()] = (rows[name.lower()][0] if name.lower() in rows else name, value)
    whole = max(map(len, blocks.values()), default=0)
    for block, entries in blocks.items():
        if len(entries) < whole:
            raise ProfileConflict(f"{profile.name}: {block}/{next(iter(entries.values()))[0]} is not a package-block entry of this sheet")
    rows = [*plain.values()]
    for block, entries in blocks.items():
        rows += [(".START", block), *entries.values(), (".END", "")]
    cells = np.empty((len(rows), 2), dtype=object)
    for i, row in enumerate(rows):
        cells[i, 0], cells[i, 1] = row
    return cells


def _narrowed(cells: np.ndarray, profile: Profile) -> np.ndarray:
    """``cells`` inside a profile's limits. A limit on a name the sheet does not have, or on one that holds no number, is not a sheet's."""
    entries = {e.key.lower(): e for e in CP.sheet_entries(cells, dict(_COMMAND))[0]}
    for key, (lo, hi) in profile.limits.items():
        e = entries.get(key.lower())
        a = None if e is None else _numbers(cells[e.row, e.col])
        if a is None or a.size == 0:
            continue
        tol = 1e-12 * max(1.0, abs(lo), abs(hi))
        inside = (a >= lo - tol) & (a <= hi + tol)
        if bool(np.all(inside)):
            continue
        if a.size == 1 or a.ndim != 1 or not SWEPT.match(e.name):
            raise ProfileConflict(f"{profile.name}: limit {key} {lo:g}..{hi:g} excludes the sheet's value {cells[e.row, e.col]!r}")
        if not bool(np.any(inside)):
            raise ProfileConflict(f"{profile.name}: limit {key} {lo:g}..{hi:g} excludes every swept value {cells[e.row, e.col]!r}")
        cells[e.row, e.col] = _cell_value(a[inside])
    return cells


def sheet_cells(profile: Profile) -> np.ndarray:
    """A profile's sheet as the cell its reader takes: its entries, inside its limits, so a narrowed table is narrow on a block too.

    Parameters
    ----------
    profile : Profile
        Its entries are a sheet's, so what a design profile adds to a standard's replaces the sheet's value.

    Returns
    -------
    numpy.ndarray

    Raises
    ------
    ProfileConflict
        A limit excludes the value of a setting that is not swept, or every swept value.
    """
    return _narrowed(_sheet_cells(profile), profile) if profile.limits else _sheet_cells(profile)


def sheet_parameters(profile: Profile) -> Parameters:
    """A profile's sheet as parameters, by the reader of a config sheet, with what follows from them.

    Parameters
    ----------
    profile : Profile
        A standard profile, or one made from it: it holds a whole sheet.

    Returns
    -------
    Parameters

    Raises
    ------
    linkelf.io.com_params.MissingParameterError
        The profile is not a whole sheet.

    Examples
    --------
    >>> from linkelf.profiles.base import Parameter
    >>> sheet_parameters(Profile("p", "design", {"R_0": Parameter("R_0", 50.0)}))
    Traceback (most recent call last):
    linkelf.io.com_params.MissingParameterError: The data for mandatory parameter f_b is missing or incorrect
    """
    return CP.derive_parameters(CP.parameters_from_sheet(sheet_cells(profile), dict(_COMMAND)))


def sheet_rules(par: Parameters) -> ResponseRules:
    """How a sheet takes a path's H(f) off its grid, as rules."""
    q = par.run._quirks
    log_domain, dc_mag, hf_mag = MAG_RULES[par.response.interp_mag]
    dc_phase, hf_phase, repair = PHASE_RULES[par.response.interp_phase]
    with_dc = "extrapolate" if par.response.interp_phase == "extrap_cubic_to_dc_linear_to_inf" else hf_phase
    return ResponseRules(log_domain, dc_mag, hf_mag, dc_phase, hf_phase, with_dc, repair,
                         par.response.zero_pad_window_fb * par.signal.f_baud_hz if truth(par.response.zero_pad) else None,
                         par.response.truncation_threshold, bool(par.response.enforce_causality), par.response.ec_pulse_tol, par.response.ec_rel_tol,
                         par.response.ec_diff_tol, (ComQuirks() if q is None else q).causality_gate)


def _rows(x) -> np.ndarray:
    a = np.asarray(x, dtype=float)
    return a.reshape(1, -1) if a.ndim <= 1 else a


def _package(side: str, name: str, par: Parameters, length_mm, ports: int) -> PackageNetwork:
    """One side's package: the die pad, bump and ball of the sheet, and its segments, in the shape Annex 93A's chain has."""
    gamma, tau = par.package.gamma_coeffs, par.package.tau_ns_per_mm
    if par.package.names is not None and np.size(par.package.names) > 0:   # a package block for each side: its own loss and delay
        block = par.package.blocks[par.package.names[0 if side == "tx" else 1]]
        gamma, tau = block["pkg_gamma0_a1_a2"], block["pkg_tau"]
    k = 0 if side == "tx" else 1
    n_seg = np.shape(np.atleast_2d(par.package.lengths_next_mm))[1]
    if np.asarray(par.package.c_die_f).ndim <= 1:                         # one die value per side
        c_pad, l_comp = np.array([fvec(par.package.c_die_f)[k]]), np.array([fvec(par.package.l_comp_h)[k]])
    else:                                                            # a chain of die values per side, ahead of the segments
        c_pad, l_comp = _rows(par.package.c_die_f)[k], _rows(par.package.l_comp_h)[k]
    extra = np.zeros(c_pad.size - 1)
    if n_seg == 4:
        c_pad, l_comp = np.r_[c_pad, 0, 0, 0], np.r_[l_comp, 0, 0, 0]
        c_bump = np.r_[extra, fvec(par.package.c_bump_f)[k], 0, 0, 0]
        c_ball = np.r_[extra, 0, 0, fvec(par.package.c_via_f)[k], fvec(par.package.c_ball_f)[k]]
        z_pkg = np.r_[extra, _rows(par.package.z_c_ohm)[k]]
    elif n_seg == 1:
        c_bump = np.r_[extra, fvec(par.package.c_bump_f)[k]]
        c_ball = np.r_[extra, fvec(par.package.c_ball_f)[k]]
        z_pkg = np.r_[extra, fvec(par.package.z_c_ohm)[k]]
    else:
        raise ValueError("a sheet's package has 1 or 4 segments")
    return PackageNetwork(name, length_mm, z_pkg, gamma, tau, c_pad, c_ball, l_comp, c_bump, par.file.z0_ohm, flip=side == "rx", ports=ports)


def _board(side: str, name: str, par: Parameters, length_mm, ports: int) -> BoardNetwork:
    k = 0 if side == "tx" else 1
    return BoardNetwork(name, length_mm, vec(par.board.z_c_ohm)[k], par.board.gamma_coeffs, par.board.tau_ns_per_mm, fvec(par.board.c_near_f)[k],
                        fvec(par.board.c_far_f)[k], par.file.z0_ohm, side == "rx", ports=ports)


def _edge(par: Parameters) -> GaussianEdge | None:
    """H_t of Eq. (93A-46) on the die port whenever the sheet gives T_r above 0 (IEEE Std 802.3-2022 93A.1.4, Equation (93A-19): H_t
    in every signal path, T_r 0 unless the clause defines it, as the statistical engine's clean mode):
    with a delay of 3 T_r when the sheet asks for that filter (``T_r_filter_type`` 1), and with an ideal driver
    (``IDEAL_TX_TERM``) as before, whatever T_r. A sheet with either flag gives the edge it gave before to the bit; the link's
    transmitter holds none.

    ``ht_with_sheet_flags_only`` is a verification switch (``chan-ht-sheet-flags-only``): on, H_t only with
    ``T_r_filter_type`` 1 or ``IDEAL_TX_TERM``."""
    t_r = par.tx.t_r_ns
    if par.tx.t_r_filter_type == 1:
        if par.tx.t_r_meas_point == 1:
            raise NotImplementedError("a Bessel transmitter edge (T_r_meas_point 1)")
        return GaussianEdge(t_r, 2.0, 3 * t_r)
    q = par.run._quirks
    flags_only = q is not None and q.ht_with_sheet_flags_only
    gives_t_r = t_r is not None and float(np.max(fvec(t_r))) > 0
    return GaussianEdge(t_r) if truth(par.package.ideal_tx) or (gives_t_r and not flags_only) else None


def _rx_filter(par: Parameters) -> RxFilter | None:
    if not (truth(par.file.get_fd) and truth(par.rx.include_filter)):
        return None
    return RxFilter(par.rx.bw_cutoff * par.signal.f_baud_hz if truth(par.rx.butterworth) else None,
                    par.rx.bt_cutoff * par.signal.f_baud_hz if truth(par.rx.bessel_thomson) else None, int(par.rx.bt_order),
                    par.rx.rc_start_hz if truth(par.rx.raised_cosine) else None, par.rx.rc_end_hz if truth(par.rx.raised_cosine) else None)


def _file(par: Parameters, path, suffix: str, order, ports: int) -> TouchstoneNetwork:
    delay = -1e-12 * np.array([par.file.tx_n_skew_ps, par.file.tx_p_skew_ps, par.file.rx_n_skew_ps, par.file.rx_p_skew_ps], dtype=float)
    return TouchstoneNetwork(f"file{suffix}", path, par.file.z0_ohm, par.file.f_lim_hz, order, delay if np.any(delay) else None, ports=ports)


def _path(par: Parameters, measured: TouchstoneNetwork, kind: str, suffix: str, ports: int, row: int) -> tuple:
    """A path's networks in signal order, with the boards grouped on the file: the Tx package, the group, the Rx package."""
    middle = [measured]
    if truth(par.board.include):
        z_tx, z_rx = {"thru": (par.board.length_tx_mm, par.board.length_rx_mm), "next": (par.board.length_rx_mm, par.board.length_next_mm),
                      "fext": (par.board.length_fext_mm, par.board.length_rx_mm)}[kind]
        if par.board.include == 1:
            middle.insert(0, _board("tx", f"tx_board{suffix}", par, z_tx, ports))
        elif par.board.include != 2:
            raise ValueError(f"unsupported Include PCB {par.board.include!r}")
        middle.append(_board("rx", f"rx_board{suffix}", par, z_rx, ports))
    group = NetworkGroup(f"boarded{suffix}", tuple(middle), par.file.kappa1, par.file.kappa2, ports=ports)
    if not par.package.include:
        return (group,)
    lengths = _lengths(par)
    tx = () if truth(par.package.ideal_tx) else (_package("tx", f"tx_package{suffix}", par, lengths[kind][row], ports),)
    rx = () if truth(par.package.ideal_rx) else (_package("rx", f"rx_package{suffix}", par, lengths["rx"][row], ports),)
    return (*tx, group, *rx)


def _die_ports(par: Parameters) -> tuple[TxPort | None, RxPort | None]:
    r_tx = fvec(par.package.r_die_ohm)[int(par.package.tx_die_row) - 1]
    r_rx = fvec(par.package.r_die_ohm)[int(par.package.rx_die_row) - 1]
    if truth(par.package.ideal_tx) or par.board.include == 2:
        r_tx = par.file.z0_ohm
    if truth(par.package.ideal_rx):
        r_rx = par.file.z0_ohm
    return TxPort("tx_die", r_ohm=r_tx, z0_ohm=par.file.z0_ohm, edge=_edge(par)), RxPort("rx_die", r_ohm=r_rx, z0_ohm=par.file.z0_ohm)


def _lengths(par: Parameters) -> dict:
    """The package's segment lengths by kind of path, one row per package case, with a zero for each extra element of a die chain."""
    n = _rows(par.package.c_die_f).shape[1] - 1 if np.asarray(par.package.c_die_f).ndim > 1 else 0
    return {kind: np.pad(np.atleast_2d(np.asarray(rows, dtype=float)), ((0, 0), (n, 0)))
            for kind, rows in (("thru", par.package.lengths_tx_mm), ("fext", par.package.lengths_fext_mm), ("next", par.package.lengths_next_mm),
                               ("rx", par.package.lengths_rx_mm))}


def _presets(par: Parameters) -> np.ndarray | None:
    """The package cases' Tx FFE presets, when the sheet has one."""
    if not (truth(par.file.get_fd) and truth(par.rx.include_filter)) or not truth(np.asarray(par.package.tx_ffe_preset) != 0):
        return None
    return np.atleast_2d(np.asarray(par.package.tx_ffe_preset, dtype=float))


def _channel_settings(par: Parameters, rules: ResponseRules) -> dict:
    """What :func:`packaged_channel` gives a :class:`~linkelf.blocks.channel.PackagedChannel` beside its networks, its die ports, its filter and
    its rules (which :func:`channel_differences` compares), from the sheet: the package lengths, the presets, the rate and the
    truncation."""
    return {"package_lengths_mm": _lengths(par) if par.package.include else None, "tx_ffe_presets": _presets(par),
            "f_baud_hz": par.signal.f_baud_hz, "truncation_threshold": rules.truncation_threshold,
            "truncation_length_ui": rules.truncation_length_ui}


def packaged_channel(par: Parameters, files: ChannelFiles, timebase: TimeBase, *, package_case: int = 0, name: str = "channel",
                ports: int = 2) -> PackagedChannel:
    """A sheet's channel, boards and packages: every path of it, read once.

    Parameters
    ----------
    par : Parameters
    files : ChannelFiles
    timebase : TimeBase
    package_case : int, default 0
        The row of the sheet's package table, 0-based.
    name : str, default "channel"
    ports : {2, 4}, default 2
        4: both modes of every block, so a run's through holds what the mode conversion gives back.

    Returns
    -------
    PackagedChannel

    Raises
    ------
    ValueError
        A sheet the channel cannot hold: a file that is not four ports, a board or a package of an unknown form.
    NotImplementedError
        A time-domain input, or a Bessel transmitter edge.
    """
    if par.file.td_input:
        raise NotImplementedError("a time-domain input has no network to cascade")
    if Path(files.thru).suffix.lower() != ".s4p":
        raise ValueError(f"{files.thru}: a channel path needs a .s4p file")
    order = par.file.port_order
    order = None if np.size(order) == 0 else fvec(order).astype(int) - 1
    thru = _file(par, files.thru, "", order, ports)
    order = np.asarray(thru.port_order_used) if order is None else order   # as the sheet's reader: the first file's order for all
    paths = [("fext", f) for f in files.fext] + [("next", f) for f in files.next]
    measured = [_file(par, f, f"_{i}", order, ports) for i, (_, f) in enumerate(paths, start=1)]
    IO.check_frequency_axes([n.measured_f_hz for n in (thru, *measured)], par.file.delta_f_hz, [str(files.thru), *(str(f) for _, f in paths)])
    through = _path(par, thru, "thru", "", ports, package_case)
    crosstalk = tuple(Crosstalk(_path(par, m, kind, f"_{i}", ports, package_case), kind)
                      for i, (m, (kind, _)) in enumerate(zip(measured, paths), start=1))
    source, load = _die_ports(par) if par.package.include else (None, None)
    rules = sheet_rules(par)
    return PackagedChannel(name, through, crosstalk, source, load, rules=rules, timebase=timebase, package_case=package_case,
                      rx_filter=_rx_filter(par), **_channel_settings(par, rules))


def _flat(networks) -> list:
    return [m for n in networks for m in (n.blocks if isinstance(n, NetworkGroup) else (n,))]


def _same_block(a, b) -> bool:
    """Whether two blocks are one, setting for setting, whatever they are called."""
    return a is b or (type(a) is type(b) and all(np.array_equal(getattr(a, f.name), getattr(b, f.name)) for f in fields(a)
                                                 if f.init and f.name not in ("name", "noise")))


def channel_differences(channel: PackagedChannel, par: Parameters) -> list[str]:
    """What a channel path holds that the sheet does not give.

    Parameters
    ----------
    channel : PackagedChannel
    par : Parameters

    Returns
    -------
    list of str
        One name per thing that differs, of a network of the path, a die, the filter or the rules. The measured file is the
        one thing a sheet does not name, so the file is not compared.
    """
    have = _flat(channel.through)
    file = next((n for n in have if isinstance(n, TouchstoneNetwork)), None)
    if file is None:
        return ["the path has no measured file"]
    want = _flat(_path(par, file, channel.kind, "", channel.ports, channel.package_case))
    if [type(n) for n in have] != [type(n) for n in want]:
        return [f"the networks of the path: {[n.name for n in have]}"]
    differs = [a.name for a, b in zip(have, want) if not _same_block(a, b)]
    source, load = _die_ports(par) if par.package.include else (None, None)
    for held, wanted, what in ((channel.source, source, "the Tx die"), (channel.load, load, "the Rx die")):
        if (held is None) != (wanted is None) or (held is not None and not _same_block(held, wanted)):
            differs.append(what)
    if channel.rx_filter != _rx_filter(par):
        differs.append("the receiver's filter")
    rules = sheet_rules(par)._replace(truncation_threshold=channel.rules.truncation_threshold,
                                          truncation_length_ui=channel.rules.truncation_length_ui)
    if channel.rules != rules:
        differs.append("the rules of its response")
    return differs


def _stage(f_z, f_p1, f_p2, g_dc) -> CtleStage:
    """A CTLE stage of a sheet, whose "no pole" is a huge number."""
    f_p2 = np.asarray(f_p2, dtype=float)
    return CtleStage(np.asarray(f_z, dtype=float), np.asarray(f_p1, dtype=float), np.where(f_p2 >= 1e90, np.inf, f_p2),
                     np.asarray(g_dc, dtype=float))


#: how a sheet's CTLE is discretized in its reference link: as the statistical engine applies it to the sampled responses (the
#: bilinear transform, :func:`~linkelf.engines.statistical.chain.ctle_filter`), so that the link walks as the sheet runs; a CTLE
#: block of a design takes the block's default (prewarped at f_b / 2)
SHEET_CTLE_DISCRETIZATION = "bilinear"


def _ctle_parts(par: Parameters) -> dict | None:
    """What a sheet's CTLE is built from, its stages by the sheet's type: ``{"main", "shelf", "shelf_index", "discretization"}``, the
    keywords of :class:`~linkelf.blocks.analog.Ctle` beside its name and grid. None: the sheet has no CTLE (INCLUDE_CTLE)."""
    if par.ctle.include != 1:
        return None
    main = _stage(vec(par.ctle.f_z_hz), vec(par.ctle.f_p1_hz), vec(par.ctle.f_p2_hz), vec(par.ctle.g_dc_db))
    kind, d = par.ctle.kind, SHEET_CTLE_DISCRETIZATION
    if kind == "CL93":
        return {"main": main, "shelf": None, "shelf_index": None, "discretization": d}
    if kind == "CL120d":
        return {"main": main, "shelf": _stage(vec(par.ctle.f_hp_hz), vec(par.ctle.f_hp_hz), np.inf, vec(par.ctle.g_dc2_db)), "shelf_index": 0,
                "discretization": d}
    if kind == "CL120e":
        return {"main": main, "shelf": _stage(vec(par.ctle.f_hp_z_hz), vec(par.ctle.f_hp_p_hz), np.inf, 0.0), "shelf_index": None,
                "discretization": d}
    raise ValueError(f"unknown CTLE type {kind}")


def _ctle(par: Parameters, timebase: TimeBase) -> Ctle | None:
    parts = _ctle_parts(par)
    return None if parts is None else Ctle("ctle", timebase, **parts)


def path_amplitudes(par: Parameters, row: int) -> dict:
    """A_v, A_fe and A_ne of a row of the sheet's package table, by kind of path: ``{"thru": ..., "fext": ..., "next": ...}``."""
    at = int(par.package.tx_die_row) - 1 if truth(par.package.worst_case_port_z) else row
    return {"thru": float(vec(par.tx.a_v)[at]), "fext": float(vec(par.tx.a_fe)[at]), "next": float(vec(par.tx.a_ne)[at])}


def _row_of(par: Parameters, package_case: int) -> int:
    return int(vec(par.package.case_select)[package_case - 1]) - 1


def neutral_phase(samples_per_ui: int) -> float:
    """The sampler's phase on a reference link before anything chose one: mid-UI of the first symbol, which no pulse has its cursor at.
    The reference link's sampler holds it after its transmitter's hold delay (``delay_samples``, half a UI with the sheet's jitter on
    the transmitter), as every builder places a sampler.

    Examples
    --------
    >>> neutral_phase(32)
    16.0
    """
    return samples_per_ui / 2


def reference_link(profile: Profile, channels: ChannelFiles, *, package_case: int = 1, ports: int = 2) -> Link:
    """The link a standard profile describes, on these channel files.

    The structure comes from the sheet: a transmitter, a :class:`~linkelf.blocks.channel.PackagedChannel` with one aggressor path per
    crosstalk file, joining at the CTLE or the sampler, the CTLE of the sheet's type, a sampler, an Rx FFE if the sheet has one, and
    a DFE. A setting a search would choose is left at a neutral value: :func:`to_time_domain_settings` gives those.

    Parameters
    ----------
    profile : Profile
        A standard profile (:func:`~linkelf.profiles.catalog.catalog_profile`): it holds a whole sheet.
    channels : ChannelFiles
    package_case : int, default 1
        Which of the run's package cases, counted from 1: an entry of the sheet's ``z_p select``.
    ports : {2, 4}, default 2
        As :func:`packaged_channel`.

    Returns
    -------
    Link
        Its blocks carry the sheet's values, so :func:`~linkelf.system.config.configure` with the same profile finds no conflict.

    Raises
    ------
    ValueError
        As :func:`packaged_channel`, and crosstalk files on a sheet that calibrates a receiver: its second file is a noise path.
    NotImplementedError
        As :func:`packaged_channel`.

    Notes
    -----
    The transmitters hold A_v, A_fe and A_ne, as the mapping table says, and the channel's paths are unit-amplitude. The through
    path's transmitter holds the sheet's jitter, sigma_RJ and A_DD (Table 93A-1), as the standard's per-symbol term:
    ``jitter_mode="pulse"`` at ``jitter_point="symbol"``, each symbol's whole pulse, Tx FFE included, moved by its own offset, which is
    what Equation (93A-28)'s slope term takes. A time-domain run of the link and a walk of it alone take it from the block; a run
    given the sheet's parameters takes it through the annex's term instead, never both. The crosstalk paths' transmitters hold none,
    as the annex models jitter on the through path only.

    Their levels are equally spaced whatever the sheet's R_LM: R_LM is the factor 802.3 93A.1.6 c) puts on A_s, which
    the sheet's run takes from the sheet (:func:`~linkelf.system.lower.lower`, as a walk given the sheet's parameters does), not a
    level table; a time-domain run of the link, and a walk of it alone, take the equal levels.
    """
    par = sheet_parameters(profile)
    if (truth(par.calibration.rx) or truth(par.calibration.psd)) and (channels.fext or channels.next):
        raise ValueError("a sheet that calibrates a receiver has one signal path: its other file is a noise path, not crosstalk")
    timebase = _sheet_timebase(par)
    row = _row_of(par, package_case)
    channel = packaged_channel(par, channels, timebase, package_case=row, ports=ports)
    held = _reference_blocks(par, row)
    link = Link.chain(held["transmitter"], channel, *(held[k] for k in ("CTLE", "sampler", "Rx FFE", "DFE") if held[k] is not None))

    def lead(i, kind):
        return list(_crosstalk_lead(par, row, i, kind))

    return channel.add_crosstalk(link, lead, "ctle" if held["CTLE"] is not None else "sampler")


def _sheet_timebase(par: Parameters) -> TimeBase:
    """The time grid of a sheet's reference link: its unit interval and its samples per UI (M).

    Examples
    --------
    >>> par = Parameters()
    >>> par.signal.ui_s, par.signal.samples_per_ui = 1e-10, 8.0
    >>> _sheet_timebase(par)
    TimeBase(ui_s=1e-10, samples_per_ui=8)
    """
    return TimeBase(ui_s=float(par.signal.ui_s), samples_per_ui=int(par.signal.samples_per_ui))


def _reference_blocks(par: Parameters, row: int = 0, *, ctle_parts: bool = False) -> dict:
    """The blocks a sheet's reference link holds on its through path beside its channel, by place, as :func:`reference_link` builds
    them.

    Parameters
    ----------
    par : Parameters
        The sheet's, with what follows from them (:func:`sheet_parameters`, or the parameters
        :func:`~linkelf.system.lower.lower` made from a link).
    row : int, default 0
        The row of the sheet's package table, 0-based: its amplitude A_v.
    ctle_parts : bool, default False
        True: the CTLE as what it is built from (``_ctle_parts``), not built, so that tables of other lengths are compared, not refused.

    Returns
    -------
    dict
        ``{"transmitter", "CTLE", "sampler", "Rx FFE", "DFE"}``: each block at its neutral settings, the CTLE None when the sheet has
        none (INCLUDE_CTLE), the Rx FFE None when it has none.
    """
    m, n_levels = int(par.signal.samples_per_ui), int(par.signal.n_levels)
    timebase = _sheet_timebase(par)
    rxffe = None
    if truth(par.ffe.use):
        cursor = int(par.ffe.cmx)
        rxffe = SymbolFFE("rxffe", np.eye(cursor + int(par.ffe.cpx) + 1)[cursor], timebase, cursor=cursor)
    jitter = dict(jitter_rj_ui=float(par.noise.sigma_rj_ui or 0.0), jitter_dd_ui=float(par.noise.a_dd_ui or 0.0))
    tx = PamTransmitter("tx", timebase, n_levels=n_levels, amplitude_v=path_amplitudes(par, row)["thru"], jitter_mode="pulse",
                        jitter_point="symbol", **jitter)
    return {"transmitter": tx, "CTLE": _ctle_parts(par) if ctle_parts else _ctle(par, timebase),
            "sampler": Sampler("sampler", timebase, phase_samples=neutral_phase(m) + tx.delay_samples), "Rx FFE": rxffe,
            "DFE": DecisionFeedback("dfe", pam_levels(n_levels), timebase, taps=())}


def _crosstalk_lead(par: Parameters, row: int, i: int, kind: str) -> tuple:
    """What a sheet's reference link puts ahead of crosstalk path ``i``'s channel, as :func:`reference_link` builds it: its transmitter at
    the path's amplitude (A_fe or A_ne of package table row ``row``) and the delay a search sets, at 0.

    Returns
    -------
    tuple
        ``(PamTransmitter, SampleDelay)``, named ``tx_<i>`` and ``delay_<i>``.
    """
    timebase = _sheet_timebase(par)
    return (PamTransmitter(f"tx_{i}", timebase, n_levels=int(par.signal.n_levels), amplitude_v=path_amplitudes(par, row)[kind]),
            SampleDelay(f"delay_{i}", 0, timebase))


@dataclass(frozen=True)
class ChosenSettings:
    """What a search chose, in its own terms: indices into the sheet's tables, and instants of its pulse.

    Attributes
    ----------
    tx_ffe : numpy.ndarray
        The Tx FFE taps.
    tx_cursor : int
        Which of them is the cursor, 0-based.
    ctle_index, shelf_index : int or None
        Of the CTLE's tables, 0-based. None: no CTLE, or no shelf of its own.
    sample : int
        The sampling instant, 0-based, in samples of the pulse.
    rx_ffe : numpy.ndarray or None
    cancelled : numpy.ndarray
        The cursor h0, then the cursors the DFE takes away, in volts.
    xt_phases : tuple of int
        Each crosstalk path's sampling phase, in samples, in the order of the channel's paths.
    fraction : float
        Where the sampling instant lies between grid samples, in samples after ``sample`` (the search's); 0 on the
        grid.
    """
    tx_ffe: np.ndarray
    tx_cursor: int
    ctle_index: int | None
    shelf_index: int | None
    sample: int
    rx_ffe: np.ndarray | None
    cancelled: np.ndarray
    xt_phases: tuple = ()
    fraction: float = 0.0


def chosen_settings(fom, pulse, par: Parameters, xt_phases=()) -> ChosenSettings:
    """The record a statistical search keeps of its best candidate, as :class:`ChosenSettings`.

    Parameters
    ----------
    fom : mapping
        The search's best candidate.
    pulse : array_like
        The equalized through pulse at those settings.
    par : Parameters
    xt_phases : sequence of int, optional

    Returns
    -------
    ChosenSettings
    """
    from linkelf.engines.statistical import noise as SN

    sample = int(fom.t_s) - 1
    ctle = int(fom.ctle) - 1 if par.ctle.include == 1 else None
    shelf = int(fom.get("best_G_high_pass", 1)) - 1 if ctle is not None and par.ctle.kind == "CL120d" else None
    return ChosenSettings(np.atleast_1d(np.asarray(fom.txffe, dtype=float)), int(fom.cur) - 1, ctle, shelf, sample,
                          vec(fom.RxFFE) if truth(par.ffe.use) else None,
                          np.asarray(SN.cancelled_cursors(fvec(pulse), sample, int(par.signal.samples_per_ui), par), dtype=float),
                          tuple(int(x) for x in xt_phases), float(fom.get("ts_fraction", 0.0)))


def chosen_of_record(rec, *, aggressors: bool = True) -> ChosenSettings:
    """What a :class:`~linkelf.engines.statistical.records.CaseRecord` holds of a package case's choice, as :class:`ChosenSettings`.

    Parameters
    ----------
    rec : CaseRecord
    aggressors : bool, default True
        False: leave out the crosstalk paths' phases, for a link that has none.

    Returns
    -------
    ChosenSettings
    """
    s = rec.setting
    h0 = float(rec.thru["eq_pulse"][s.cursor_sample - 1])
    return ChosenSettings(s.tx_ffe, s.tx_cursor_index - 1, None if s.ctle_index is None else s.ctle_index - 1,
                          None if s.ctle_lf_index is None else s.ctle_lf_index - 1, s.cursor_sample - 1, s.rx_ffe if s.rx_ffe.size else None,
                          np.r_[h0, s.dfe_cancelled_v], s.aggressor_phases if aggressors else (), s.ts_fraction)


def _first(link: Link, kind) -> str | None:
    return next((n for n in link.through if isinstance(link.blocks[n], kind)), None)


def to_time_domain_settings(best: ChosenSettings, link: Link) -> dict:
    """A search's choice as settings of a link: what a time-domain run needs that a search does not say in its terms.

    The sampler's phase counts from the start of the run, so it holds the Tx FFE's cursor and the delay of the jittered hold, and the
    instant's fraction between grid samples where the search resolved one (``best.fraction``): a phase between grid
    samples, which a walk reads as the search does and a time-domain sampler interpolates. A DFE slices at the levels the cursor gives.
    An aggressor runs from its own symbols, so a delay puts it at the phase the search read it at from the instant's grid sample, with
    the cursor's delay when its path has no Tx FFE, and the through transmitter's hold delay less the aggressor's own (each
    transmitter holds its own, with its jitter or without); in a time-domain run the one sampler takes it the
    fraction later too.

    Parameters
    ----------
    best : ChosenSettings
    link : Link
        Read for its structure and the Tx's delay, so give it the jitter it will run with.

    Returns
    -------
    dict
        Keys ``"block.knob"``, for :meth:`Link.with_settings <linkelf.blocks.link.Link.with_settings>`.

    Raises
    ------
    ValueError
        The link has other crosstalk paths than the choice.
    """
    tx = link.blocks[link.through[0]]
    m = tx.timebase.samples_per_ui
    if link.aggressors and len(link.aggressors) != len(best.xt_phases):
        raise ValueError(f"the link has {len(link.aggressors)} crosstalk paths and the choice {len(best.xt_phases)}")
    out = {f"{tx.name}.ffe_taps": best.tx_ffe}
    ctle = _first(link, Ctle)
    if ctle is not None:
        out[f"{ctle}.index"] = best.ctle_index
        if best.shelf_index is not None:
            out[f"{ctle}.shelf_index"] = best.shelf_index
    whole = best.sample + best.tx_cursor * m + tx.delay_samples
    out[f"{_first(link, Sampler)}.phase_samples"] = whole + best.fraction if best.fraction else whole     # exact: see INSTANT_STEP
    ffe = _first(link, SymbolFFE)
    if ffe is not None:
        out[f"{ffe}.taps"] = best.rx_ffe
    h0 = float(best.cancelled[0])
    dfe = _first(link, DecisionFeedback)
    out[f"{dfe}.levels_v"] = h0 * pam_levels(tx.n_levels)
    out[f"{dfe}.taps"] = tuple(best.cancelled[1:] / h0)
    for path, phase in zip(link.aggressors, best.xt_phases):
        if path.kind == "fext":
            out[f"{path.blocks[0]}.ffe_taps"] = best.tx_ffe
        delay = next(n for n in path.blocks if isinstance(link.blocks[n], SampleDelay))
        # the victim's hold delays its instant and the aggressor's own hold its pulse (every transmitter holds one)
        own = int(getattr(link.blocks[path.blocks[0]], "delay_samples", 0))
        out[f"{delay}.n"] = (best.sample - phase + tx.delay_samples - own) % m + (best.tx_cursor * m if path.kind != "fext" else 0)
    return out


def package_case_settings(profile: Profile, link: Link, package_case: int) -> Mapping[str, object]:
    """One package case of a run, as settings: each channel path's package and each transmitter's amplitude.

    Parameters
    ----------
    profile : Profile
    link : Link
    package_case : int
        Counted from 1, as in :func:`reference_link`.

    Returns
    -------
    dict
        Keys ``"block.knob"``, for :meth:`Link.with_settings <linkelf.blocks.link.Link.with_settings>`.
    """
    return _case_settings(sheet_parameters(profile), link, package_case)


def _case_settings(par: Parameters, link: Link, package_case: int) -> dict:
    row = _row_of(par, package_case)
    amplitude = path_amplitudes(par, row)
    out = {f"{n}.package_case": row for n, b in link.blocks.items() if isinstance(b, PackagedChannel)}
    out[f"{link.through[0]}.amplitude_v"] = amplitude["thru"]
    out.update({f"{path.blocks[0]}.amplitude_v": amplitude[path.kind] for path in link.aggressors})
    return out


def package_scenarios(par: Parameters, link: Link) -> tuple[Scenario, ...]:
    """A sheet's package cases, as the scenarios of its link's setting space.

    Parameters
    ----------
    par : Parameters
    link : Link

    Returns
    -------
    tuple of Scenario
        In the sheet's order, each with :func:`package_case_settings`'s settings.
    """
    return tuple(Scenario(f"package case {k}", _case_settings(par, link, k)) for k in range(1, vec(par.package.case_select).size + 1))
