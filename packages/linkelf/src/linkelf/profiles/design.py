"""Design profiles: a circuit's own values, limits and noise sources.

A design profile (kind ``"design"``) holds what a particular circuit is or allows: values (ADC bits,
a fixed equalizer setting), limits (the tap or gain ranges it can reach) and the noise it declares where
it physically is (:mod:`linkelf.core.noise.declarations` declarations, for example from
:func:`linkelf.profiles.noise.physical_noise` and :func:`~linkelf.profiles.noise.clock_jitter`). It
is applied on top of a standard profile with :meth:`~linkelf.profiles.base.Profile.apply`: values are
replaced, limits combine to their overlap, and limits that do not overlap raise
:class:`~linkelf.profiles.base.ProfileConflict`.

Names: a value or limit meant for the statistical engine uses the COM sheet's name (``N_qb`` for the
ADC bits, ``g_DC`` for the CTLE DC gain, ``c(-1)`` for a Tx FFE tap), so that it replaces the sheet's
entry (:func:`~linkelf.system.reference.sheet_cells`); configure lists the names nothing took in its
record. Noise declarations are the ``noise`` parameter, which configure places when it is given no
other noise.

**The ADC's range and the VGA** are one physical chain, VGA gain then ADC of full
scale +-F, with two independent settings. These names are not COM sheet names;
:func:`adc_chain_from_profile` reads them:

- ``adc_full_scale_v``: the ADC's full scale F in volts at its input, which sets the range and the LSB.
  Absent: the range comes from the clip rule, redone per candidate, the default.
- ``adc_clip_backoff_db``: where the input saturates, at F 10^(-backoff / 20), at or below the full scale.
  Absent or 0: at the full scale. It needs ``adc_full_scale_v``, the level it backs off from.
- ``vga_gain_db``: the VGA's gain in dB, with ``adc_full_scale_v``. A number: given, so the clip level is
  fixed and the per-candidate clip search is skipped. ``"solved"``: the rule's level is put on the ADC's clip
  level per candidate, an ideal VGA, which reproduces the rule at any F. Absent: 0 dB, no VGA.
- ``vga_gain_min_db``, ``vga_gain_max_db``, ``vga_gain_step_db``: the VGA's knobs (a requested or solved
  gain is limited and rounded).
- ``adc_clipping``: ``"off"`` (the default): the range only sets the LSB. ``"tail"``: the saturation error
  at the clip level is added as a noise source (:mod:`linkelf.engines.statistical.noise`).

The same ``adc_full_scale_v`` and ``adc_clip_backoff_db`` apply in the time-domain engine: an
:class:`~linkelf.blocks.receiver.AdcQuantizer` built with other values, or a
:class:`~linkelf.blocks.gain.Vga` at another gain, is refused. ``adc_clip_v``, the former name, is refused too: left alone it would be an unknown parameter that nothing reads.

**Floating banks** are design parameters of the blocks, and no profile selects them.
A profile holds at most these, which are not COM sheet names, and :func:`check_bank_limits` reads them:

- ``tx_ffe_floating_banks``, ``rx_ffe_floating_banks``, ``dfe_floating_banks``: a tuple of ``(start, length)``, what
  that block holds. As for ``adc_clip_v`` the block stays the one place the setting acts: a run refuses a block
  built with other banks. Absent: the block's own, ``()`` being none.
- the sheet's limits ``N_bg``, ``N_bf`` and ``N_f``, or per block with a ``tx_ffe_``, ``rx_ffe_`` or ``dfe_`` prefix: how
  many banks, how long, how far out; and on the Rx FFE ``N_max`` (or ``rx_ffe_N_max``), the highest tap index of
  IEEE P802.3dj D3.3 178A.1.8.1 (a draft), counted from the earliest pre-cursor tap. A setting outside them raises
  :class:`~linkelf.profiles.base.ProfileConflict`, and the optimization engine varies the banks inside them.

The statistical engine does not read these: a run records them as not used, and its search finds its own positions.

**Network sections' truncation**. The impulse response of a section is cut by a threshold and a length
limit in UI, whichever is shorter. Both are profile values with defaults by the profile's kind
(:func:`section_rules`), under names that are not COM sheet names, since a design's tighter threshold is not a change to
the statistical engine's channel: ``section_truncation_threshold`` and ``section_truncation_length_ui``, None for no limit.

**The anchored tap**. A Live FFE under a Mueller-Mueller CDR holds one tap, so the phase has a lock
point. Which one is a fixed index, ``ffe_anchor_tap``, counted from the FFE's cursor since a profile does not hold the
cursor: -1, the default, is the tap before it, and None anchors nothing (:func:`ffe_anchor_from_profile`). It is a value, not
a choice: a criterion for it belongs to the optimization engine later, and a block given its own ``anchor_taps`` keeps them.

**Tap limits**. An adaptation loop's solve is a plain MMSE, checked against the profile's limits with
nothing moved. :func:`tap_limits_from_profile` reads them from the COM sheet's names, so a standard's limits are checked as
they stand and a design's narrow them: ``ffe_pre_tap1_max``, ``ffe_post_tap1_max``, ``ffe_tapn_max`` on the Rx FFE, relative
to its cursor tap, ``b_max(1)``, ``b_min(1)``, ``b_max(2..N_b)``, ``b_min(2..N_b)`` on the DFE, relative to the slicer's
level, and ``bmaxg`` on the taps of a floating bank of either.

**A design's CTLE at its circuit level**. The package's design profiles state their CTLE
at its system level, the response per setting (``f_z``, ``f_p1``, ``f_p2``, ``g_DC``), and hold beside it the rows its builder
reads to derive a circuit from that response and its loading, the second step of the flow:

- ``ctle_topology``: None, the system level alone (the response runs, as before); ``"source_degenerated"``, a
  :class:`~linkelf.core.signal.analog.ctle_circuit.SourceDegeneratedCtle` derived from the response and ``ctle_loading_c_f``
  (:meth:`Ctle.with_circuit <linkelf.blocks.analog.Ctle.with_circuit>`), its noise and, with a tail current, its large-signal law
  running from the circuit;
- ``ctle_loading_c_f``: the capacitance at the CTLE's output node, F (what it drives, with its own wiring);
- ``ctle_v_star_v``, ``ctle_gamma``, ``ctle_f_t_hz``: the input devices' V* = I_T / g_m (None: no tail current; 0.3 V,
  which holds the CTLE's input in range by the TIA's AGC, a later step), channel noise coefficient and transit
  frequency, plain numbers (no process node);
- ``ctle_circuit_noise``, ``ctle_circuit_compression``: the block's two switches;
- ``ctle_device_table``, ``rx_device_table``, ``rx_temperature_k``: the device table the CTLE's input devices are
  read from (:mod:`linkelf.devices`: a shipped table's name or a file's path), its own over the receive side's, and the side's
  temperature. A design names its receive side's table (``example_finfet`` by default, the micro-ring design its
  own tables); with none named the CTLE reads ``ctle_gamma`` and ``ctle_f_t_hz`` as before (with C_dd / C_gg 1 and the 1.0 V
  supply the circuit took). At ``ctle_topology`` None no circuit reads a table, so the table a design names moves nothing there.

Their device values are illustrative, to be set from a design's own data. :func:`_ctle_circuit_rows` gives each design the
same rows with its own loading.

:func:`illustrative_design` is an example only: its numbers are made up for the documentation and the
tests and describe no real circuit.
"""

from __future__ import annotations

from dataclasses import replace
from typing import Iterable, Mapping

import numpy as np

from linkelf.core.signal.dsp.taps import TapLimits, TapRules, normalize_banks, tap_limits
from linkelf.core.signal.analog.network import ResponseRules
from linkelf.core.signal.analog.vga import ADC_CLIPPING
from linkelf.core.signal.ams.adc import AdcChain
from linkelf.profiles.base import Parameter, ProcedureOverride, Profile, ProfileConflict
from linkelf.profiles.standard import NOISE_SETS, _numbers

__all__ = ["design_profile", "illustrative_design", "ADC_CHAIN_NAMES", "adc_chain_from_profile", "BANK_BLOCKS",
           "bank_setting", "check_bank_limits", "check_profile_banks", "TAP_LIMIT_NAMES", "tap_rules_from_profile", "tap_limits_from_profile",
           "FFE_ANCHOR_TAP", "ffe_anchor_from_profile", "SECTION_RULE_NAMES", "SECTION_DEFAULTS", "section_rules"]

#: the profile parameters of the ADC's range and the VGA
ADC_CHAIN_NAMES = ("adc_full_scale_v", "adc_clip_backoff_db", "vga_gain_db", "vga_gain_min_db", "vga_gain_max_db",
                   "vga_gain_step_db", "adc_clipping")

#: the blocks that hold floating banks, as a profile names them
BANK_BLOCKS = ("tx_ffe", "rx_ffe", "dfe")

#: the profile parameters of a network section's truncation
SECTION_RULE_NAMES = ("section_truncation_threshold", "section_truncation_length_ui")

#: threshold and length limit in UI by the profile's kind: a standard stays at a COM sheet's default, a
#: design keeps the slow tail and bounds the run
SECTION_DEFAULTS = {"standard": (1e-3, None), "design": (1e-5, 4096.0)}

#: the FFE tap anchored by default, counted from its cursor: the one before it
FFE_ANCHOR_TAP = -1

#: the topologies a design's CTLE may name in ``ctle_topology`` (module notes), None its system level alone
_CTLE_TOPOLOGIES = (None, "source_degenerated")


def _ctle_circuit_rows(f_p2_hz: float, *, compression: bool = True, noise: bool = True, rx_table: str | None = "example_finfet",
                       ctle_table: str | None = None) -> dict:
    """The rows of a design's CTLE at its circuit level (module notes), ``{name: (value, unit, why)}``: the system level by default
    (``ctle_topology`` None), the loading the one a 50 ohm drain resistor puts the second pole ``f_p2_hz`` on, 1 / (2 pi 50 ohm
    f_p2), before the devices' own capacitance joins it (the proposal), and the device values illustrative.

    Examples
    --------
    >>> r = _ctle_circuit_rows(53.125e9)
    >>> r["ctle_topology"][0], round(r["ctle_loading_c_f"][0] * 1e15, 3), r["ctle_v_star_v"][0], r["ctle_circuit_compression"][0]
    (None, 59.917, 0.3, True)
    """
    why = "illustrative (V* 0.3 V)"
    return {
        "ctle_topology": (None, "", "the CTLE's circuit: None, its stated response alone (its system "
                                    "level); 'source_degenerated', a source-degenerated pair derived from that response and "
                                    "ctle_loading_c_f, its noise and, with a tail current, its large-signal law run from the circuit"),
        "ctle_loading_c_f": (1.0 / (2 * np.pi * 50.0 * float(f_p2_hz)), "F",
                             f"{why}: the capacitance at the CTLE's output node, its wiring and what it drives, the one with which a "
                             "50 ohm drain resistor puts the second pole at f_p2 before the devices' own capacitance joins it (the"
                             " proposal)"),
        "ctle_v_star_v": (0.3, "V", f"{why}: the input devices' V* = I_T / g_m, so the tail current is g_m V* and the output swing "
                                    "V* f_p1 / f_z at every setting (0.3 V, the signal at the CTLE's input held in "
                                    "range by the TIA's AGC, a later step); None, no tail current (no large-signal law)"),
        "ctle_gamma": (2.0 / 3.0, "", f"{why}: the input devices' channel noise coefficient, read where no device table is named "
                                      "(rx_device_table and ctle_device_table None)"),
        "ctle_f_t_hz": (300e9, "Hz", f"{why}: the input devices' transit frequency, w_T = 2 pi f_T, whose capacitance g_m / w_T joins "
                                     "the loading; a response whose gain-bandwidth reaches it is refused (a plain "
                                     "number, no process node); read where no device table is named"),
        "ctle_device_table": (ctle_table, "", "the device table the CTLE's input devices are read from, a shipped "
                                              "table's name or a table file's path, over rx_device_table; None: the receive side's"),
        "rx_device_table": (rx_table, "", "the receive side's device table, a shipped table's name or a table file's "
                                          "path, read by every circuit of the receiver die that names none of its own ("
                                          "a design names one; the CTLE at its system level reads none); None: each circuit's own "
                                          "device rows (ctle_gamma and ctle_f_t_hz for the CTLE)"),
        "rx_temperature_k": (None, "K", "the receive side's circuits' temperature; None: its device table's provenance "
                                        "temperature, else 300 K"),
        "ctle_circuit_noise": (bool(noise), "", "the circuit's own noise runs (the block's circuit_noise)"
                               + ("" if noise else "; off: the design states its receiver's noise at the CTLE's input already, which "
                                                   "the circuit's own would count twice (the warning)")),
        "ctle_circuit_compression": (bool(compression), "", "the circuit's large-signal law runs (the block's circuit_compression)"
                                     + ("" if compression else "; off: the design's search and figure are the statistical "
                                                               "engine's, which refuses a CTLE that compresses")),
    }


#: the COM sheet's names of the receiver's tap limits
TAP_LIMIT_NAMES = ("ffe_pre_tap1_max", "ffe_post_tap1_max", "ffe_tapn_max", "b_max(1)", "b_min(1)", "b_max(2..N_b)",
                   "b_min(2..N_b)", "bmaxg")


def design_profile(name: str, *, values: Mapping[str, object] | None = None,
                   limits: Mapping[str, tuple[float, float]] | None = None, noise: Iterable = (),
                   noise_set: str | None = None, procedures: Iterable[ProcedureOverride] = (),
                   source: str = "", builder: str = "") -> Profile:
    """A design profile.

    Parameters
    ----------
    name : str
    values : mapping, optional
        ``{name: value}`` or ``{name: (value, unit, source)}``; a bare value takes ``source``. Bank settings are
        among them (:func:`bank_setting`), sorted here and checked against the limits given here; a tuple of
        three banks is three banks, not a value with its unit and source.
    limits : mapping, optional
        ``{name: (low, high)}``, closed ranges.
    noise : iterable of NoiseDeclaration, optional
        The circuit's noise sources, kept as the ``noise`` parameter.
    noise_set : {"standard", "physical"}, optional
        Default ``"physical"`` when ``noise`` is given, else not set (the standard's choice stays).
    procedures : iterable of ProcedureOverride
    source : str
        Source of the bare values (a datasheet, a design review).
    builder : str, optional
        The builder of a design built by code (:attr:`Profile.builder <linkelf.profiles.base.Profile.builder>`), by name.

    Returns
    -------
    Profile
        kind ``"design"``.

    Raises
    ------
    ProfileConflict
        Bank settings that are not valid, or outside the limits given here (:func:`check_bank_limits`).

    Examples
    --------
    >>> d = design_profile("rx-a", values={"N_qb": (6, "bit", "ADC datasheet rev B")}, limits={"g_DC": (-12, 0)})
    >>> d.kind, d.value("N_qb"), d.parameters["N_qb"].unit, d.limits["g_DC"]
    ('design', 6, 'bit', (-12.0, 0.0))

    A setting outside its own limits is refused:

    >>> design_profile("rx-b", values={"dfe_floating_banks": ((8, 3), (20, 3))}, limits={"N_bg": (0, 1)})
    Traceback (most recent call last):
    linkelf.profiles.base.ProfileConflict: rx-b: dfe holds 2 floating banks, outside N_bg 0..1
    """
    params: dict[str, Parameter] = {}
    for key, v in (values or {}).items():
        banks = key in (f"{b}_floating_banks" for b in BANK_BLOCKS)
        if isinstance(v, tuple) and len(v) == 3 and (not banks or isinstance(v[1], str)):
            params[key] = Parameter(key, v[0], str(v[1]), str(v[2]))
        else:
            params[key] = Parameter(key, v, "", source)
    lims = {}
    for key, (lo, hi) in (limits or {}).items():
        lo, hi = float(lo), float(hi)
        if lo > hi:
            raise ValueError(f"limit {key}: low {lo} above high {hi}")
        lims[key] = (lo, hi)
    noise = tuple(noise)
    if noise:
        params["noise"] = Parameter("noise", noise, "", source or name)
    if noise_set is None and noise:
        noise_set = "physical"
    if noise_set is not None:
        if noise_set not in NOISE_SETS:
            raise ValueError(f"noise_set must be one of {NOISE_SETS}, not {noise_set!r}")
        params["noise_set"] = Parameter("noise_set", noise_set, "", source or name)
    _normalized(params, name)
    out = Profile(name, "design", params, lims, tuple(procedures), builder=str(builder))
    check_profile_banks(out)
    return out


def adc_chain_from_profile(profile: Profile) -> AdcChain | None:
    """The ADC's range and the VGA a profile sets, or None when it sets nothing that differs from the rule.

    Parameters
    ----------
    profile : Profile

    Returns
    -------
    AdcChain or None
        None: the engine's plain path, the rule with clipping off, bit for bit as without the names.

    Raises
    ------
    ProfileConflict
        A gain or a clip backoff without a full scale (neither means anything without a range), VGA knobs
        without a gain, an unknown ``adc_clipping``, a full scale that is not positive, a negative backoff
        (the clip level is at or below the full scale), or the old name ``adc_clip_v``.

    Examples
    --------
    >>> adc_chain_from_profile(design_profile("a", values={"N_qb": 6})) is None
    True
    >>> c = adc_chain_from_profile(design_profile("b", values={"adc_full_scale_v": 0.4, "vga_gain_db": "solved"}))
    >>> c.full_scale_v, c.solved, c.source, c.clipping
    (0.4, True, 'rule', 'off')
    >>> c = adc_chain_from_profile(design_profile("c", values={"adc_full_scale_v": 0.4, "vga_gain_db": 6.0}))
    >>> c.gain_db, c.source
    (6.0, 'given')
    >>> adc_chain_from_profile(design_profile("d", values={"adc_clipping": "tail"})).clipping
    'tail'
    >>> adc_chain_from_profile(design_profile("e", values={"adc_full_scale_v": 0.4, "adc_clip_backoff_db": 3.0})).clip_backoff_db
    3.0
    """
    get = lambda name: profile.value(name) if name in profile.parameters else None  # noqa: E731
    if "adc_clip_v" in profile.parameters:
        raise ProfileConflict(f"{profile.name}: adc_clip_v is now adc_full_scale_v")
    if not any(name in profile.parameters for name in ADC_CHAIN_NAMES):
        return None
    clipping = str(get("adc_clipping") or "off")
    if clipping not in ADC_CLIPPING:
        raise ProfileConflict(f"{profile.name}: adc_clipping must be one of {ADC_CLIPPING}, not {clipping!r}")
    full, gain = get("adc_full_scale_v"), get("vga_gain_db")
    knobs = {k: get(f"vga_gain_{k}_db") for k in ("min", "max", "step") if get(f"vga_gain_{k}_db") is not None}
    backoff = float(get("adc_clip_backoff_db") or 0.0)
    if not backoff >= 0:
        raise ProfileConflict(f"{profile.name}: adc_clip_backoff_db must be at least 0, the clip level is at or below "
                              "the full scale")
    if full is None:
        if gain is not None or knobs:
            raise ProfileConflict(f"{profile.name}: a VGA gain needs the ADC's full scale adc_full_scale_v")
        if backoff:
            raise ProfileConflict(f"{profile.name}: a clip backoff needs the ADC's full scale adc_full_scale_v")
        return None if clipping == "off" else AdcChain(None, clipping=clipping)
    if not float(full) > 0:
        raise ProfileConflict(f"{profile.name}: adc_full_scale_v must be positive")
    if gain is None and knobs:
        raise ProfileConflict(f"{profile.name}: VGA limits need vga_gain_db (a number, or 'solved')")
    solved = isinstance(gain, str)
    if solved and gain != "solved":
        raise ProfileConflict(f"{profile.name}: vga_gain_db must be a number or 'solved', not {gain!r}")
    return AdcChain(float(full), 0.0 if solved or gain is None else float(gain), float(knobs.get("min", -np.inf)),
                    float(knobs.get("max", np.inf)), float(knobs.get("step", 0.0)), clipping, solved, backoff)


def _normalized(params: dict, name: str) -> None:
    """The bank settings in ``params`` sorted and checked."""
    for block in BANK_BLOCKS:
        key = f"{block}_floating_banks"
        if key in params:
            try:
                params[key] = replace(params[key], value=normalize_banks(params[key].value))
            except ValueError as e:
                raise ProfileConflict(f"{name}: {key}: {e}") from e


def bank_setting(profile: Profile, block: str) -> tuple | None:
    """The floating banks a profile gives a block, or None when it gives none.

    Parameters
    ----------
    profile : Profile
    block : {"tx_ffe", "rx_ffe", "dfe"}

    Returns
    -------
    tuple of (int, int) or None
        Sorted, each ``(start, length)``. ``()`` is a setting too: no banks on this block.

    Raises
    ------
    ProfileConflict
        Banks that are not valid (:func:`~linkelf.core.signal.dsp.taps.normalize_banks`).

    Examples
    --------
    >>> bank_setting(design_profile("a", values={"dfe_floating_banks": ((40, 3), (20, 3))}), "dfe")
    ((20, 3), (40, 3))
    >>> bank_setting(design_profile("b"), "dfe") is None
    True
    """
    key = f"{block}_floating_banks"
    if key not in profile.parameters:
        return None
    params = {key: profile.parameters[key]}
    _normalized(params, profile.name)
    return params[key].value


def _bank_range(profile: Profile, block: str, kind: str) -> tuple[float, float]:
    """The closed range of ``kind`` on ``block``: the tightest of its names. A value is the largest allowed."""
    lo, hi = -np.inf, np.inf
    for name in (f"{block}_{kind}", *(() if block == "tx_ffe" else (kind,))):
        if name in profile.parameters:
            a = _numbers(profile.value(name))
            if a is not None and a.size:
                hi = min(hi, float(np.max(a)))
        if name in profile.limits:
            lo, hi = max(lo, profile.limits[name][0]), min(hi, profile.limits[name][1])
    return lo, hi


def check_bank_limits(profile: Profile, block: str, banks, *, cursor: int | None = None) -> None:
    """Banks against the limits a profile carries, if it carries any: how many, how long, how far out.

    Parameters
    ----------
    profile : Profile
    block : {"tx_ffe", "rx_ffe", "dfe"}
    banks : iterable of (int, int)
        ``(start, length)``, ``start`` an index into the block's taps. None to check: nothing to check.
    cursor : int, optional
        The Rx FFE's cursor tap, what its reach counts from. Without it an Rx FFE's reach is not checked. The
        DFE needs none, as tap j is post-cursor j + 1, and neither does the Tx FFE, which has no cursor field:
        its reach counts from tap 0.

    Raises
    ------
    ProfileConflict
        A count, a length or a reach outside its limits.

    Notes
    -----
    The limits are the sheet's ``N_bg``, ``N_bf`` and ``N_f``, under those names for both blocks of the receiver, or
    per block, ``dfe_N_bg``, ``rx_ffe_N_f``, ``tx_ffe_N_bf``. A sheet has no banks on the Tx FFE, so only the
    ``tx_ffe_`` names bound it. All are read as limits on what a block holds, not as settings. A parameter is
    the largest allowed, an entry of ``limits`` a closed range, and where several apply the tightest holds.

    ``N_f`` is the span of 802.3ck Table 93A-1: the largest post-cursor a bank may reach, by 93A.1.6.1 a) on the
    DFE, and read the same way on the Rx FFE, so a block's reach is the same number in both. On the Rx FFE that is
    what IEEE P802.3dj D3.3 178A.1.8.1 (a draft) bounds: its highest allowed tap index N_max counts from the earliest
    pre-cursor tap (index 1), so with d_w pre-cursor taps the latest post-cursor a floating tap may take is
    N_max - d_w - 1, which is what the draft's config sheets hold as ``N_f`` (Table 178-15: N_max = 87, d_w = 6,
    footnote b: post-cursor 80). A profile may also name ``N_max`` (or ``rx_ffe_N_max``) on the Rx FFE: a bank's last
    tap, counted from the block's first tap (the earliest pre-cursor) as index 1, is at most N_max. The two agree for
    the reference receiver's d_w and differ for a block with another number of pre-cursor taps; where both are given,
    both hold. ``N_bf`` is a bank's exact length in the statistical engine's search and only the longest allowed here,
    since a block may hold a shorter bank.

    Nothing here selects a bank: a block's positions are given, and this only refuses them.

    Examples
    --------
    >>> p = design_profile("rx", limits={"dfe_N_bg": (0, 1), "dfe_N_f": (0, 40)})
    >>> check_bank_limits(p, "dfe", ((20, 3),))
    >>> check_bank_limits(p, "dfe", ((20, 3), (30, 3)))
    Traceback (most recent call last):
    linkelf.profiles.base.ProfileConflict: rx: dfe holds 2 floating banks, outside N_bg 0..1
    >>> check_bank_limits(p, "dfe", ((39, 2),))
    Traceback (most recent call last):
    linkelf.profiles.base.ProfileConflict: rx: dfe reaches post-cursor 41, outside N_f 0..40
    >>> check_bank_limits(design_profile("dj", limits={"N_max": (0, 87)}), "rx_ffe", ((84, 4),))
    Traceback (most recent call last):
    linkelf.profiles.base.ProfileConflict: dj: rx_ffe reaches tap index 88, outside N_max 0..87
    """
    if block not in BANK_BLOCKS:
        raise ValueError(f"block must be one of {BANK_BLOCKS}, not {block!r}")
    banks = normalize_banks(banks)
    if not banks:
        return

    def within(kind, value, what):
        lo, hi = _bank_range(profile, block, kind)
        if not lo <= value <= hi:
            raise ProfileConflict(f"{profile.name}: {block} {what}, outside {kind} {lo:g}..{hi:g}")

    within("N_bg", len(banks), f"holds {len(banks)} floating banks")
    for bank in banks:
        within("N_bf", bank[1], f"has a bank of {bank[1]} taps at {bank[0]}")
    if block == "rx_ffe":                       # 178A.1.8.1: the highest tap index, from the earliest pre-cursor tap (1)
        within("N_max", sum(banks[-1]), f"reaches tap index {sum(banks[-1])}")
    origin = {"tx_ffe": 0, "dfe": -1}.get(block, cursor)
    if origin is not None:
        word = "tap" if block == "tx_ffe" else "post-cursor"
        last = sum(banks[-1]) - 1 - origin
        within("N_f", last, f"reaches {word} {last}")
        within("N_f", banks[0][0] - origin, f"starts at {word} {banks[0][0] - origin}")


def check_profile_banks(profile: Profile) -> None:
    """Every bank setting of a profile against its limits, as far as it can be without the block.

    What :func:`design_profile` does on its own values, for a profile merged with
    :meth:`~linkelf.profiles.base.Profile.apply`, whose limits may be another's. An Rx FFE's reach waits for the
    block: it counts from the cursor, which a profile does not hold.

    Parameters
    ----------
    profile : Profile

    Raises
    ------
    ProfileConflict
        As :func:`check_bank_limits` and :func:`bank_setting`.

    Examples
    --------
    >>> std = Profile("std", "standard", limits={"N_bf": (0.0, 2.0)})
    >>> check_profile_banks(std.apply(design_profile("rx", values={"dfe_floating_banks": ((20, 3),)})))
    Traceback (most recent call last):
    linkelf.profiles.base.ProfileConflict: std+rx: dfe has a bank of 3 taps at 20, outside N_bf 0..2
    """
    for block in BANK_BLOCKS:
        banks = bank_setting(profile, block)
        if banks:
            check_bank_limits(profile, block, banks)


def section_rules(profile: Profile, rules: ResponseRules = ResponseRules()) -> ResponseRules:
    """The truncation of a network section under a profile.

    Parameters
    ----------
    profile : Profile
    rules : ResponseRules
        What else the sections follow: only the truncation fields change.

    Returns
    -------
    ResponseRules
        ``truncation_threshold`` and ``truncation_length_ui``: the profile's ``section_truncation_threshold`` and
        ``section_truncation_length_ui``, else :data:`SECTION_DEFAULTS` for its kind. A standard's threshold is its
        sheet's ``Impulse response truncation threshold`` when the sheet states one. The kind of a design applied to
        a standard is the standard's, so its values must be stated to count.

    Raises
    ------
    ProfileConflict
        A threshold outside 0 to 1, or a length that is not positive.

    Notes
    -----
    On a 40 mm lossy line the sheet default of 1e-3 drops the slow skin-effect tail, which costs 2.6 % of DC gain, and
    leaves 90 taps; 1e-5 keeps 761 taps (95 UI at 8 samples per UI) and loses 0.2 %.
    A design keeps its length limit for a section whose tail
    stays above the threshold. The test set's channels at
    1e-3 are 382 to 2,157 UI long. Built with no profile, a section stays at ``ResponseRules()``, 1e-3 and no limit.

    Examples
    --------
    >>> r = section_rules(Profile("std", "standard"))
    >>> r.truncation_threshold, r.truncation_length_ui
    (0.001, None)
    >>> r = section_rules(Profile("rx", "design"))
    >>> r.truncation_threshold, r.truncation_length_ui
    (1e-05, 4096.0)
    >>> r = section_rules(design_profile("rx", values={"section_truncation_length_ui": None}))
    >>> r.truncation_threshold, r.truncation_length_ui
    (1e-05, None)
    """
    threshold, limit = SECTION_DEFAULTS.get(profile.kind, (rules.truncation_threshold, rules.truncation_length_ui))
    if profile.kind == "standard":
        sheet = next((k for k in profile.parameters if k.lower() == "impulse response truncation threshold"), None)
        threshold = threshold if sheet is None else float(profile.value(sheet))
    if SECTION_RULE_NAMES[0] in profile.parameters:
        threshold = float(profile.value(SECTION_RULE_NAMES[0]))
    if SECTION_RULE_NAMES[1] in profile.parameters:
        limit = profile.value(SECTION_RULE_NAMES[1])
    if not 0 <= threshold <= 1:
        raise ProfileConflict(f"{profile.name}: {SECTION_RULE_NAMES[0]} must be from 0 to 1, not {threshold!r}")
    if limit is not None and not float(limit) > 0:
        raise ProfileConflict(f"{profile.name}: {SECTION_RULE_NAMES[1]} must be positive, not {limit!r}")
    return rules._replace(truncation_threshold=threshold, truncation_length_ui=None if limit is None else float(limit))


def ffe_anchor_from_profile(profile: Profile) -> int | None:
    """The FFE tap a profile anchors, counted from the cursor.

    Parameters
    ----------
    profile : Profile

    Returns
    -------
    int or None
        The profile's ``ffe_anchor_tap``, else :data:`FFE_ANCHOR_TAP`. None: the profile anchors nothing.

    Raises
    ------
    ProfileConflict
        A value that is not a whole number.

    Notes
    -----
    A fixed index, read and not chosen. The anchor sets the final sampling phase and its cost, so a criterion for
    it belongs to the optimization engine, and none is here.

    Examples
    --------
    >>> ffe_anchor_from_profile(Profile("p", "design"))
    -1
    >>> ffe_anchor_from_profile(design_profile("rx", values={"ffe_anchor_tap": -2}))
    -2
    >>> ffe_anchor_from_profile(design_profile("rx", values={"ffe_anchor_tap": None})) is None
    True
    """
    if "ffe_anchor_tap" not in profile.parameters:
        return FFE_ANCHOR_TAP
    tap = profile.value("ffe_anchor_tap")
    if tap is None:
        return None
    if isinstance(tap, bool) or not isinstance(tap, (int, float, np.integer, np.floating)) or int(tap) != tap:
        raise ProfileConflict(f"{profile.name}: ffe_anchor_tap must be a whole number of taps from the cursor, not {tap!r}")
    return int(tap)


def _tap_limit(profile: Profile, name: str) -> np.ndarray | None:
    """The numbers a profile holds under a sheet name, in any case, narrowed by an entry of ``limits``; None: none."""
    named = lambda table: next((table[k] for k in table if k.lower() == name.lower()), None)  # noqa: E731
    p, limit = named(profile.parameters), named(profile.limits)
    a = None if p is None else _numbers(p.value)
    a = None if a is None or a.size == 0 else np.atleast_1d(a).astype(float).ravel()
    if limit is None:
        return a
    low = "min" in name
    edge = limit[0] if low else limit[1]
    if a is None:
        return np.array([edge])
    return np.maximum(a, edge) if low else np.minimum(a, edge)


def tap_rules_from_profile(profile: Profile) -> TapRules:
    """The numbers of the tap limits a profile holds (:data:`TAP_LIMIT_NAMES`), before they meet a block.

    Parameters
    ----------
    profile : Profile

    Returns
    -------
    TapRules
        What :func:`~linkelf.core.signal.dsp.taps.tap_limits` turns into limits per tap.

    Examples
    --------
    >>> r = tap_rules_from_profile(design_profile("rx", values={"b_max(1)": 0.8}, limits={"b_max(1)": (0.0, 0.5)}))
    >>> r.dfe_max1.tolist(), r.ffe_pre1
    ([0.5], None)
    """
    return TapRules(*(_tap_limit(profile, k) for k in TAP_LIMIT_NAMES))


def tap_limits_from_profile(profile: Profile, n_ffe: int = 0, cursor: int = 0, n_dfe: int = 0, *, ffe_banks=(),
                            dfe_banks=()) -> TapLimits | None:
    """The limits a profile sets on an Rx FFE and a DFE, per tap of their flat lines.

    Parameters
    ----------
    profile : Profile
    n_ffe, cursor : int
        The FFE's length and its cursor tap; 0 taps: no FFE.
    n_dfe : int
        The DFE's length; 0: no DFE.
    ffe_banks, dfe_banks : iterable of (int, int), default ()
        The blocks' floating banks: their taps take ``bmaxg``.

    Returns
    -------
    TapLimits or None
        None when the profile sets nothing on these blocks. FFE limits are relative to the cursor tap's magnitude and
        open on that tap, DFE limits relative to the slicer's level, as the sheet's are to the cursor: the tap is a
        fraction of the cursor. What a sheet leaves out is open here, not the sheet reader's default for it, except
        that a missing ``b_min`` mirrors its ``b_max``.

    Notes
    -----
    The DFE's limits are the b_max(n) of 802.3 Table 93A-1 with the minima of 802.3ck 93A.1.6, and ``bmaxg`` is the
    floating taps' magnitude limit of the same table. So a floating tap's magnitude limit is checked, per tap. The
    limit on the root-sum-of-squares of the floating taps' tail, 802.3ck 93A.1.6.1 (``B_float_RSS_MAX``,
    ``N_tail_start``), holds on a group of taps and is not read here. ``ffe_main_cursor_min`` is not either: it belongs
    to the statistical engine's zero-forcing search, on taps normalized another way.

    Examples
    --------
    >>> p = design_profile("rx", values={"ffe_pre_tap1_max": 0.3, "b_max(1)": 0.8, "b_max(2..N_b)": 0.2, "bmaxg": 0.1})
    >>> t = tap_limits_from_profile(p, 3, 1, 6, dfe_banks=((4, 2),))
    >>> t.ffe_hi.tolist(), t.dfe_hi.tolist()
    ([0.3, inf, inf], [0.8, 0.2, 0.2, 0.2, 0.1, 0.1])
    >>> tap_limits_from_profile(design_profile("none"), 3, 1, 6) is None
    True
    """
    return tap_limits(tap_rules_from_profile(profile), n_ffe, cursor, n_dfe, ffe_banks=ffe_banks, dfe_banks=dfe_banks)


def illustrative_design() -> Profile:
    """An **illustrative** receiver design profile (made-up numbers, no real circuit).

    It shows the three things a design profile holds:

    - a value: a 6-bit ADC (``N_qb``, the sheet's quantizer bits);
    - limits: the CTLE reaches -12 dB to 0 dB of DC gain (``g_DC``) and -4 dB to 0 dB of low-frequency
      shelf (``g_DC_HP``); a Tx FFE pre-cursor range (``c(-1)``) the link partner supports;
    - noise: a 1 mV RMS transmitter noise per symbol at the Tx output, a flat 3e-18 V^2/Hz receiver
      input noise at the CTLE input, and 0.005 UI RMS random jitter at the Tx clock
      (:func:`linkelf.profiles.noise.physical_noise`, :func:`~linkelf.profiles.noise.clock_jitter`).

    Examples
    --------
    >>> d = illustrative_design()
    >>> d.name, d.kind, d.value("N_qb"), d.limits["g_DC"], d.value("noise_set")
    ('illustrative-rx (ILLUSTRATIVE)', 'design', 6, (-12.0, 0.0), 'physical')
    >>> [n.source_id for n in d.value("noise")]
    ['tx_noise', 'rx_input', 'tx.rj']
    """
    from linkelf.profiles import noise as PN

    f = np.linspace(0.0, 60e9, 61)
    noise = PN.physical_noise(tx_rms_v=1e-3, rx_sources={"rx_input": np.full(f.size, 3e-18)}, f_hz=f)
    noise += PN.clock_jitter("tx", rj_ui=0.005)
    src = "ILLUSTRATIVE values for the documentation (no real circuit)"
    return design_profile("illustrative-rx (ILLUSTRATIVE)",
                          values={"N_qb": (6, "bit", src)},
                          limits={"g_DC": (-12.0, 0.0), "g_DC_HP": (-4.0, 0.0), "c(-1)": (-0.2, 0.0)},
                          noise=noise, source=src)
