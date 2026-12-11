"""TDECQ standard profiles: IEEE 802.3's single-mode PAM4 PMDs with their reference receivers and limits, as data.

One profile per column of a transmit-characteristics table (``profiles/data/standards.json``, section ``"tdecq"``):

=================================== ============================================== =================== ========= ========== ==============
name                                PMDs                                           document            family    rate (GBd) TDECQ max (dB)
=================================== ============================================== =================== ========= ========== ==============
``802.3-2022-121-200GBASE-DR4``     200GBASE-DR4                                   IEEE Std 802.3-2022 histogram 26.5625    3.2
``802.3-2022-122-200GBASE-FR4``     200GBASE-FR4                                   IEEE Std 802.3-2022 histogram 26.5625    3.1
``802.3-2022-122-200GBASE-LR4``     200GBASE-LR4                                   IEEE Std 802.3-2022 histogram 26.5625    3.2
``802.3-2022-122-200GBASE-ER4``     200GBASE-ER4                                   IEEE Std 802.3-2022 histogram 26.5625    3.2
``802.3-2022-122-400GBASE-FR8``     400GBASE-FR8                                   IEEE Std 802.3-2022 histogram 26.5625    2.9
``802.3-2022-122-400GBASE-LR8``     400GBASE-LR8                                   IEEE Std 802.3-2022 histogram 26.5625    3.1
``802.3-2022-122-400GBASE-ER8``     400GBASE-ER8                                   IEEE Std 802.3-2022 histogram 26.5625    3.4
``802.3-2022-124-400GBASE-DR4``     400GBASE-DR4                                   IEEE Std 802.3-2022 histogram 53.125     3.4
``802.3-2022-140-100GBASE-DR``      100GBASE-DR                                    IEEE Std 802.3-2022 histogram 53.125     3.4
``802.3-2022-140-100GBASE-FR1``     100GBASE-FR1                                   IEEE Std 802.3-2022 histogram 53.125     3.4
``802.3-2022-140-100GBASE-LR1``     100GBASE-LR1                                   IEEE Std 802.3-2022 histogram 53.125     3.4
``802.3-2022-151-400GBASE-FR4``     400GBASE-FR4                                   IEEE Std 802.3-2022 histogram 53.125     3.4
``802.3-2022-151-400GBASE-LR4-6``   400GBASE-LR4-6                                 IEEE Std 802.3-2022 histogram 53.125     3.4
``P802.3dj-D3.3-180-DR1``           200GBASE-DR1                                   IEEE P802.3dj D3.3  mmse      106.25     3.4
``P802.3dj-D3.3-180-DR2-DR4-DR8``   400GBASE-DR2, 800GBASE-DR4, 1.6TBASE-DR8       IEEE P802.3dj D3.3  mmse      106.25     3.4
``P802.3dj-D3.3-181-FR4-500``       800GBASE-FR4-500                               IEEE P802.3dj D3.3  mmse      106.25     3.4
``P802.3dj-D3.3-182-DR1-2``         200GBASE-DR1-2                                 IEEE P802.3dj D3.3  mmse      113.4375   3.4
``P802.3dj-D3.3-182-DR2-DR4-DR8-2`` 400GBASE-DR2-2, 800GBASE-DR4-2, 1.6TBASE-DR8-2 IEEE P802.3dj D3.3  mmse      113.4375   3.4
``P802.3dj-D3.3-183-FR4``           800GBASE-FR4                                   IEEE P802.3dj D3.3  mmse      113.4375   3.4
``P802.3dj-D3.3-183-LR4``           800GBASE-LR4                                   IEEE P802.3dj D3.3  mmse      113.4375   3.9
=================================== ============================================== =================== ========= ========== ==============

The ``histogram`` family is the reference receiver of IEEE 802.3-2022 121.8.5,
which Clauses 122, 124, 140 and 151 reuse with their own rate, bandwidth and channel; ``mmse`` is that of P802.3dj D3.3
180.9.6, which Clauses 181 to 183 reuse. P802.3dj D3.3 is an unapproved draft: its profiles have status ``"draft"``.

A profile's parameters (:class:`~linkelf.profiles.base.Parameter`) carry their value, unit and source:

- the reference receiver: ``baud_gbd``, ``receiver_bw_ghz`` (the O/E and scope's fourth-order Bessel-Thomson response),
  ``noise_bw_ghz`` (N(f) of C_eq), ``target_ser``, ``qt``, ``cru_corner_mhz``, ``tdecq_pattern``;
- the reference equalizer: ``eq_ffe_taps``, ``eq_dfe_taps``, and its rule: ``eq_main_taps`` and ``eq_main_min``
  (121.8.5.4), or ``eq_precursors``, ``eq_main_min``, ``eq_main_max``, ``eq_ratio_limits``, ``eq_ratio_beyond``,
  ``eq_prepost_max``, ``eq_b1_range`` (Table 180-16);
- the scoring: ``threshold_range``, ``window_width_ui``, ``window_spacing_ui``, ``oma_tdecq`` and ``oma_thresholds`` (which
  OMA enters TDECQ's equation and which sets the thresholds);
- the compliance channel: ``dispersion_min`` and ``dispersion_max`` (a form and its numbers, per lane for some WDM PMDs:
  :func:`dispersion_ps_per_nm`), ``test_fiber_length_m``, ``channel_orl_db``, ``channel_max_mean_dgd_ps``,
  ``tx_reflectance_max_db``, ``lane_wavelengths_nm``, and ``demux_filter`` for the WDM PMDs;
- the receiver's jitter tolerance: ``jtol_mask``, the sinusoidal jitter of the PMD's stressed receiver test
  (:func:`~linkelf.profiles.jtol.standard_jtol_mask`: IEEE Std 802.3-2022 Table 121-12, or P802.3dj D3.3 Table 182-17 for
  Clauses 182 and 183), whose source gives the clause's path to the table; with ``cru_corner_mhz`` the reference clock
  recovery unit to set a design CDR beside (:func:`~linkelf.profiles.jtol.cru_transfer`);
- ``limits``: the rows of the transmit table TDECQ's run can check, as
  :class:`~linkelf.engines.timedomain.objective.Limit` fields, overshoot and undershoot (``overshoot_pct``, ``undershoot_pct``)
  and the power excursion (``power_excursion_dbm``) among them where the clause bounds them (IEEE Std 802.3-2022 Tables 140-6
  for 100GBASE-FR1 and LR1 and 151-7; P802.3dj D3.3 Tables 180-7, 181-5, 182-7, 183-6);
- ``transmitter_limits``: the rows of the same table that :func:`~linkelf.system.optical_tx.run_transmitter_checks` judges, each
  ``{"quantity", "bound", "value", "unit", "source"}``: the transmitter transition time (``transition_time_ps``, max), the
  average launch power of the OFF transmitter (``off_power_dbm``, max), the side-mode suppression ratio (``smsr_db``, min) and
  the lane wavelengths (``wavelength_nm``, bound ``"range"``, the value a closed range per lane);
  ``transition_time_bw_ghz``, the 3 dB bandwidth of the fourth-order Bessel-Thomson response the transition time is measured
  through (121.8.7 and its counterparts; the reference receiver of 180.9.2 and its counterparts for the drafts);
- ``test_patterns``: the clause's table of the patterns each measurement may use (IEEE Std 802.3-2022 Tables 121-10, 122-15,
  124-10, 140-10, 151-11; P802.3dj D3.3 Tables 180-14, 181-12, 182-14, 183-14), by measurement (``"transition_time"``,
  ``"average_power"``, ``"wavelength"``, ``"smsr"``, ``"tdecq"``, ...), each a tuple of pattern names in the table's order:
  ``"SQUARE_WAVE"``, ``"PRBS31Q"``, ``"PRBS13Q"`` and ``"SSPRQ"``, which the time-domain engine sends, and the scrambled idle,
  a valid signal and the inner FEC's PRBS31, which it does not; ``test_pattern_numbers`` maps the table's pattern numbers to
  those names and where each is defined;
- for those clauses, ``hit_ratio`` (1e-2 by 140.7.7, 1e-4 by 180.9.9 and 180.9.10) and ``power_excursion_capture`` (the
  capture the excursion is read on: ``"tecq"``, as 140.7.8 defines it, or ``"all"``);
- RIN referred to OMA and the optical return loss tolerance, as the transmit table states them, which
  :func:`~linkelf.system.optical_tx.run_rin_check` judges: ``orl_tolerance_db``, the table's optical return loss
  tolerance (the x of TDECQ's channel, ``channel_orl_db``); ``rin_xoma_max_db_per_hz``, the table's maximum of RIN_xOMA;
  ``rin_orl_db``, the x it is measured with (121.8.8 a) and its counterparts, 180.9.13 to 183.9.13); ``rin_method``, how the
  clause measures it (``"52.9.6"``, IEEE Std 802.3-2022 52.9.6 by Equation (52-1), for the 2022 clauses; ``"equation_180_21"``,
  P802.3dj D3.3 Equation (180-21) through the reference receiver, for the drafts); and ``rin_filter_bw_baud``, the 52.9.6
  measuring system's upper -3 dB in times the signaling rate (about the signaling rate, 121.8.8 c) and its counterparts; None for
  the drafts, whose noise is read through the reference receiver at ``receiver_bw_ghz``);
- the transmitter functional test of P802.3dj D3.3 180.9.8 (Clauses 180 to 183): ``tft_mask`` (Table 180-17), ``tft_ber_target``,
  ``tft_p``, ``tft_test_margin_db``, ``tft_min_duration_s``, ``tft_pattern``, and for the VOA's level ``tft_channel_insertion_loss_db``
  and ``tft_penalties_allocation_db`` (the illustrative power budget) and ``rx_sensitivity_oma_max`` (the receive table's
  sensitivity against TECQ); the test symbol and test block of Annex 174A.9.2 ``tft_test_symbol_bits`` and
  ``tft_test_block_symbols`` (:mod:`linkelf.core.analysis.error_ratio`), and LinkElf's ``tft_confidence``
  (:mod:`linkelf.system.functional_test`);
- LinkElf's choices where the clauses leave a step open (each source says so): ``window_shift_ui``, ``bin_fraction``,
  ``oma_runs``, ``scope_noise``, ``reflection_spacing_m``, ``reflection_phase_rad``, ``dgd_launch_angle_deg``,
  ``test_fiber_loss_db_per_km``, ``demux_filter_model``, ``capture_periods``, ``settle_periods``, ``clock_recovery``,
  ``rin_filter_order`` (the 52.9.6 measuring system's filter: a fourth-order Bessel-Thomson response, the reference receivers'
  shape), ``rin_capture_periods`` (a RIN measurement reads as many symbols as this many periods of the TDECQ pattern, 8),
  ``reference_equalizer`` (the solver and its options; for the histogram family ``min_tdecq`` by Nelder-Mead
  with one polish pass from its best point), and for the MMSE family ``phase_step``,
  ``precursor_rule`` and ``b1_reference``;
- ``family``, ``document``, ``clause``, ``pmds``, ``status``, ``standard``.

A design profile applied over it (:meth:`~linkelf.profiles.base.Profile.apply`) replaces a value, such as the reference
equalizer's options or the instrument's ``scope_noise``, and the run records what it replaced.
:func:`~linkelf.system.tdecq.run_tdecq` runs a profile.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from importlib import resources
import json


from linkelf.profiles.base import Parameter, Profile
from linkelf.profiles.jtol import jtol_catalog, mask_parameter, standard_jtol_mask

__all__ = ["TdecqEntry", "tdecq_catalog", "tdecq_profile", "dispersion_ps_per_nm", "lane_of"]


@dataclass(frozen=True)
class TdecqEntry:
    """One TDECQ profile of the catalog."""

    name: str
    title: str
    document: str
    clause: str
    pmds: tuple[str, ...]
    status: str            #: "published" or "draft"
    family: str            #: "histogram" or "mmse"


@lru_cache(maxsize=1)
def _section() -> dict:
    text = resources.files("linkelf.profiles").joinpath("data", "standards.json").read_text(encoding="utf-8")
    return json.loads(text)["tdecq"]


def tdecq_catalog() -> dict[str, TdecqEntry]:
    """Every TDECQ profile, by name.

    Examples
    --------
    >>> c = tdecq_catalog()
    >>> c["802.3-2022-140-100GBASE-DR"].family, c["P802.3dj-D3.3-180-DR1"].status, len(c)
    ('histogram', 'draft', 20)
    """
    return {p["name"]: TdecqEntry(p["name"], p["title"], p["document"], p["clause"], tuple(p["pmds"]), p["status"], p["family"])
            for p in _section()["profiles"]}


def _freeze(v):
    """A JSON value as a profile holds it: lists as tuples, so a profile's values do not change under it."""
    if isinstance(v, list):
        return tuple(_freeze(x) for x in v)
    if isinstance(v, dict):
        return {k: _freeze(x) for k, x in v.items()}
    return v


def tdecq_profile(name: str) -> "Profile":
    """The TDECQ profile ``name``: a standard profile whose parameters carry the clause's values and their sources.

    Parameters
    ----------
    name : str
        A name of :func:`tdecq_catalog`.

    Returns
    -------
    Profile
        kind ``"standard"``.

    Raises
    ------
    KeyError
        An unknown name, listing the known ones.

    Examples
    --------
    >>> p = tdecq_profile("802.3-2022-140-100GBASE-DR")
    >>> p.value("baud_gbd"), p.value("receiver_bw_ghz"), p.parameters["tdecq_pattern"].source
    (53.125, 26.5625, 'IEEE Std 802.3-2022 140.7.1, Tables 140-9 and 140-10')
    >>> p.value("reference_equalizer")["name"], p.parameters["window_shift_ui"].source.startswith("LinkElf's choice")
    ('min_tdecq', True)
    """
    s = _section()
    entries = {p["name"]: p for p in s["profiles"]}
    if name not in entries:
        raise KeyError(f"no TDECQ profile {name!r}; the catalog has {sorted(entries)}")
    e = entries[name]
    params: dict[str, Parameter] = {}
    for group in (s["choices"], s["choices_by_family"][e["family"]], e["values"]):
        for k, v in group.items():
            params[k] = Parameter(k, _freeze(v["value"]), v.get("unit", ""), v["source"])
    where = f"{e['document']} Clause {e['clause']}"
    for k in ("family", "document", "clause", "status"):
        params[k] = Parameter(k, e[k], "", where)
    params["pmds"] = Parameter("pmds", tuple(e["pmds"]), "", where)
    params["standard"] = Parameter("standard", where + (" (unapproved draft)" if e["status"] == "draft" else ""), "", where)
    params["limits"] = Parameter("limits", tuple(_freeze(r) for r in e["limits"]), "",
                                 f"{where}: the transmit characteristics table (each row's source)")
    params["transmitter_limits"] = Parameter("transmitter_limits", tuple(_freeze(r) for r in e["transmitter_limits"]), "",
                                             f"{where}: the transmit characteristics table (each row's source)")
    table = s["pattern_tables"][e["clause"]]
    params["test_patterns"] = Parameter("test_patterns", _freeze(table["measurements"]), "", table["source"])
    params["test_pattern_numbers"] = Parameter("test_pattern_numbers", _freeze(table["patterns"]), "", table["source"])
    params["jtol_mask"] = mask_parameter(standard_jtol_mask(_jtol_name(e)))
    return Profile(name, "standard", params)


def _jtol_name(entry) -> str:
    """The mask catalog's name for a TDECQ entry's clause (the same document and clause)."""
    names = [k for k, j in jtol_catalog().items() if j.document == entry["document"] and j.clause == entry["clause"]]
    if len(names) != 1:
        raise KeyError(f"{entry['name']}: no jitter-tolerance mask for {entry['document']} Clause {entry['clause']}")
    return names[0]


def lane_of(wavelength_nm: float, lanes) -> int:
    """The lane whose wavelength range holds ``wavelength_nm`` (``lanes``: a profile's ``lane_wavelengths_nm``).

    Raises
    ------
    ValueError
        A wavelength in no lane's range.

    Examples
    --------
    >>> lane_of(1311.0, ((1264.5, 1277.5), (1284.5, 1297.5), (1304.5, 1317.5), (1324.5, 1337.5)))
    2
    """
    for k, (lo, hi) in enumerate(lanes):
        if lo <= float(wavelength_nm) <= hi:
            return k
    raise ValueError(f"{wavelength_nm:g} nm is in none of the profile's lanes {[tuple(x) for x in lanes]}")


def dispersion_ps_per_nm(form, wavelength_nm: float, lane: int = 0) -> float:
    """The compliance channel's total dispersion at a wavelength, from a profile's ``dispersion_min`` or ``dispersion_max``.

    Two forms: ``"quartic"``, ``c lambda (1 - (lambda0 / lambda)^4)`` (the zero-dispersion fit of IEEE 802.3-2022 Table 121-11
    and the clauses that follow it, ``c`` the slope over 4 times the fiber's length), and ``"linear"``, ``a (lambda - lambda_ref)
    + b`` (P802.3dj D3.3 Table 180-15 and the tables that follow it), whose numbers may be given per lane.

    Parameters
    ----------
    form : mapping
        ``{"form": "quartic", "coefficient_ps_per_nm2", "lambda0_nm"}``, ``{"form": "linear", "slope_ps_per_nm2",
        "lambda_ref_nm", "offset_ps_per_nm"}``, or ``{"form": "linear", "per_lane": [...]}``.
    wavelength_nm : float
    lane : int, default 0
        For numbers given per lane.

    Returns
    -------
    float
        ps/nm.

    Examples
    --------
    >>> round(dispersion_ps_per_nm({"form": "quartic", "coefficient_ps_per_nm2": 0.011625, "lambda0_nm": 1324}, 1311.0), 4)
    -0.6136
    >>> round(dispersion_ps_per_nm({"form": "linear", "slope_ps_per_nm2": 0.0463, "lambda_ref_nm": 1311, "offset_ps_per_nm": -0.55},
    ...                            1311.0), 4)
    -0.55
    """
    f = dict(form)
    lam = float(wavelength_nm)
    if f.get("form") == "quartic":
        return float(f["coefficient_ps_per_nm2"] * lam * (1.0 - (f["lambda0_nm"] / lam) ** 4))
    if f.get("form") == "linear":
        if "per_lane" in f:
            rows = f["per_lane"]
            if not 0 <= lane < len(rows):
                raise ValueError(f"lane {lane}: the dispersion is given for lanes 0 to {len(rows) - 1}")
            f = dict(rows[lane])
        return float(f["slope_ps_per_nm2"] * (lam - f["lambda_ref_nm"]) + f["offset_ps_per_nm"])
    raise ValueError(f"a dispersion form is 'quartic' or 'linear', not {f.get('form')!r}")


