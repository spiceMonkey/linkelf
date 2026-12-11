"""Transmitter characterization profiles: IEEE 802.3's electrical PAM4 transmitters, the measurement's numbers and the limits,
as data.

One profile per transmit-characteristics table (``profiles/data/tx_characterization.json``):

=========================== ============================================= ===================== ========== ======= =========
name                        interfaces                                    document              test point GBd     status
=========================== ============================================= ===================== ========== ======= =========
``802.3-2022-120D-C2C``     200GAUI-4 and 400GAUI-8 chip-to-chip          IEEE Std 802.3-2022   TP0a       26.5625 published
``802.3ck-2022-162-CR``     100GBASE-CR1, 200GBASE-CR2, 400GBASE-CR4      IEEE Std 802.3ck-2022 TP2        53.125  published
``802.3ck-2022-163-KR``     100GBASE-KR1, 200GBASE-KR2, 400GBASE-KR4      IEEE Std 802.3ck-2022 TP0v       53.125  published
``P802.3dj-D3.3-179-CR-HL`` 200GBASE-CR1 to 1.6TBASE-CR8, host class HL   IEEE P802.3dj D3.3    TP2        106.25  draft
``P802.3dj-D3.3-179-CR-HN`` the same, host class HN                       IEEE P802.3dj D3.3    TP2        106.25  draft
``P802.3dj-D3.3-179-CR-HH`` the same, host class HH                       IEEE P802.3dj D3.3    TP2        106.25  draft
``P802.3dj-D3.3-178-KR``    200GBASE-KR1 to 1.6TBASE-KR8                  IEEE P802.3dj D3.3    TP0v       106.25  draft
``802.3ck-2022-120F-C2C``   100GAUI-1, 200GAUI-2, 400GAUI-4 C2C (and      IEEE Std 802.3ck-2022 TP0v       53.125  published
                            800GAUI-8, 1.6TAUI-16 C2C by the draft)
``P802.3dj-D3.3-176C-C2C``  200GAUI-1, 400GAUI-2, 800GAUI-4, 1.6TAUI-8    IEEE P802.3dj D3.3    TP0v       106.25  draft
                            C2C
``P802.3dj-D3.3-176D-C2M``  -host: 200GAUI-1, 400GAUI-2, 800GAUI-4,       IEEE P802.3dj D3.3    TP1a; TP4  106.25  draft
                            1.6TAUI-8 C2M, the host output; -module: the
                            module output
=========================== ============================================= ===================== ========== ======= =========

A profile's parameters (:class:`~linkelf.profiles.base.Parameter`) carry their value, unit and source:

- the measurement: ``baud_gbd``, ``test_point``, ``observation_bw_ghz`` (the fourth-order Bessel-Thomson response of the test
  system), ``min_samples_per_ui`` (M; a capture with fewer is interpolated), ``fit_np``, ``fit_dp`` (the linear fit of
  85.8.3.3.5), ``steady_state_nv``, ``cru_corner_mhz`` and ``cru_slope_db_per_decade`` (the reference clock recovery unit),
  ``fit_pattern``, ``jitter_tables`` (per pattern allowed for jitter, its table of transitions: Table 120D-4 for PRBS13Q,
  Table 162-13 for PRBS9Q, held whole), ``eoj_cru_corners_mhz`` (per pattern, the corners the even-odd jitter may be measured
  at), ``sndr_form`` (``"peak"``, Equation (120D-7), or ``"cursors"``, Equations (179-6) to (179-8)), ``sndr_min_run``,
  ``jitter_quantities`` (per pattern, the jitter quantities measured on it; where a quantity may be measured on either, meeting
  its limit on one suffices), ``eoj_form`` (``"max"`` of the twelve, or ``"rms_r03_f30"``, Equation (179-13)), ``jitter_setting``
  (where the clause measures the output jitter: ``"compensating"``, at one transmit equalizer setting that compensates the
  channel's or fixture's loss, chosen to minimize the jitter, 162.9.4.7, Table 163-5 footnote c, 120F.3.1.6, 179.9.4.7; or
  ``"every"``, at every setting, 120D.3.1.8; what a closed eye's report says), ``tx_taps`` (the
  equalizer's taps for the normalized coefficients, or None), ``presets`` (the clause's presets, Table 162-12 or 179-8);
- SNR_ISI (120D.3.1.7 with 162.9.4.3's or 179.9.4.4's exceptions): ``snr_isi_nb`` (N_b), ``snr_isi_ctf`` (the continuous-time
  filter: each zero and pole frequency over f_b, ``f_z1_baud``, ``f_z2_baud``, ``f_p1_baud``, ``f_p2_baud``, ``f_p3_baud``, and
  each gain's minimum, maximum and step, ``g_dc_db``, ``g_dc2_db``; Table 120D-8, 162-20 or 179-24), ``snr_isi_offset_ui`` (the
  time offset's half range, 0.5 or 0) and ``snr_isi_settings`` (``"highest"``: the transmit equalizer setting with the highest
  SNR_ISI is judged; ``"every"``: the limit holds at every setting);
- the transmit equalizer's checks (:mod:`linkelf.core.analysis.tx_equalizer`): ``initial_conditions`` (Table 162-12's
  OUT_OF_SYNC, with no tolerance, or Table 179-8's INITIALIZE) and ``tx_equalizer`` (``step_min``, ``step_max``, ``others_max``
  of 162.9.4.1.4 or 179.9.4.2.4; ``ranges``, the five limit states of 162.9.4.1.5 or 179.9.4.2.5, each a target, a bound, a
  value and the taps set to zero, at their minimum and at their maximum; ``sum_abs_max``, 179.9.4.2.5's bound on the sum of the
  magnitudes), None for Annex 120D;
- ``limits``: rows of the transmit table a run checks (quantity, bound, value, and the equalizer setting a row applies at),
  and ``not_measured``: the rows of the same table a run does not measure, each with why;
- for the KR profiles (Clauses 163 and 178) and the C2C ones that follow them (Annexes 120F and 176C), the inputs of the
  difference methods of IEEE Std 802.3ck-2022 Annex 163A at TP0v and TP5v (:mod:`linkelf.core.analysis.fixture_differences`):
  ``reference_r0_ohm``, ``reference_rd_ohm`` and
  ``rx_reference_rd_ohm`` (R_0 and R_d of Equation (93A-17)), ``reference_tr_ns`` (T_r of H_t), ``reference_fr_ghz`` (f_r of
  H_BT), ``reference_av_v`` (A_v), ``reference_samples_per_ui`` (M), ``reference_dp`` (D_p), ``difference_nv`` (N_v of
  Equations (163A-3) and (163A-7)), ``reference_packages`` (per package class, the device package model and the line lengths of
  Test 1 and Test 2 for the transmitter and the receiver), ``reference_erl`` (the ERL's numbers and reference impedance),
  ``pcb_trace_model`` (802.3ck-2022 Table 162-21) and ``example_fixture`` (Annex 163B); their limit rows ``dvf_v``, ``drpeak``
  and ``derl_db`` are checks, and ``receiver_limits`` holds the receiver's difference ERL at TP5v;
- ``tx_voltage`` (Clauses 162, 163, 178 and 179): the differential peak-to-peak voltage's maxima with the transmitter
  enabled (at every transmit equalizer setting) and disabled, its definition (``method``: ``"peak_to_peak"``, IEEE Std 802.3-2022
  93.8.1.3, or ``"probability"``, P802.3dj D3.3 176D.8.2 at ``probability``), the pattern (``pattern``, and ``pattern_reading`` where
  a pattern LinkElf does not generate is stood for), the settings rule and its reading (``settings_reading``, None while open), the
  common-mode limits the table lists (``common_mode``: the DC range, VCM_LF and VCM_FB, judged as declared values), the parts not
  judged, each value's source, and LinkElf's choices for the runs (``choices``); :mod:`linkelf.system.tx_voltage` reads it;
- LinkElf's choices where the clauses leave a step open (each source says so): ``capture_periods``, ``captures``,
  ``settle_periods``, ``cru_settle_time_constants``, ``averaging``, ``low_slope_point``, ``dual_dirac_tail``,
  ``jh_transitions``, ``alignment``, ``computed_fixture_grid``, ``fixture_delay``;
- ``document``, ``clause``, ``interfaces``, ``status``, ``standard``, and ``host_class`` for Clause 179;
- for Annex 176D's C2M, ``component`` (``"host"`` or ``"module"``, 176D.3) and ``coupling`` (the test equipment's,
  ``"AC"`` at the host's TP1a and ``"DC"`` at the module's TP4: 176D.6.4, 176D.6.5; recorded, the capture takes the waveform as
  given); the host's ``tx_voltage`` also lists the DC common-mode range of its own input (``rx_dc_min_v``, ``rx_dc_max_v``: Table
  176D-4).

P802.3dj D3.3 is an unapproved draft: its profiles have status ``"draft"``. A design profile applied over a profile
(:meth:`~linkelf.profiles.base.Profile.apply`) replaces a value, and the run records what it replaced.
:func:`~linkelf.system.tx_characterization.run_tx_characterization` runs a profile.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from importlib import resources
import json

from linkelf.profiles.base import Parameter, Profile

__all__ = ["TxCharacterizationEntry", "tx_characterization_catalog", "tx_characterization_profile", "transition_table_data"]


@dataclass(frozen=True)
class TxCharacterizationEntry:
    """One transmitter characterization profile of the catalog."""

    name: str
    title: str
    document: str
    clause: str
    interfaces: tuple[str, ...]
    status: str            #: "published" or "draft"


@lru_cache(maxsize=1)
def _data() -> dict:
    text = resources.files("linkelf.profiles").joinpath("data", "tx_characterization.json").read_text(encoding="utf-8")
    return json.loads(text)


def _freeze(v):
    """A JSON value as a profile holds it: lists as tuples, so a profile's values do not change under it."""
    if isinstance(v, list):
        return tuple(_freeze(x) for x in v)
    if isinstance(v, dict):
        return {k: _freeze(x) for k, x in v.items()}
    return v


def tx_characterization_catalog() -> dict[str, TxCharacterizationEntry]:
    """Every transmitter characterization profile, by name.

    Examples
    --------
    >>> c = tx_characterization_catalog()
    >>> len(c), c["802.3ck-2022-162-CR"].status, c["P802.3dj-D3.3-179-CR-HL"].status, c["P802.3dj-D3.3-176D-C2M-module"].clause
    (14, 'published', 'draft', '176D')
    """
    return {p["name"]: TxCharacterizationEntry(p["name"], p["title"], p["document"], p["clause"], tuple(p["interfaces"]), p["status"])
            for p in _data()["profiles"]}


def transition_table_data(key: str) -> dict:
    """A table of transitions for the jitter measurements, as the data holds it: ``name``, ``pattern``, ``reference`` (symbol,
    run length), ``source`` and ``rows`` (label, symbols, first, begins, ends, last, levels).

    Parameters
    ----------
    key : {"120D-4", "162-13"}

    Examples
    --------
    >>> t = transition_table_data("162-13")
    >>> t["pattern"], t["reference"], len(t["rows"]), t["rows"][1]["label"], t["rows"][1]["first"], t["rows"][1]["last"]
    ('PRBS9Q', (3, 5), 12, 'F30', 511, 8)
    """
    tables = _data()["transition_tables"]
    if key not in tables:
        raise KeyError(f"no transition table {key!r}; the data has {sorted(tables)}")
    return _freeze(tables[key])


def tx_characterization_profile(name: str) -> Profile:
    """The transmitter characterization profile ``name``: a standard profile whose parameters carry the clause's values and their
    sources.

    Parameters
    ----------
    name : str
        A name of :func:`tx_characterization_catalog`.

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
    >>> p = tx_characterization_profile("802.3ck-2022-162-CR")
    >>> p.value("fit_np"), p.value("fit_dp"), p.value("steady_state_nv"), p.value("min_samples_per_ui"), p.value("cru_corner_mhz")
    (200, 4, 200, 32, 4)
    >>> p.parameters["fit_dp"].source
    'IEEE Std 802.3ck-2022 162.9.4.1.1'
    >>> p.value("jitter_tables")["PRBS9Q"]["name"]
    'IEEE Std 802.3ck-2022 Table 162-13'
    """
    d = _data()
    entries = {p["name"]: p for p in d["profiles"]}
    if name not in entries:
        raise KeyError(f"no transmitter characterization profile {name!r}; the catalog has {sorted(entries)}")
    e = entries[name]
    params: dict[str, Parameter] = {}
    for group in (d["choices"], e["values"]):
        for k, v in group.items():
            params[k] = Parameter(k, _freeze(v["value"]), v.get("unit", ""), v["source"])
    tables = params["jitter_tables"]
    params["jitter_tables"] = Parameter("jitter_tables", {pat: transition_table_data(key) for pat, key in tables.value.items()},
                                        tables.unit, tables.source)
    where = f"{e['document']} Clause {e['clause']}"
    for k in ("document", "clause", "status"):
        params[k] = Parameter(k, e[k], "", where)
    params["interfaces"] = Parameter("interfaces", tuple(e["interfaces"]), "", where)
    if "host_class" in e:
        params["host_class"] = Parameter("host_class", e["host_class"], "", where)
    params["standard"] = Parameter("standard", where + (" (unapproved draft)" if e["status"] == "draft" else ""), "", where)
    params["limits"] = Parameter("limits", tuple(_freeze(r) for r in e["limits"]), "",
                                 f"{where}: the transmit characteristics table (each row's source)")
    params["not_measured"] = Parameter("not_measured", tuple(_freeze(r) for r in e["not_measured"]), "",
                                       f"{where}: rows a run does not measure (each row's source and why)")
    params["receiver_limits"] = Parameter("receiver_limits", tuple(_freeze(r) for r in e.get("receiver_limits", ())), "",
                                          f"{where}: the receiver's difference ERL at TP5v (Annex 163A; each row's source)")
    return Profile(name, "standard", params)
