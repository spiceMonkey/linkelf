"""TDEC standard profiles: NRZ optical interfaces judged by TDEC, with their transmitter's, receiver's, channel's and laser source's
rows.

The catalog (``linkelf/profiles/data/tdec.json``) holds one profile per interface. Each carries the measurement TDEC is read with
(:func:`linkelf.core.analysis.optical.tdec.tdec`, the method of IEEE Std 802.3-2022 95.8.5: a fourth-order Bessel-Thomson reference
receiver, no equalizer, the histograms' centres after the crossing and the error ratio Q_t is taken from) and the limits the
interface sets, each value with its source, paraphrased.

=================  ======================================================  ==================  ==========  ==============
name               document                                                status              rate (GBd)  TDEC max (dB)
=================  ======================================================  ==================  ==========  ==============
OCI-1.0-200G-NRZ   OCI MSA 200G Optical Compute Interconnect Line           published MSA       53.125      3.4 (SSPR)
                   Interface Specification, version 1.0 (2026)
=================  ======================================================  ==================  ==========  ==============

**The OCI profile.** Four wavelengths of NRZ at 53.125 GBd in each of two groups, one group sent and the other received on a fiber's
end, over 500 m of single-mode fiber, from rings modulating an external laser source's light. Its TDEC reference receiver is a
Bessel-Thomson response of 26.5625 GHz, with no equalizer, the histograms centred 0.4 and 0.6 UI after the crossing, and TDEC is
calculated at the pre-FEC error ratio 2.4e-4 (Q_t 3.4917); TDEC is judged on SSPR, and differs from TDEC on PRBS13 by at most
0.4 dB. What the OCI leaves open is a choice of the catalog's, each marked: the histograms' width (0.04 UI, 95.8.5's) and the
measurement's clock recovery (10 MHz, first order), both 95.8.5's; the instrument's noise S (0 in a simulation); the multimode
terms (0 on single-mode fiber); the runs the OMA is read from.

A profile's parameters:

- the values, each with its source: ``baud_gbd``, ``n_levels``, ``wavelengths_nm`` (by group, each channel's min, typical and max),
  ``receiver_bt4_ghz``, ``reference_equalizer``, ``window_centres_ui``, ``target_ber``, ``qt``, ``tdec_pattern``,
  ``tdec_check_pattern``, ``ber_floor``, ``reach_m``, ``rin_orl_db``, ``orl_tolerance_db``; the catalog's choices
  ``window_width_ui``, ``cru_corner_mhz``, ``cru_slope_db_per_decade``, ``oma_run_ui``, ``scope_noise``, ``m1``, ``m2_of_pave``;
- the receiver's values (``damage_threshold_dbm``, ``rx_sensitivity_oma_max`` in its equation form: the larger of a constant and
  TDEC plus an offset, :func:`sensitivity_limit_dbm`, ``sensitivity_test_pattern``, the stressed receiver's ``srs_oma_dbm``,
  ``srs_sec_db`` and ``srs_aggressor_oma_dbm``, the loss-of-signal levels), the channel's (``fiber``, ``fiber_length_m``,
  ``insertion_loss_max_db``, ``dispersion_ps_per_nm``, ``mpi_penalty_db``) and the external laser source's (``els_power``,
  ``els_rin_db_per_hz``, ``els_linewidth_mhz``, ``els_smsr_db``, ``els_per_db``, ``els_reflectance_db``, ``els_orl_tolerance_db``);
- ``transmitter_limits`` and ``receiver_limits``: rows of the form of :class:`linkelf.engines.timedomain.objective.Limit` on an NRZ
  report's quantities (an OMA minimum that grows with TDEC is two rows, a constant and ``oma_minus_tdec_dbm``, as IEEE 802.3's
  tables give theirs);
- ``test_patterns``: each measurement's test patterns; ``family`` (``"tdec"``), ``document``, ``section``, ``status``,
  ``standard``.

The stressed receiver test is a profile of its own, :func:`linkelf.profiles.stressed_rx.stressed_rx_profile` of the same name, which
reads the rows here; :mod:`linkelf.system.stressed_rx` calibrates its signal and runs it.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from importlib import resources
import json

from linkelf.profiles.base import Parameter, Profile

__all__ = ["TdecEntry", "tdec_catalog", "tdec_profile", "tdec_method", "sensitivity_limit_dbm"]

#: the groups of values a catalog entry holds, besides its transmitter's
_VALUE_GROUPS = ("values", "receiver_values", "channel_values", "els_values")


@dataclass(frozen=True)
class TdecEntry:
    """One TDEC profile of the catalog."""

    name: str
    title: str
    document: str
    section: str
    status: str            #: "published MSA", "published" or "draft"
    family: str            #: "tdec"


@lru_cache(maxsize=1)
def _data() -> dict:
    text = resources.files("linkelf.profiles").joinpath("data", "tdec.json").read_text(encoding="utf-8")
    return json.loads(text)


def tdec_catalog() -> dict[str, TdecEntry]:
    """Every TDEC profile, by name.

    Examples
    --------
    >>> c = tdec_catalog()
    >>> c["OCI-1.0-200G-NRZ"].family, c["OCI-1.0-200G-NRZ"].status, len(c)
    ('tdec', 'published MSA', 1)
    """
    return {p["name"]: TdecEntry(p["name"], p["title"], p["document"], p["section"], p["status"], p["family"])
            for p in _data()["profiles"]}


def _freeze(v):
    """A JSON value as a profile holds it: lists as tuples, so a profile's values do not change under it."""
    if isinstance(v, list):
        return tuple(_freeze(x) for x in v)
    if isinstance(v, dict):
        return {k: _freeze(x) for k, x in v.items()}
    return v


def tdec_profile(name: str) -> Profile:
    """The TDEC profile ``name``: a standard profile whose parameters carry the interface's values and their sources (module notes).

    Parameters
    ----------
    name : str
        A name of :func:`tdec_catalog`.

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
    >>> p = tdec_profile("OCI-1.0-200G-NRZ")
    >>> p.value("baud_gbd"), p.value("receiver_bt4_ghz"), p.value("window_centres_ui"), p.value("target_ber")
    (53.125, 26.5625, (0.4, 0.6), 0.00024)
    >>> p.parameters["window_width_ui"].source.startswith("assumption")
    True
    """
    d = _data()
    entries = {p["name"]: p for p in d["profiles"]}
    if name not in entries:
        raise KeyError(f"no TDEC profile {name!r}; the catalog has {sorted(entries)}")
    e = entries[name]
    params: dict[str, Parameter] = {}
    for group in (d["choices"], *(e[g] for g in _VALUE_GROUPS)):
        for k, v in group.items():
            params[k] = Parameter(k, _freeze(v["value"]), v.get("unit", ""), v["source"])
    where = f"{e['document']}, section {e['section']}"
    for k in ("family", "document", "section", "status"):
        params[k] = Parameter(k, e[k], "", where)
    params["standard"] = Parameter("standard", where, "", where)
    for k, what in (("transmitter_limits", "the transmitter's table"), ("receiver_limits", "the receiver's table")):
        params[k] = Parameter(k, tuple(_freeze(r) for r in e[k]), "", f"{where}: {what} (each row's source)")
    table = e["pattern_table"]
    params["test_patterns"] = Parameter("test_patterns", _freeze(table["measurements"]), "", table["source"])
    return Profile(name, "standard", params)


def tdec_method(profile: Profile):
    """The TDEC measurement a profile sets (:class:`linkelf.core.analysis.optical.tdec.TdecMethod`): its error ratio, its Q_t, the
    histograms' width and centres, the instrument's noise and the multimode terms, and the runs its OMA is read from.

    The reference receiver (a fourth-order Bessel-Thomson response of ``receiver_bt4_ghz``) and the clock recovery act on the
    waveform before its capture, and are the caller's.

    Examples
    --------
    >>> m = tdec_method(tdec_profile("OCI-1.0-200G-NRZ"))
    >>> m.target_ber, round(m.q_t, 4), m.window_ui, m.window_centres_ui
    (0.00024, 3.4917, 0.04, (0.4, 0.6))
    """
    from linkelf.core.analysis.optical.tdec import TdecMethod

    v = profile.value
    return TdecMethod(float(v("target_ber")), qt=float(v("qt")), window_ui=float(v("window_width_ui")),
                      window_centres_ui=tuple(float(c) for c in v("window_centres_ui")), scope_noise=float(v("scope_noise")),
                      m1=float(v("m1")), m2_of_pave=float(v("m2_of_pave")), oma_run_ui=int(v("oma_run_ui")))


def sensitivity_limit_dbm(profile: Profile, tdec_db: float) -> float:
    """The receiver sensitivity (OMA) a profile allows for a transmitter of TDEC ``tdec_db``: the larger of its constant and TDEC plus
    its offset (``rx_sensitivity_oma_max``).

    Examples
    --------
    >>> p = tdec_profile("OCI-1.0-200G-NRZ")
    >>> sensitivity_limit_dbm(p, 1.0), round(sensitivity_limit_dbm(p, 2.5), 6)
    (-8.2, -7.1)
    """
    eq = profile.value("rx_sensitivity_oma_max")
    return max(float(eq["constant_dbm"]), float(tdec_db) + float(eq["offset_db"]))
