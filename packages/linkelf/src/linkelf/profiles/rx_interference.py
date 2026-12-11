"""Receiver interference tolerance profiles: each electrical PMD clause's test cases and calibration numbers, as data.

One profile per clause (``profiles/data/rx_interference.json``):

========================== ========================================= ===================== ============ ============== =========
name                       interfaces                                document              tests        noise          status
========================== ========================================= ===================== ============ ============== =========
``802.3ck-2022-162-CR``    100GBASE-CR1, 200GBASE-CR2, 400GBASE-CR4  IEEE Std 802.3ck-2022 1, 2         Tx reference   published
``802.3ck-2022-163-KR``    100GBASE-KR1, 200GBASE-KR2, 400GBASE-KR4  IEEE Std 802.3ck-2022 1, 2         TPn (93C)      published
``P802.3dj-D3.3-178-KR``   200GBASE-KR1 to 1.6TBASE-KR8              IEEE P802.3dj D3.3    L, H (A, B)  TPn (93C)      draft
``P802.3dj-D3.3-179-CR``   200GBASE-CR1 to 1.6TBASE-CR8              IEEE P802.3dj D3.3    L, H (HL..)  Tx reference   draft
``802.3ck-2022-120F-C2C``  100GAUI-1, 200GAUI-2, 400GAUI-4 C2C (and  IEEE Std 802.3ck-2022 1, 2         TPn (93C)      published
                           800GAUI-8, 1.6TAUI-16 C2C by the draft)
``P802.3dj-D3.3-176C-C2C`` 200GAUI-1 to 1.6TAUI-8 C2C                IEEE P802.3dj D3.3    L, H (A, B)  TPn (93C)      draft
``P802.3dj-D3.3-176D-C2M`` -host: 200GAUI-1 to 1.6TAUI-8 C2M,        IEEE P802.3dj D3.3    host test;   Tx reference   draft
                           the host's input; -module: the module's                         L, H
========================== ========================================= ===================== ============ ============== =========

A profile's parameters (:class:`~linkelf.profiles.base.Parameter`) carry their value, unit and source:

- the test: ``baud_gbd``, ``loss_frequency_ghz``, ``tests`` (each test's insertion loss range per class; :func:`tolerance_cases`),
  ``com_target_db``, ``rss_dfe4_min``, ``pattern`` (the clause's) and ``run_pattern`` (what a run sends), ``error_criterion``
  (``"fec_symbol_error_ratio"`` with its limit, or ``"annex_174a"`` with an error ratio profile of
  :mod:`linkelf.profiles.error_ratio`), ``prbs31q_criterion`` (what a PRBS31Q run is judged by, ``{"kind": "bit_error_ratio", "fec_divisor", "failure_fails_the_test"}`` where the clause gives PRBS31Q a bit error ratio of its
  own, IEEE Std 802.3ck-2022 163.9.3.5 j) and 120F.3.2.4 i); ``{"kind": "same"}`` where it is judged as the clause's other pattern,
  the draft's Annex 174A clauses; ``{"kind": "not permitted"}`` where the clause permits no PRBS31Q, Clause 162;
  :func:`linkelf.system.rx_interference.run_criterion`), ``test_transmitter`` (the constraints on the pattern generator),
  ``precoding``;
- the noise: ``noise_point`` (``"tpn"``, where Annex 93C's noise joins through S(nc), or ``"tx_test_reference"``),
  ``noise_calibration`` (``"rx_calibration"``: 93A.2's sigma_ne; ``"psd"``: the injected-noise spectrum of the 200 Gb/s
  receivers; ``"sigma_tx"``: Clause 162's sigma_TX at fixed settings), ``noise_shape`` (``"flat"`` or ``"highpass"``),
  ``f_hp_ghz``, ``nsd_constraint`` (``{"kind": "93C", "f_nsd1_ghz"}``, ``{"kind": "mask", "f1_ghz", "f2_ghz"}``, or None where the
  clause states none);
- the COM of the test system: ``com_profile`` (a catalog name, :mod:`linkelf.profiles.catalog`) and ``com_sheet`` (which of its
  sheets, by class), ``com_values`` (the sheet's entries the clause's exceptions set), ``com_values_by_class`` (where a class's
  COM table is the sheet's with entries of its own: Annex 176C's receiver class B), ``host_models`` (Clause 179, Table 179-23),
  ``tx_models`` (the transmitter models the clause allows), ``package_cases``, ``jitter`` (which measured spread and RMS, and Q),
  ``sndr_np``, ``rlm_from_measurement``, ``tx_characterization_profile`` (:mod:`linkelf.profiles.tx_characterization`),
  ``tr_rule`` and ``observation_bw_ghz``, and ``tr_measurement`` (how the clause measures the test transmitter's T_r that H_t
  takes, :func:`tr_measurement`; the default reading of Clause 178 and Annex 176C, and the package model's
  readings, :func:`tr_package_reading`);
- ``confidence`` (LinkElf's: a short run's verdict); ``document``, ``clause``, ``subclause``, ``interfaces``,
  ``status``, ``standard``.

P802.3dj D3.3 is an unapproved draft: its profiles have status ``"draft"``. :func:`linkelf.system.rx_interference.run_interference_tolerance`
runs a profile.

The chip-to-chip annexes follow their KR clause: 802.3ck-2022 Annex 120F by Annex 93C with its own exceptions (120F.3.2.4:
the FEC symbol error ratio at most 1e-4, SNR_TX with N_p = 11, J4u and Q4d), and P802.3dj D3.3 Annex 176C as Clause 178's test
(176C.6.4.5: the BLER of Annex 174A with Annex 176C's error ratio parameters, SNR_TX with N_p = 55).

The chip-to-module annex, P802.3dj D3.3 Annex 176D, tests the host and the module apart (176D.8.12): the host on one test
channel, the module on Test L and Test H, each case's class naming the component (``"host"``, ``"module"``). Its calibration is
Clause 179's in form (176D.8.12.2: the noise of Equation (179-18) at the Tx test reference, S(t) left out, SNR_TX the SNDR with
N_p = 55, A_DD and sigma_RJ from JH4u and JH_RMS), with the receiver model of Table 176D-6 (the host's package and partial host
channel; the module's device termination alone); 176D.8.12.3 states no constraint on the noise's density (``nsd_constraint`` None:
none judged).
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from importlib import resources
import json
from typing import NamedTuple

from linkelf.profiles.base import Parameter, Profile, ProfileConflict

__all__ = ["RxInterferenceEntry", "ToleranceCase", "NOISE_POINTS", "NOISE_CALIBRATIONS", "TR_TEST_POINTS", "TrMeasurement",
           "TR_PACKAGE_READINGS", "rx_interference_catalog", "rx_interference_profile", "tolerance_cases", "tolerance_case",
           "tr_measurement", "tr_package_reading"]

#: where a clause's noise joins
NOISE_POINTS = ("tpn", "tx_test_reference")
#: how a clause's noise level is found
NOISE_CALIBRATIONS = ("rx_calibration", "psd", "sigma_tx")
#: where a clause measures the test transmitter's transition time
TR_TEST_POINTS = ("tx_test_reference", "tp0v")
#: how the package model's measured side is read (:func:`tr_package_reading`): ``"163A.3.1.3"``, the step response of the
#: linear fit pulse at TP0v against v_f^(meas), as 163A.3.1.3 reads the reference side; ``"120G.3.1.4"``, the transition time of
#: 120G.3.1.4, as 163.9.3.5 e) is written
TR_PACKAGE_READINGS = ("163A.3.1.3", "120G.3.1.4")


@dataclass(frozen=True)
class RxInterferenceEntry:
    """One profile of the catalog."""

    name: str
    title: str
    document: str
    clause: str
    subclause: str
    interfaces: tuple[str, ...]
    status: str                            #: "published" or "draft"


class ToleranceCase(NamedTuple):
    """One test of a clause: ``test`` ("Test 1", "Test H", ...), ``cls`` (the receiver or host class, None where the clause has
    none), the test channel's insertion loss range ``il_min_db`` to ``il_max_db`` (None: no bound) at ``frequency_hz``, the cable
    assembly's where the clause states one, and ``source``."""

    test: str
    cls: str | None
    il_min_db: float | None
    il_max_db: float | None
    frequency_hz: float
    cable_il_min_db: float | None = None
    cable_il_max_db: float | None = None
    source: str = ""

    @property
    def label(self) -> str:
        """``"Test H, class A"``, or the test alone."""
        return self.test if self.cls is None else f"{self.test}, class {self.cls}"

    @property
    def target_db(self) -> float:
        """The loss a built channel aims at: the middle of the range, or 1 dB under a maximum alone."""
        if self.il_min_db is not None and self.il_max_db is not None:
            return 0.5 * (self.il_min_db + self.il_max_db)
        if self.il_max_db is not None:
            return self.il_max_db - 1.0
        return self.il_min_db + 1.0


@lru_cache(maxsize=1)
def _data() -> dict:
    text = resources.files("linkelf.profiles").joinpath("data", "rx_interference.json").read_text(encoding="utf-8")
    return json.loads(text)


def _freeze(v):
    """A JSON value as a profile holds it: lists as tuples, so a profile's values do not change under it."""
    if isinstance(v, list):
        return tuple(_freeze(x) for x in v)
    if isinstance(v, dict):
        return {k: _freeze(x) for k, x in v.items()}
    return v


def rx_interference_catalog() -> dict[str, RxInterferenceEntry]:
    """Every receiver interference tolerance profile, by name.

    Examples
    --------
    >>> c = rx_interference_catalog()
    >>> sorted(c)[:3], c["P802.3dj-D3.3-178-KR"].status, c["802.3ck-2022-163-KR"].subclause, c["802.3ck-2022-120F-C2C"].subclause
    (['802.3ck-2022-120F-C2C', '802.3ck-2022-162-CR', '802.3ck-2022-163-KR'], 'draft', '163.9.3.5', '120F.3.2.4')
    """
    return {p["name"]: RxInterferenceEntry(p["name"], p["title"], p["document"], p["clause"], p["subclause"], tuple(p["interfaces"]),
                                           p["status"]) for p in _data()["profiles"]}


def rx_interference_profile(name: str) -> Profile:
    """The profile ``name``: a standard profile whose parameters carry the clause's values and their sources.

    Parameters
    ----------
    name : str
        A name of :func:`rx_interference_catalog`.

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
    >>> p = rx_interference_profile("802.3ck-2022-163-KR")
    >>> p.value("com_target_db"), p.value("rss_dfe4_min"), p.value("nsd_constraint")["f_nsd1_ghz"], p.value("noise_point")
    (3.0, 0.05, 1.0, 'tpn')
    """
    entries = {p["name"]: p for p in _data()["profiles"]}
    if name not in entries:
        raise KeyError(f"no receiver interference tolerance profile {name!r}; the catalog has {sorted(entries)}")
    e = entries[name]
    params: dict[str, Parameter] = {k: Parameter(k, _freeze(v["value"]), v.get("unit", ""), v["source"]) for k, v in e["values"].items()}
    where = f"{e['document']} {e['subclause']}"
    params["document"] = Parameter("document", e["document"], "", where)
    params["clause"] = Parameter("clause", e["clause"], "", where)
    params["subclause"] = Parameter("subclause", e["subclause"], "", where)
    params["interfaces"] = Parameter("interfaces", tuple(e["interfaces"]), "", where)
    params["status"] = Parameter("status", e["status"], "", where)
    params["standard"] = Parameter("standard", where + (" (unapproved draft)" if e["status"] == "draft" else ""), "", where)
    p = Profile(name, "standard", params)
    _check(p)
    return p


def _check(p: Profile) -> None:
    if p.value("noise_point") not in NOISE_POINTS:
        raise ProfileConflict(f"{p.name}: noise_point is one of {NOISE_POINTS}, not {p.value('noise_point')!r}")
    if p.value("noise_calibration") not in NOISE_CALIBRATIONS:
        raise ProfileConflict(f"{p.name}: noise_calibration is one of {NOISE_CALIBRATIONS}, not {p.value('noise_calibration')!r}")
    if p.value("noise_shape") == "highpass" and not p.value("f_hp_ghz"):
        raise ProfileConflict(f"{p.name}: a high-pass noise needs f_hp_ghz")


def _profile(profile) -> Profile:
    p = rx_interference_profile(profile) if isinstance(profile, str) else profile
    if not isinstance(p, Profile) or "tests" not in p.parameters or "noise_calibration" not in p.parameters:
        raise ProfileConflict("give a receiver interference tolerance profile (linkelf.profiles.rx_interference) or its name")
    return p


def tolerance_cases(profile) -> tuple[ToleranceCase, ...]:
    """Every test of a profile, as :class:`ToleranceCase`, in the table's order.

    Examples
    --------
    >>> [(c.label, c.il_min_db, c.il_max_db) for c in tolerance_cases("P802.3dj-D3.3-178-KR")][2:]
    [('Test H, class A', 33.5, 34.5), ('Test H, class B', 30.0, 31.0)]
    """
    p = _profile(profile)
    f = float(p.value("loss_frequency_ghz")) * 1e9
    src = p.parameters["tests"].source

    def num(x):
        return None if x is None else float(x)

    return tuple(ToleranceCase(r["test"], r.get("class"), num(r.get("il_min_db")), num(r.get("il_max_db")), f, num(r.get("cable_il_min_db")),
                          num(r.get("cable_il_max_db")), src) for r in p.value("tests"))


def tolerance_case(profile, test: str, cls: str | None = None) -> ToleranceCase:
    """The test ``test`` of a profile, for class ``cls`` where the clause has classes.

    Raises
    ------
    ProfileConflict
        A test the clause does not have, a class it does not have for that test, or none given where it has several.

    Examples
    --------
    >>> tolerance_case("802.3ck-2022-163-KR", "Test 2").il_min_db, tolerance_case("P802.3dj-D3.3-179-CR", "Test H", "HH").il_max_db
    (27.5, 27.5)
    """
    p = _profile(profile)
    rows = [c for c in tolerance_cases(p) if c.test == test]
    if not rows:
        raise ProfileConflict(f"{p.name}: no test {test!r}; it has {sorted({c.test for c in tolerance_cases(p)})}")
    classes = [c.cls for c in rows]
    if cls is None:
        if len(rows) == 1:
            return rows[0]
        raise ProfileConflict(f"{p.name}: {test} depends on the class: give cls, one of {classes}")
    found = [c for c in rows if c.cls == cls]
    if not found:
        raise ProfileConflict(f"{p.name}: {test} has no class {cls!r}; it has {classes}")
    return found[0]


class TrMeasurement(NamedTuple):
    """How a clause measures the test transmitter's transition time T_r that H_t takes in the test channel's COM (``tr_measurement``): ``method`` (the subclause the clause names: IEEE Std 802.3-2022 120E.3.1.5, or IEEE Std 802.3ck-2022 120G.3.1.4,
    which is 120E.3.1.5 through 40 GHz), ``test_point`` (``"tx_test_reference"`` or ``"tp0v"``), ``equalizer`` (``"preset 1"``),
    ``observation_bw_hz`` (the 3 dB frequency of the fourth-order Bessel-Thomson response the waveform is observed through),
    ``reading`` (the reading taken where the text gives two, given or the profile's default, else None), ``package_rule`` (where a
    transmitter with the package model takes T_r by another rule: ``"163A.3.1.3"``, else None) and ``source``;
    ``package_readings`` (how that rule's measured side may be read, :data:`TR_PACKAGE_READINGS`; empty without a package rule) and
    ``default_package_reading`` (the one taken when none is given, :func:`tr_package_reading`)."""

    method: str
    test_point: str
    equalizer: str
    observation_bw_hz: float
    reading: str | None
    package_rule: str | None
    source: str
    package_readings: tuple = ()
    default_package_reading: str | None = None


def tr_measurement(profile, reading: str | None = None) -> TrMeasurement:
    """How the clause measures the test transmitter's T_r (``tr_measurement``), with the reading ``reading`` where the text gives two.

    Clauses 162 and 179 and Annex 176D name 802.3-2022 120E.3.1.5 at the Tx test reference with their own observation filter (40 GHz
    and 60 GHz); Clause 163 and Annex 120F name 802.3ck-2022 120G.3.1.4 (40 GHz) and, for a device of unknown S-parameters, the
    inverse of 163A.3.1.3. Clause 178 and Annex 176C name 120G.3.1.4 (178.9.3.4.2, 176C.6.4.5.2), whose response is 40 GHz, while
    their test setup's 60 GHz response measures the transmitter's output (178.9.3.4.1, 176C.6.4.5.1): the profile holds both
    readings, ``"test_system"`` (60 GHz), taken when none is given (the profile's ``default_reading``), and
    ``"cited"`` (40 GHz), taken when given.

    Raises
    ------
    ProfileConflict
        A profile with no ``tr_measurement``; a reading unknown, or given where the text gives one filter; none given where the text
        gives two and the profile states no default; package readings without a package rule, or not among
        :data:`TR_PACKAGE_READINGS`.

    Examples
    --------
    >>> t = tr_measurement("P802.3dj-D3.3-179-CR")
    >>> t.method, t.test_point, t.observation_bw_hz, t.reading
    ('120E.3.1.5', 'tx_test_reference', 60000000000.0, None)
    >>> tr_measurement("P802.3dj-D3.3-178-KR", "cited").observation_bw_hz, tr_measurement("802.3ck-2022-163-KR").package_rule
    (40000000000.0, '163A.3.1.3')
    >>> d = tr_measurement("P802.3dj-D3.3-178-KR")
    >>> d.reading, d.observation_bw_hz
    ('test_system', 60000000000.0)
    """
    p = _profile(profile)
    if "tr_measurement" not in p.parameters:
        raise ProfileConflict(f"{p.name}: the profile states no transition time measurement (tr_measurement)")
    v = dict(p.value("tr_measurement"))
    src = p.parameters["tr_measurement"].source
    readings = v.get("readings")
    if readings:
        if reading is None:
            reading = v.get("default_reading")
        if reading is None:
            raise ProfileConflict(f"{p.name}: the text gives two readings of the observation filter ({src}); give reading=, one of "
                                  f"{sorted(readings)}")
        if reading not in readings:
            raise ProfileConflict(f"{p.name}: no reading {reading!r}; the profile has {sorted(readings)}")
        bw = float(readings[reading])
    else:
        if reading is not None:
            raise ProfileConflict(f"{p.name}: the clause states one observation filter; no reading to choose ({reading!r} given)")
        bw = float(v["observation_bw_ghz"])
    if v["test_point"] not in TR_TEST_POINTS:
        raise ProfileConflict(f"{p.name}: tr_measurement's test point is one of {TR_TEST_POINTS}, not {v['test_point']!r}")
    rule = v.get("package_rule")
    package_readings = tuple(str(x) for x in (v.get("package_readings") or ()))
    default_package = v.get("default_package_reading")
    if rule is None and (package_readings or default_package is not None):
        raise ProfileConflict(f"{p.name}: package readings belong to a package rule; tr_measurement states none")
    if any(x not in TR_PACKAGE_READINGS for x in package_readings) or (default_package is not None
                                                                       and default_package not in package_readings):
        raise ProfileConflict(f"{p.name}: tr_measurement's package readings are among {TR_PACKAGE_READINGS} and the default one of "
                              f"them; not {list(package_readings)} with {default_package!r}")
    return TrMeasurement(str(v["method"]), str(v["test_point"]), str(v["equalizer"]), bw * 1e9, reading, rule, src, package_readings,
                         None if default_package is None else str(default_package))


def tr_package_reading(profile, package_reading: str | None = None) -> str:
    """How the package model's measured side is read: ``package_reading`` where given, else the profile's
    ``default_package_reading`` (:func:`tr_measurement`'s ``package_readings``).

    IEEE Std 802.3ck-2022 163.9.3.5 e) (and 120F.3.2.4 d), by it) sets the package model's T_r so that the reference transition time
    of 163A.3.1.3 equals the transition time measured at TP0v (see 120G.3.1.4). The two read one path differently:
    120E.3.1.5 takes its 100 % level from 1.5 UI to 2 UI after the edge, 163A.3.1.3 takes v_f^(ref), the level the step response
    reaches over N_v UI. ``"163A.3.1.3"`` (the default) reads the measured side by 163A.3.1.3's own method: the step
    response of the linear fit pulse p(k) measured at TP0v at preset 1 (163A.3.2.1) between 20 % and 80 % of v_f^(meas) (Equation
    (163A-7)), so both sides are read alike. ``"120G.3.1.4"`` reads it as written, which on the reference device itself finds no T_r.

    Raises
    ------
    ProfileConflict
        A clause with no package rule; a reading the profile does not hold; none given and no default.

    Examples
    --------
    >>> tr_package_reading("802.3ck-2022-163-KR"), tr_package_reading("802.3ck-2022-120F-C2C", "120G.3.1.4")
    ('163A.3.1.3', '120G.3.1.4')
    """
    p = _profile(profile)
    spec = tr_measurement(p)
    where = p.name
    if spec.package_rule is None:
        raise ProfileConflict(f"{where}: the clause sets no T_r for the package model from a measurement, so it has no package reading")
    chosen = spec.default_package_reading if package_reading is None else package_reading
    if chosen is None:
        raise ProfileConflict(f"{where}: give package_reading=, one of {list(spec.package_readings)}")
    if chosen not in spec.package_readings:
        raise ProfileConflict(f"{where}: no package reading {chosen!r}; the profile has {list(spec.package_readings)}")
    return str(chosen)
