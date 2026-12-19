"""Transmitter characterization as a system measurement: a transmitter's link captured at the clause's test point by the
time-domain engine, every measurement of :mod:`linkelf.core.analysis.tx_characterization`, and the verdict against the clause's
limits.

A builder of the system catalog, the counterpart of :func:`~linkelf.system.tdecq.run_tdecq` for the electrical
PAM4 transmitters. From a transmitter's link (its last block gives the waveform at the test point: TP0a, TP2 or TP0v, any
package, host channel or test fixture being the caller's blocks) and a profile (:mod:`linkelf.profiles.tx_characterization`):

.. code-block:: text

    transmitter -> RationalFilter (the test system's fourth-order Bessel-Thomson response, ``obs_bt4``)

:func:`run_tx_characterization` runs it for whole repetitions of the profile's pattern (PRBS13Q) after the link settles, one or
more captures; aligns each capture with its pattern (85.8.3.3.4); and :func:`characterize_captures` measures them:

- the reference clock recovery unit at the profile's corner over each capture
  (:func:`~linkelf.core.analysis.tx_characterization.recovered_clock_phase`, acquired within :data:`CAPTURE_REACH_UI` and
  followed, so that a jitter of several UI that the unit tracks is read; the levels for its thresholds read on it where it moves
  off the capture's grid); the capture read on that clock; the first repetitions, while the unit settles, left out;
- the mean of the repetitions (85.8.3.3.4 recommends averaging), interpolated to the clause's least M when the run's is
  smaller (162.9.4.1.1, 179.9.4.2.1), and its linear fit with N_p and D_p (85.8.3.3.5) on the amplitudes -1, -ES, ES, 1;
- R_LM, ES1 and ES2 (120D.3.1.2), SNDR (120D.3.1.6 with the clause's exceptions), and from the fit at preset 1, r(k), v_f, v_peak
  and R_peak (120D.3.1.4, 162.9.4.1.2, 179.9.4.2.2) and the normalized coefficients (162.9.4.1.1, 179.9.4.2.1);
- SNR_ISI (120D.3.1.7 with 162.9.4.3's or 179.9.4.4's exceptions; :func:`~linkelf.core.analysis.residual_isi.snr_isi`) on the
  fit's pulse with the profile's filter, N_b and time offset (:func:`snr_isi_filter`, :func:`measure_snr_isi`), at the setting
  measured and at any other settings given (``snr_isi_settings``): the highest over them is judged where the clause takes the
  transmit equalizer setting with the highest SNR_ISI (162, 163, 178, 179), the lowest where the limit holds at every setting
  (120D);
- the jitter quantities the profile names on each pattern it allows, the even-odd jitter at each corner it allows; where the
  clause lets one pattern or corner suffice, the verdict takes the smallest and the run reports each (J4u03, the J4u of
  120D.3.1.8.1 on the transitions R03 and F30 alone, for 802.3ck-2022 Annex 120F's C2C transmitter, 120F.3.1.6);
- the verdict: every limit row of the profile at the transmitter's setting, with its margin, and the rows not measured.

The preset-1 pulse r(k) comes from a second run of the link with the transmitter's FFE at preset 1 (:func:`preset1_link`),
unless the setting measured is preset 1 or ``reference`` gives it. The profile's values become numbers here, and only here.

**The KR clauses' differences at TP0v and TP5v** (IEEE Std 802.3ck-2022 Annex 163A, by 163.9.2.2, 163.9.2.4, 163.9.2.5 and
163.9.3.3; P802.3dj D3.3 178.9.2.3, 178.9.2.5 and 178.9.3.7, a draft; :mod:`linkelf.core.analysis.fixture_differences`). Given
the TP0 to TP0v fixture (``fixture=``: a measured network, or one modelled with the PCB trace model, :func:`pcb_trace_fixture`
and :func:`example_fixture`), the run computes the reference values through it (:func:`tx_fixture_reference`: the profile's
reference packages, the longest for v_f, v_peak and T_r, the least ERL over them) and from the preset-1 fit dv_f and dR_peak;
given also the transmitter's reflection at TP0v (``tp0v_reflection=``), dERL. Their limit rows (``dvf_v``, ``drpeak``,
``derl_db``) are checks like the others. :func:`rx_difference_erl` judges a receiver's reflection at TP5v through its fixture
against the profile's ``receiver_limits``.

The transmit equalizer's preset, initial-condition, step-size and range checks run their own states:
:func:`linkelf.system.tx_equalizer.run_tx_equalizer_checks`.

The chip-to-chip annexes run the same way at TP0v: 802.3ck-2022 Annex 120F with Clause 163's methods and its own
limits (Table 120F-1), P802.3dj D3.3 Annex 176C with Clause 178's (Table 176C-2), each with its reference packages for the
differences.

A closed eye: where a transition of the jitter table does not cross its threshold within a UI of the recovered clock
(a long channel at a preset), the run reports it in place of raising: the jitter quantities of that pattern are not measured,
with the reason naming the closed eye and the setting, and where the clause measures the output jitter (the profile's
``jitter_setting``: one setting compensating the channel, 162.9.4.7 and 179.9.4.7, or every setting, 120D.3.1.8); the linear
fit, v_f, R_peak, R_LM, SNDR and SNR_ISI are measured as on an open eye. A compliance report holds such a row not proven
(:mod:`linkelf.system.compliance`).
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass, field
from typing import Mapping, NamedTuple

import numpy as np

from linkelf.blocks.link import Link, LinkError
from linkelf.blocks.linear import RationalFilter
from linkelf.blocks.network import BoardNetwork, Network, PackageNetwork
from linkelf.blocks.transmitter import PamTransmitter
from linkelf.core.analysis import fixture_differences as D
from linkelf.core.analysis import residual_isi as R
from linkelf.core.analysis import tx_characterization as X
from linkelf.core.analysis.tdr import ErlSettings, reflection_erl
from linkelf.core.signal.analog.network import section_grid
from linkelf.core.signal.analog.sparams import S2p
from linkelf.core.analysis.optical.tdecq import capture as align_capture
from linkelf.core.operators.filters import bessel_thomson_zpk
from linkelf.core.signal.sources.symbols import prbs9q
from linkelf.core.types import Stimulus
from linkelf.engines._jitter_account import runs_already_tracked
from linkelf.engines.base import Result
from linkelf.engines.timedomain.symbols import pattern_period
from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.profiles.tx_characterization import tx_characterization_profile
from linkelf.system.config import ConfiguredLink, configure

__all__ = ["OBSERVATION_BLOCK", "QUANTITIES", "CAPTURE_REACH_UI", "TxCapture", "TxLimit", "TxCheck", "TxCharacterization",
           "TxCharacterizationRun", "at_setting",
           "FixtureSparams", "RxDifferenceErl", "tx_limits", "receiver_limits", "jitter_table", "snr_isi_filter", "measure_snr_isi",
           "fit_captures", "observation_link", "preset1_link",
           "pattern_stimulus", "reference_packages", "reference_transmitter", "reference_erl_settings", "package_network",
           "pcb_trace_fixture", "example_fixture", "fixture_sparams", "fixture_t_fx_s", "tx_fixture_reference", "tp0v_erl",
           "rx_difference_erl", "characterize_captures", "run_tx_characterization"]

#: the block the builder adds after the transmitter
OBSERVATION_BLOCK = "obs_bt4"

#: 3 dB frequency of the fourth-order Bessel-Thomson prototype 105 / theta_4(s), rad/s
_BT4_3DB = 2.1139176749042154

#: the quantities a run measures and a limit row may name (the differences of Annex 163A among them; J4u03, of 802.3ck-2022
#: Annex 120F)
QUANTITIES = ("vf_v", "vpeak_v", "rpeak", "rlm", "es1", "es2", "sndr_db", "snr_isi_db", "jrms_ui", "j4u_ui", "j3u_ui", "j3u03_ui",
              "eoj_ui", "jhrms_ui", "jh4u_ui", "eoj03_ui", "dvf_v", "drpeak", "derl_db", "j4u03_ui")

#: the differences of Annex 163A
_DIFFERENCES = ("dvf_v", "drpeak", "derl_db")

#: the jitter quantities, by name: how each is measured
_JITTER = ("jrms_ui", "j4u_ui", "j3u_ui", "j3u03_ui", "eoj_ui", "jhrms_ui", "jh4u_ui", "eoj03_ui", "j4u03_ui")

#: how far from its nominal boundaries a capture's first transitions may lie, UI, where the reference clock recovery unit's clock
#: is acquired (:func:`~linkelf.core.analysis.tx_characterization.recovered_clock_phase`): a run's capture is aligned on its last
#: repetitions, so a jitter the unit tracks moves its start by up to its peak-to-peak (5 UI at Case A of Table 162-17 and Table
#: 179-16, the largest of the jitter tolerance cases)
CAPTURE_REACH_UI = 8.0


class TxCapture(NamedTuple):
    """A capture for :func:`characterize_captures`: ``waveform``, whole repetitions of ``pattern`` aligned with it (85.8.3.3.4),
    ``samples_per_ui`` per UI; ``symbols``, one period, 0 to 3; ``pattern`` ("PRBS13Q" or "PRBS9Q"); ``first_ui``, the index of
    the transmitter's clock UI that carries the capture's first UI (it tells which UIs are even for the side of the even-odd
    offset, :attr:`EvenOdd.signed <linkelf.core.analysis.tx_characterization.EvenOdd>`; the even-odd jitter itself does not
    depend on it); ``baud_hz``."""

    waveform: np.ndarray
    samples_per_ui: int
    symbols: np.ndarray
    pattern: str
    first_ui: int = 0
    baud_hz: float | None = None


@dataclass(frozen=True)
class TxLimit:
    """One limit row: ``quantity`` (one of :data:`QUANTITIES`) at most (``"max"``) or at least (``"min"``) ``value``; ``setting``,
    the transmit equalizer setting the row applies at (None: any); ``unit``; ``source``.

    Examples
    --------
    >>> TxLimit("sndr_db", "min", 33.5, setting="preset 1").applies("PRESET 1"), TxLimit("rlm", "min", 0.95).applies("preset 3")
    (True, True)
    """

    quantity: str
    bound: str
    value: float
    unit: str = ""
    setting: str | None = None
    source: str = ""

    def __post_init__(self):
        if self.bound not in ("max", "min"):
            raise ValueError(f"a limit's bound is 'max' or 'min', not {self.bound!r}")
        if self.quantity not in QUANTITIES:
            raise ValueError(f"{self.quantity!r} is not a quantity a run measures: {QUANTITIES}")

    def applies(self, setting) -> bool:
        """Whether the row applies at this setting (a row with none applies at any)."""
        return self.setting is None or _norm(self.setting) == _norm(setting)


def _norm(setting) -> str:
    return " ".join(str(setting).lower().split())


@dataclass(frozen=True)
class TxCheck:
    """A limit applied: the ``measured`` value, the ``margin`` (positive inside the limit), ``passed``."""

    limit: TxLimit
    measured: float
    margin: float
    passed: bool


def tx_limits(profile) -> tuple[TxLimit, ...]:
    """The limit rows of a profile as :class:`TxLimit`.

    Examples
    --------
    >>> [(x.quantity, x.bound, x.value) for x in tx_limits("802.3ck-2022-162-CR")][:3]
    [('vf_v', 'min', 0.387), ('vf_v', 'max', 0.6), ('rpeak', 'min', 0.397)]
    """
    p = _profile(profile)
    return tuple(TxLimit(r["quantity"], r["bound"], float(r["value"]), r.get("unit", ""), r.get("setting"), r.get("source", ""))
                 for r in (dict(x) for x in p.value("limits")))


def receiver_limits(profile) -> tuple[TxLimit, ...]:
    """The receiver's limit rows of a KR profile as :class:`TxLimit`: the difference ERL at TP5v (802.3ck-2022 163.9.3.3, Table
    163-8; P802.3dj D3.3 178.9.3.7, Table 178-9); none for the other profiles.

    Examples
    --------
    >>> [(x.quantity, x.bound, x.value) for x in receiver_limits("802.3ck-2022-163-KR")], receiver_limits("802.3ck-2022-162-CR")
    ([('derl_db', 'min', -3.0)], ())
    """
    p = _profile(profile)
    return tuple(TxLimit(r["quantity"], r["bound"], float(r["value"]), r.get("unit", ""), r.get("setting"), r.get("source", ""))
                 for r in (dict(x) for x in p.value("receiver_limits")))


def _check(lim: TxLimit, x: float) -> TxCheck:
    margin = (lim.value - x) if lim.bound == "max" else (x - lim.value)
    return TxCheck(lim, float(x), float(margin), bool(margin >= 0))


def _profile(profile) -> Profile:
    p = tx_characterization_profile(profile) if isinstance(profile, str) else profile
    if not isinstance(p, Profile) or "fit_np" not in p.parameters:
        raise ProfileConflict("give a transmitter characterization profile (linkelf.profiles.tx_characterization) or its name")
    return p


def jitter_table(profile, pattern: str) -> X.TransitionTable:
    """The transition table a profile names for a pattern (Table 120D-4 for PRBS13Q, Table 162-13 for PRBS9Q).

    Raises
    ------
    ProfileConflict
        A pattern the profile does not allow for jitter.

    Examples
    --------
    >>> t = jitter_table("802.3ck-2022-162-CR", "PRBS9Q")
    >>> t.name, t.reference, len(t.rows), t.rows[0]
    ('IEEE Std 802.3ck-2022 Table 162-13', (3, 5), 12, Transition(label='R03', symbols='1000331', first=260, begins=263, ends=264, last=266, levels=(0, 3)))
    """
    p = _profile(profile)
    tables = p.value("jitter_tables")
    key = str(pattern).upper()
    if key not in tables:
        raise ProfileConflict(f"{p.name}: jitter is measured on {sorted(tables)}, not {pattern!r}")
    t = tables[key]
    rows = tuple(X.Transition(r["label"], r["symbols"], int(r["first"]), int(r["begins"]), int(r["ends"]), int(r["last"]),
                              tuple(int(v) for v in r["levels"])) for r in t["rows"])
    return X.TransitionTable(t["name"], t["pattern"], tuple(int(v) for v in t["reference"]), rows)


def snr_isi_filter(profile) -> R.ContinuousTimeFilter:
    """The continuous-time filter of a profile's SNR_ISI, its frequencies at the profile's signaling rate (``snr_isi_ctf``:
    Table 162-20, Table 179-24, Table 120D-8).

    Examples
    --------
    >>> c = snr_isi_filter("802.3ck-2022-162-CR")
    >>> c.f_z1_hz, c.f_p2_hz, c.f_p3_hz, c.g_dc_db[0], c.g_dc2_db[0], len(c.settings)
    (21250000000.0, 53125000000.0, 664062500.0, -20.0, -6.0, 147)
    >>> snr_isi_filter("802.3-2022-120D-C2C").f_p2_hz                       # 2 f_b of Table 120D-8
    53125000000.0
    """
    p = _profile(profile)
    c = p.value("snr_isi_ctf")
    return R.ctf_from_baud(float(p.value("baud_gbd")) * 1e9, f_z1=c["f_z1_baud"], f_z2=c["f_z2_baud"], f_p1=c["f_p1_baud"],
                           f_p2=c["f_p2_baud"], f_p3=c["f_p3_baud"], g_dc_db=tuple(c["g_dc_db"]), g_dc2_db=tuple(c["g_dc2_db"]))


def measure_snr_isi(fit: X.PeriodicLinearFit, profile) -> R.SnrIsi:
    """SNR_ISI of a linear fit by a profile's numbers: the filter (:func:`snr_isi_filter`), N_b (``snr_isi_nb``) and the time
    offset's half range (``snr_isi_offset_ui``), on the fit's pulse with its M, N_p and D_p
    (:func:`~linkelf.core.analysis.residual_isi.snr_isi`).

    Raises
    ------
    ValueError
        A fit whose N_p or D_p is not the profile's.
    """
    p = _profile(profile)
    if (fit.n_p, fit.d_p) != (int(p.value("fit_np")), int(p.value("fit_dp"))):
        raise ValueError(f"{p.name}: SNR_ISI is on the fit with N_p = {p.value('fit_np')} and D_p = {p.value('fit_dp')}, not "
                         f"{fit.n_p} and {fit.d_p}")
    return R.snr_isi(fit.pulse, fit.samples_per_ui, fit.n_p, fit.d_p, int(p.value("snr_isi_nb")),
                     baud_hz=float(p.value("baud_gbd")) * 1e9, ctf=snr_isi_filter(p), offset_ui=float(p.value("snr_isi_offset_ui")))


def pattern_stimulus(pattern: str) -> Stimulus:
    """The time-domain stimulus of an IEEE 802.3 test pattern: PRBS13Q by 802.3's registers, PRBS9Q as its symbols
    (:func:`~linkelf.core.signal.sources.symbols.prbs9q`).

    Examples
    --------
    >>> pattern_stimulus("PRBS13Q").convention, pattern_stimulus("PRBS9Q").symbols.size
    ('802.3', 511)
    """
    key = str(pattern).upper()
    if key == "PRBS13Q":
        return Stimulus("PRBS13Q", convention="802.3")
    if key == "PRBS9Q":
        return Stimulus("symbols", symbols=prbs9q())
    raise ValueError(f"the transmitter measurements run PRBS13Q or PRBS9Q, not {pattern!r}")


def observation_link(tx: Link, profile) -> Link:
    """The transmitter's link with the test system's fourth-order Bessel-Thomson response after its last block
    (:data:`OBSERVATION_BLOCK`), at the profile's ``observation_bw_ghz`` (None: none added). Not an edit of the transmitter: a
    new link, as the TDECQ builder's reference receiver is, so a run of it records no edit.

    Raises
    ------
    LinkError
        A transmitter whose last block gives no voltage waveform, or that holds a block named :data:`OBSERVATION_BLOCK`.
    """
    p = _profile(profile)
    last = tx.blocks[tx.through[-1]]
    if getattr(last, "output_domain", "V") == "field":
        raise LinkError(f"the transmitter's last block {tx.through[-1]!r} gives an optical field: the electrical measurements take a "
                        "voltage")
    if OBSERVATION_BLOCK in tx.blocks:
        raise LinkError(f"the transmitter holds a block named {OBSERVATION_BLOCK!r}, the observation filter's name")
    bw = p.value("observation_bw_ghz")
    if bw is None:
        return tx
    tb = next(b.timebase for b in tx.blocks.values() if getattr(b, "timebase", None) is not None)
    obs = RationalFilter(OBSERVATION_BLOCK, bessel_thomson_zpk(float(bw) * 1e9 / _BT4_3DB, 4), tb)
    return dataclasses.replace(tx, blocks={**tx.blocks, OBSERVATION_BLOCK: obs}, through=tuple(tx.through) + (OBSERVATION_BLOCK,),
                               aggressors=list(tx.aggressors), routes=list(tx.routes))


def _pulse_mode_note(tx: Link) -> list[str]:
    """A warning for a transmitter in ``jitter_mode="pulse"`` with jitter: the characterization reads jitter on
    edges, and pulse mode moves whole pulses, an edge by (a_k tau_k - a_(k-1) tau_(k-1)) / (a_k - a_(k-1)) for the levels a and
    offsets tau either side of it, so the measured J_RMS, J3u/J4u and EOJ are not the values given to the block."""
    out = []
    for n in tx.through:
        el = tx.blocks[n]
        if isinstance(el, PamTransmitter) and not el.bypass and el.has_jitter and el.jitter_mode == "pulse":
            out.append(f"{n}: its jitter is in jitter_mode='pulse', which moves each symbol's whole pulse, and the jitter measured "
                       "here is read on edges: an edge moves by (a_k tau_k - a_(k-1) tau_(k-1)) / (a_k - a_(k-1)), so a white random "
                       "jitter reads 0.707 of its value on NRZ (on PAM4 0.71 to 1.58 by transition), and an even-odd jitter reads "
                       "twice its value on transitions between adjacent outer levels and 0 between the outer two; "
                       "use jitter_mode='edge' for a transmitter whose stated jitter is what a scope reads on its edges")
    return out


def _transmitter(tx: Link) -> str:
    found = [n for n in tx.through if isinstance(tx.blocks[n], PamTransmitter)]
    if len(found) != 1:
        raise LinkError(f"the link has {len(found)} PamTransmitter blocks on its through path: give the preset-1 link (reference=)")
    return found[0]


def preset1_link(tx: Link, profile) -> Link:
    """The transmitter's link with its FFE at preset 1: c(0) = 1 and every other tap 0 (802.3ck-2022 Table 162-12, P802.3dj D3.3
    Table 179-8), the reference r(k) of the normalized coefficients.

    The transmitter is the one :class:`~linkelf.blocks.transmitter.PamTransmitter` on the through path; its taps are the clause's
    c(first) to c(last) (``tx_taps``, five for Clauses 162, 163, 178 and 179), c(0) at index -first, or a single tap.

    Raises
    ------
    LinkError
        No single PamTransmitter; a Tx FFE given as a block (a 2D LUT has no preset 1 here); taps of another length.
    """
    p = _profile(profile)
    name = _transmitter(tx)
    block = tx.blocks[name]
    if block.ffe is not None or block.dpd_on:
        raise LinkError(f"{name}: a Tx FFE given as a block or a DPD has no preset 1 here: give the preset-1 link (reference=)")
    n = np.asarray(block.ffe_taps).size
    span = p.value("tx_taps")
    if n == 1:
        taps = [1.0]
    elif span is not None and n == int(span[1]) - int(span[0]) + 1:
        taps = [0.0] * n
        taps[-int(span[0])] = 1.0
    else:
        raise LinkError(f"{name}: {n} FFE taps are not the clause's c({span[0] if span else '?'}) to c({span[1] if span else '?'}): "
                        "give the preset-1 link (reference=)")
    return tx.with_settings({f"{name}.ffe_taps": taps})


# ------------------------------------------------------------------ the KR clauses' differences (Annex 163A)

def _kr(p: Profile) -> Profile:
    if "reference_packages" not in p.parameters:
        raise ProfileConflict(f"{p.name}: the differences of Annex 163A are the KR clauses' (163, 178); this profile has no reference "
                              "packages")
    return p


def _package_class(p: Profile, package_class) -> str:
    classes = p.value("reference_packages")
    if package_class is None:
        if len(classes) == 1:
            return next(iter(classes))
        raise ProfileConflict(f"{p.name}: give the package class the device adheres to (package_class=): {sorted(classes)}")
    if package_class not in classes:
        raise ProfileConflict(f"{p.name}: no reference package class {package_class!r}; the profile has {sorted(classes)}")
    return package_class


def reference_packages(profile, side="tx", package_class=None) -> dict[str, D.DevicePackage]:
    """A KR profile's reference packages as :class:`~linkelf.core.analysis.fixture_differences.DevicePackage`, die side first, by
    name (``"Test 1"``, ``"Test 2"``): the transmitter's (``side="tx"``) or the receiver's (``"rx"``) line lengths, of the class
    the device adheres to (P802.3dj D3.3 Table 178-14's ``"class A"`` or ``"class B"``; Clause 163 has one).

    Raises
    ------
    ProfileConflict
        A profile with no reference packages; a class it does not have, or none given where it has several.

    Examples
    --------
    >>> pk = reference_packages("802.3ck-2022-163-KR")
    >>> {k: v.lines for k, v in pk.items()}
    {'Test 1': ((12.0, 87.5), (1.8, 92.5)), 'Test 2': ((31.0, 87.5), (1.8, 92.5))}
    >>> reference_packages("P802.3dj-D3.3-178-KR", "rx", "class B")["Test 2"].lines[0], pk["Test 1"].c_d_f
    ((29.0, 87.5), (1.2e-13,))
    """
    p = _kr(_profile(profile))
    if side not in ("tx", "rx"):
        raise ValueError(f"side is 'tx' or 'rx', not {side!r}")
    c = p.value("reference_packages")[_package_class(p, package_class)]
    out = {}
    for test, lengths in c[f"{side}_lengths_mm"].items():
        if len(lengths) != len(c["z_c_ohm"]):
            raise ProfileConflict(f"{p.name}: {test} gives {len(lengths)} line lengths for {len(c['z_c_ohm'])} impedances")
        out[test] = D.DevicePackage(tuple(float(x) / 1e9 for x in c["c_d_nf"]), tuple(float(x) / 1e9 for x in c["l_s_nh"]),
                                    float(c["c_b_nf"]) / 1e9, tuple((float(z), float(zc)) for z, zc in zip(lengths, c["z_c_ohm"])),
                                    float(c["c_p_nf"]) / 1e9,
                                    (float(c["gamma0_per_mm"]), float(c["a1_sqrt_ns_per_mm"]), float(c["a2_ns_per_mm"])),
                                    float(c["tau_ns_per_mm"]), test)
    return out


def reference_transmitter(profile) -> D.ReferenceTransmitter:
    """A KR profile's reference transmitter of 163A.3.1: f_b, M, R_d, T_r, f_r, A_v, N_v, D_p and R_0.

    Examples
    --------
    >>> t = reference_transmitter("802.3ck-2022-163-KR")
    >>> t.t_r_s, t.f_r_hz, t.a_v_v, t.n_v, t.d_p, t.r_d_ohm
    (7.5e-12, 39843750000.0, 0.413, 200, 4, 50.0)
    """
    p = _kr(_profile(profile))
    return D.ReferenceTransmitter(float(p.value("baud_gbd")) * 1e9, int(p.value("reference_samples_per_ui")),
                                  float(p.value("reference_rd_ohm")), float(p.value("reference_tr_ns")) / 1e9,
                                  float(p.value("reference_fr_ghz")) * 1e9, float(p.value("reference_av_v")),
                                  int(p.value("difference_nv")), int(p.value("reference_dp")), float(p.value("reference_r0_ohm")))


def reference_erl_settings(profile, *, t_fx_s=0.0) -> ErlSettings:
    """A KR profile's ERL numbers (Table 163-7 with Table 163-11; Table 178-8 with Tables 178-14 and 178-15), with T_fx.

    Examples
    --------
    >>> s = reference_erl_settings("P802.3dj-D3.3-178-KR")
    >>> s.n_ui, s.n_bx, round(s.t_r_s * 1e12, 9), s.der0, s.z_t_ohm, s.tukey
    (400, 16, 5.0, 0.0002, 46.25, True)
    """
    p = _kr(_profile(profile))
    e = p.value("reference_erl")
    return ErlSettings(float(p.value("baud_gbd")) * 1e9, int(e["samples_per_ui"]), float(e["t_r_ns"]) / 1e9, float(e["f_r_ghz"]) * 1e9,
                       int(e["n_ui"]), int(e["n_bx"]), float(e["rho_x"]), float(e["beta_x_ghz"]), float(t_fx_s), bool(e["tukey"]),
                       int(e["n_levels"]), float(e["der0"]), float(e["z_t_ohm"]))


def package_network(package: D.DevicePackage, name="package", *, z0_ohm=50.0, flip=False) -> PackageNetwork:
    """A device package as a network block of a link (:class:`~linkelf.blocks.network.PackageNetwork`), the same network as
    :func:`~linkelf.core.analysis.fixture_differences.device_package_s2p`: a transmitter modelled with a clause's reference
    package, or a receiver's (``flip=True``: the die on port 2).

    Examples
    --------
    >>> pk = reference_packages("802.3ck-2022-163-KR")["Test 1"]
    >>> net = package_network(pk)
    >>> f = np.array([1e9, 2e9, 3e9])
    >>> bool(np.array_equal(net.two_port(f).s21, D.device_package_s2p(f, pk).s21))
    True
    """
    s = D.package_segments(package)
    return PackageNetwork(name, s.length_mm, s.z_pkg_ohm, tuple(package.gamma_coeffs_per_mm), float(package.tau_ns_per_mm),
                          s.c_pad_f, s.c_ball_f, s.l_comp_h, s.c_bump_f, float(z0_ohm), flip)


def pcb_trace_fixture(profile, length_mm, *, c0_f=None, c1_f=None, name="fixture") -> BoardNetwork:
    """A fixture modelled with the PCB trace model of 802.3ck-2022 162.11.7.1 (Table 162-21, Equation (162-23)): C_0, a line of
    ``length_mm``, C_1, port 1 at TP0 (the device), port 2 at TP0v.

    Parameters
    ----------
    profile : Profile or str
        A KR profile (its ``pcb_trace_model``).
    length_mm : float
        z_p.
    c0_f, c1_f : float, optional
        The capacitances at the device and at the far end; None: Table 162-21's.
    name : str, default "fixture"

    Examples
    --------
    >>> b = pcb_trace_fixture("802.3ck-2022-163-KR", 110.3)
    >>> b.length_mm, b.c_near_f, b.c_far_f, b.z_c_ohm
    (110.3, 2.9e-14, 1.9e-14, 100.0)
    """
    p = _kr(_profile(profile))
    m = p.value("pcb_trace_model")
    return BoardNetwork(name, float(length_mm), float(m["z_c_ohm"]),
                        (float(m["gamma0_per_mm"]), float(m["a1_sqrt_ns_per_mm"]), float(m["a2_ns_per_mm"])), float(m["tau_ns_per_mm"]),
                        float(m["c0_nf"]) / 1e9 if c0_f is None else float(c0_f),
                        float(m["c1_nf"]) / 1e9 if c1_f is None else float(c1_f), float(m["z0_ohm"]))


def example_fixture(profile="802.3ck-2022-163-KR", name="fixture") -> BoardNetwork:
    """The example test fixture of 802.3ck-2022 Annex 163B (163B.2): the PCB trace model with z_p = 71 mm and C_0 = C_1 = 0, 2.8 dB
    of insertion loss at 26.5625 GHz (Equation (163B-1)). P802.3dj D3.3 178.9.2.2 names the same annex for an example.

    Examples
    --------
    >>> f = example_fixture()
    >>> f.length_mm, f.c_near_f, f.c_far_f
    (71.0, 0.0, 0.0)
    """
    p = _kr(_profile(profile))
    e = p.value("example_fixture")
    return pcb_trace_fixture(p, float(e["length_mm"]), c0_f=float(e["c0_nf"]) / 1e9, c1_f=float(e["c1_nf"]) / 1e9, name=name)


class FixtureSparams(NamedTuple):
    """A fixture's S-parameters as the difference methods take them: ``f_hz`` (uniform), ``s`` (port 1 toward the device at TP0,
    or toward the instrument at TP5v for the receiver), ``z0_ohm`` (single-ended reference)."""

    f_hz: np.ndarray
    s: S2p
    z0_ohm: float


def fixture_sparams(fixture, profile, *, link: Link | None = None) -> FixtureSparams:
    """A fixture's S-parameters on its grid: a measured network's own frequencies, or for a computed one (the trace model) the
    profile's ``computed_fixture_grid`` (from 0 Hz in steps of 10 MHz to three times the signaling rate).

    Parameters
    ----------
    fixture : Network or str
        A two-port network block (:class:`~linkelf.blocks.network.TouchstoneNetwork`,
        :class:`~linkelf.blocks.network.S2pNetwork`, :class:`~linkelf.blocks.network.BoardNetwork`, ...), or the name of one in
        ``link``.
    profile : Profile or str
    link : Link, optional
        Where a name is looked up.

    Raises
    ------
    ValueError, LinkError
        A name with no link or not in it; a block with no two-port view; a grid that is not uniform or has fewer than three
        frequencies; a reference other than the profile's R_0.
    """
    p = _kr(_profile(profile))
    if isinstance(fixture, str):
        if link is None or fixture not in link.blocks:
            raise LinkError(f"no block {fixture!r} in the link to take the fixture from")
        fixture = link.blocks[fixture]
    if not isinstance(fixture, Network) or "two_port" not in fixture.views:
        raise ValueError(f"the fixture is a two-port network block, not {type(fixture).__name__}")
    grid = fixture.measured_f_hz
    if grid is None:
        g = p.value("computed_fixture_grid")
        step = float(g["f_step_ghz"]) * 1e9
        top = step * math.ceil(float(g["f_max_baud"]) * float(p.value("baud_gbd")) * 1e9 / step - 1e-9)   # a whole number of steps
        grid = section_grid([], top, step)
    f = np.asarray(grid, dtype=float).ravel()
    step = np.diff(f)
    if f.size < 3 or not np.allclose(step, step[0], rtol=1e-6, atol=0.0) or not step[0] > 0:
        raise ValueError("the fixture's frequencies are uniform and increasing, at least three: measure it on a uniform grid")
    z0 = float(getattr(fixture, "z0_ohm", 50.0))
    r0 = float(p.value("reference_r0_ohm"))
    if not math.isclose(z0, r0):
        raise ValueError(f"{p.name}: the fixture's S-parameters are normalized to R_0 = {r0:g} ohm (single-ended), not {z0:g} ohm")
    return FixtureSparams(f, fixture.two_port(f), z0)


def fixture_t_fx_s(fixture: FixtureSparams, profile) -> float:
    """T_fx: twice the fixture's delay (163.9.2.2, 163.9.3.3, 178.9.2.3, 178.9.3.7), the delay read as the profile's
    ``fixture_delay`` says (:func:`~linkelf.core.analysis.fixture_differences.fixture_delay_s`)."""
    p = _kr(_profile(profile))
    rule = p.value("fixture_delay")
    if rule != "impulse_peak":
        raise ProfileConflict(f"{p.name}: no fixture delay rule {rule!r}; built: 'impulse_peak'")
    return 2.0 * D.fixture_delay_s(fixture.s, fixture.f_hz, float(p.value("baud_gbd")) * 1e9,
                                   int(p.value("reference_erl")["samples_per_ui"]))


def tx_fixture_reference(profile, fixture, *, package_class=None, t_fx_s=None, link: Link | None = None) -> D.TxReference:
    """The transmitter's reference values of 163A.3.1 through a fixture, with a KR profile's numbers
    (:func:`~linkelf.core.analysis.fixture_differences.tx_reference`): v_f, v_peak and T_r from the longest reference package,
    ERL^(ref) the least over them, with T_fx twice the fixture's delay unless given.

    Parameters
    ----------
    profile : Profile or str
    fixture : Network, str or FixtureSparams
        The TP0 to TP0v fixture (:func:`fixture_sparams`).
    package_class : str, optional
        The class the transmitter adheres to (Clause 178: ``"class A"`` or ``"class B"``).
    t_fx_s : float, optional
    link : Link, optional
        Where a fixture's name is looked up.
    """
    p = _kr(_profile(profile))
    fx = fixture if isinstance(fixture, FixtureSparams) else fixture_sparams(fixture, p, link=link)
    tfx = fixture_t_fx_s(fx, p) if t_fx_s is None else float(t_fx_s)
    return D.tx_reference(fx.f_hz, fx.s, reference_packages(p, "tx", package_class), reference_transmitter(p),
                          reference_erl_settings(p, t_fx_s=tfx), z0_ohm=fx.z0_ohm)


def _reflection_on(reflection, fx: FixtureSparams, what: str) -> np.ndarray:
    r = np.asarray(reflection).ravel()
    if r.size != fx.f_hz.size:
        raise ValueError(f"the {what} reflection has {r.size} values; the fixture's grid has {fx.f_hz.size} frequencies")
    return r


def tp0v_erl(profile, fixture, tp0v_reflection, *, t_fx_s=None, link: Link | None = None):
    """ERL^(meas) at TP0v: 93A.5 with a KR profile's numbers on the transmitter's measured reflection at TP0v, given on the
    fixture's frequencies in its reference (:func:`~linkelf.core.analysis.tdr.reflection_erl`).

    Returns
    -------
    ReflectionErl
    """
    p = _kr(_profile(profile))
    fx = fixture if isinstance(fixture, FixtureSparams) else fixture_sparams(fixture, p, link=link)
    tfx = fixture_t_fx_s(fx, p) if t_fx_s is None else float(t_fx_s)
    return reflection_erl(_reflection_on(tp0v_reflection, fx, "TP0v"), fx.f_hz, reference_erl_settings(p, t_fx_s=tfx),
                          z_ref_ohm=fx.z0_ohm)


@dataclass(frozen=True)
class RxDifferenceErl:
    """A receiver's difference ERL at TP5v (163A.4.1.2, :func:`rx_difference_erl`): ``derl_db`` = ``erl_meas_db`` - ``erl_ref_db``;
    ``reference``, the :class:`~linkelf.core.analysis.fixture_differences.RxReference`; ``measured``, the
    :class:`~linkelf.core.analysis.tdr.ReflectionErl` of the receiver's reflection; ``t_fx_s``, the T_fx of the measured ERL;
    ``checks``, the profile's receiver limits applied; ``package_class``."""

    derl_db: float
    erl_meas_db: float
    erl_ref_db: float
    reference: D.RxReference
    measured: object
    t_fx_s: float
    checks: tuple
    package_class: str

    @property
    def passed(self) -> bool | None:
        """Whether every check passes (None without checks)."""
        return None if not self.checks else all(c.passed for c in self.checks)


def rx_difference_erl(profile, fixture, tp5v_reflection, *, package_class=None, t_fx_s=None,
                      link: Link | None = None) -> RxDifferenceErl:
    """A receiver's difference ERL at TP5v and its verdict (802.3ck-2022 163.9.3.3; P802.3dj D3.3 178.9.3.7, a draft).

    ERL^(meas) by 93A.5 from the receiver's measured reflection at TP5v with T_fx twice the delay from TP5v to TP5; ERL^(ref)
    through the same fixture with the profile's receiver packages and T_fx = 0 (163A.4.1.1,
    :func:`~linkelf.core.analysis.fixture_differences.rx_reference`); dERL = ERL^(meas) - ERL^(ref) (Equation (163A-11)),
    judged against the profile's ``receiver_limits``.

    Parameters
    ----------
    profile : Profile or str
        A KR profile.
    fixture : Network, str or FixtureSparams
        The receiver's fixture, port 1 at TP5v, port 2 at TP5 (the device).
    tp5v_reflection : array_like
        The receiver's reflection at TP5v, on the fixture's frequencies and in its reference.
    package_class : str, optional
        The receiver class (Clause 178).
    t_fx_s : float, optional
        T_fx of the measured ERL; None: twice the fixture's delay.
    link : Link, optional

    Returns
    -------
    RxDifferenceErl
    """
    p = _kr(_profile(profile))
    fx = fixture if isinstance(fixture, FixtureSparams) else fixture_sparams(fixture, p, link=link)
    cls = _package_class(p, package_class)
    tfx = fixture_t_fx_s(fx, p) if t_fx_s is None else float(t_fx_s)
    settings = reference_erl_settings(p, t_fx_s=tfx)
    ref = D.rx_reference(fx.f_hz, fx.s, reference_packages(p, "rx", cls), float(p.value("rx_reference_rd_ohm")), settings,
                         z0_ohm=fx.z0_ohm, r0_ohm=float(p.value("reference_r0_ohm")))
    meas = reflection_erl(_reflection_on(tp5v_reflection, fx, "TP5v"), fx.f_hz, settings, z_ref_ohm=fx.z0_ohm)
    derl = D.difference_erl(meas.erl_db, ref.erl_db)
    checks = tuple(_check(lim, derl) for lim in receiver_limits(p) if lim.quantity == "derl_db")
    return RxDifferenceErl(derl, float(meas.erl_db), float(ref.erl_db), ref, meas, tfx, checks, cls)


# ------------------------------------------------------------------ the measurement on captures

@dataclass(frozen=True)
class TxCharacterization:
    """What :func:`characterize_captures` measures.

    Attributes
    ----------
    quantities : mapping of str to float
        Every value of :data:`QUANTITIES` measured (the jitter at its best allowed pattern and corner), and ``es``,
        ``sigma_e``, ``sigma_n``, ``signal``.
    checks : tuple of TxCheck
        The profile's limit rows at ``setting``.
    not_measured : tuple of dict
        The profile's rows a run does not measure, and limit rows at this setting whose quantity was not measured.
    fit, reference_fit : PeriodicLinearFit
        The linear fit at the setting measured, and at preset 1 (None without one).
    linearity, steady_state, coefficients, noise, sndr
        The parts (:mod:`linkelf.core.analysis.tx_characterization`); ``steady_state`` and ``coefficients`` None without a
        reference, ``coefficients`` None for a clause without them.
    jitter : mapping
        Per pattern: ``times`` (TransitionTimes at the profile's corner), ``values`` (each jitter quantity measured on it),
        ``eoj`` (per corner, the EvenOdd), ``spreads`` and ``slope_fits``.
    setting : str
    warnings : tuple of str
    differences : TxDifferences or None
        The differences of Annex 163A (:func:`~linkelf.core.analysis.fixture_differences.tx_differences`): with a fixture's
        reference and the preset-1 fit; ``derl_db`` also needs ERL^(meas).
    fixture_reference : TxReference or None
        The reference values through the fixture (:func:`tx_fixture_reference`).
    snr_isi : SnrIsi or None
        SNR_ISI at the setting measured (:func:`measure_snr_isi`).
    snr_isi_by_setting : mapping of str to SnrIsi
        SNR_ISI at each setting measured for it, the setting measured first; ``quantities["snr_isi_db"]`` is their highest
        (the profile's ``snr_isi_settings`` "highest") or lowest ("every").
    closed_eye : mapping of str to str
        Per pattern whose eye is closed (a transition of its table not crossing its threshold within a UI of the clock:
        :class:`~linkelf.core.analysis.tx_characterization.NoCrossing`), the reason, naming the setting. Its jitter quantities are
        not measured: absent from ``quantities`` and ``jitter``, and each limit row of them at this setting is in ``not_measured``
        with ``closed_eye`` True and a ``why`` that says where the clause measures the jitter (``jitter_setting``). Empty on an
        open eye.
    """

    quantities: Mapping[str, float]
    checks: tuple
    not_measured: tuple
    fit: X.PeriodicLinearFit
    reference_fit: X.PeriodicLinearFit | None
    linearity: X.SignalLevels
    steady_state: X.SteadyState | None
    coefficients: X.TxCoefficients | None
    noise: X.LowSlopeNoise
    sndr: X.SndrTerms
    jitter: Mapping[str, Mapping]
    setting: str
    warnings: tuple = ()
    differences: D.TxDifferences | None = None
    fixture_reference: D.TxReference | None = None
    snr_isi: R.SnrIsi | None = None
    snr_isi_by_setting: Mapping[str, R.SnrIsi] = field(default_factory=dict)
    closed_eye: Mapping[str, str] = field(default_factory=dict)

    @property
    def passed(self) -> bool | None:
        """Whether every check passes (None without checks). On a closed eye whose jitter limit rows at this setting are not
        measured (``not_measured`` with ``closed_eye``), a run with no failing check is None, never True."""
        if not self.checks:
            return None
        if not all(c.passed for c in self.checks):
            return False
        return None if any(m.get("closed_eye") for m in self.not_measured) else True


def _settle_repetitions(p: Profile, baud_hz: float, corner_hz: float, period: int) -> int:
    tc = baud_hz / (2.0 * math.pi * corner_hz)
    return int(math.ceil(float(p.value("cru_settle_time_constants")) * tc / period))


def _check_capture(c: TxCapture, baud_hz: float) -> TxCapture:
    if c.baud_hz is not None and not math.isclose(float(c.baud_hz), baud_hz, rel_tol=1e-6):
        raise ValueError(f"a capture at {c.baud_hz:g} Bd, the profile's rate is {baud_hz:g} Bd")
    return c


class _Pattern(NamedTuple):
    waveform: np.ndarray            # the repetitions kept, on the recovered clock, pooled over captures
    times: dict                     # corner (Hz) -> TransitionTimes pooled over captures; empty where the eye is closed
    levels: np.ndarray
    skipped: int
    closed: str | None = None       # why the transitions are not read (a closed eye), None where they are
    no_clock: bool = False          # no clock recovered at all: the capture read on its own grid


def _measure_pattern(caps, p: Profile, table: X.TransitionTable | None, corners_hz, baud_hz) -> _Pattern:
    """The captures of one pattern: each read on the recovered clock at the profile's corner, its first repetitions left out; the
    transitions' times at each corner (with a table).

    The clock is followed from the delay where the capture's first UIs match their symbols, within :data:`CAPTURE_REACH_UI`; the
    thresholds are the capture's levels, or, where the clock moves off the capture's grid (a jitter the reference unit tracks of more
    than :data:`~linkelf.core.analysis.tx_characterization.ON_GRID_UI`), the levels read on that clock
    (:func:`~linkelf.core.analysis.tx_characterization.capture_clock`); every corner's clock takes the same levels.

    A closed eye (:class:`~linkelf.core.analysis.tx_characterization.NoCrossing`: a transition's crossing not found, at any corner,
    in any capture) leaves the pattern with no transition times and its reason in ``closed``; the waveform and the levels are read
    as before. Where no clock is recovered at all (no transition crosses near its boundary), the captures are read on their own grid,
    as aligned with their symbols (``no_clock``). Every other refusal stands."""
    main_hz = float(p.value("cru_corner_mhz")) * 1e6
    m, sym = caps[0].samples_per_ui, np.asarray(caps[0].symbols)
    if any(c.samples_per_ui != m or not np.array_equal(np.asarray(c.symbols), sym) for c in caps):
        raise ValueError("the captures of one pattern have one samples_per_ui and one period of symbols")
    period = sym.size
    skip = max(_settle_repetitions(p, baud_hz, f, period) for f in {main_hz, *corners_hz})
    kept, times = [], {f: [] for f in {main_hz, *corners_hz}}
    closed, no_clock = None, False
    for c in caps:
        y = np.asarray(c.waveform, dtype=float).ravel()
        k = X._whole(y, m, period, "capture")
        if k <= skip:
            raise ValueError(f"a capture of {k} repetitions leaves none after the {skip} the clock recovery settles in: capture more")
        if len(caps) > 1 and (k - skip) % 2:
            raise ValueError(f"captures pooled for the even-odd jitter keep an even number of repetitions each, not {k - skip}: the "
                             "parity of a transition's UI alternates from one repetition to the next")
        try:
            main = X.capture_clock(y, m, sym, baud_hz, main_hz, reach_ui=CAPTURE_REACH_UI)
        except X.NoCrossing as e:
            closed, no_clock = closed or str(e), True
            kept.append(y[skip * period * m:])
            continue
        lv = main.levels
        clocks = {main_hz: main.clock}
        if table is not None and closed is None:
            try:
                for f in times:
                    if f != main_hz:
                        clocks[f] = X.recovered_clock_phase(y, m, sym, lv, baud_hz, f, reach_ui=CAPTURE_REACH_UI)
                for f, clk in clocks.items():
                    times[f].append(X.transition_times(y, m, sym, table, lv, clock=clk, skip_repetitions=skip))
            except X.NoCrossing as e:
                closed = str(e)
        on = X.on_recovered_clock(y, m, clocks[main_hz].phase)
        kept.append(on[skip * period * m:])
    wave = np.concatenate(kept)
    levels = X.mean_signal_levels(wave, m, sym)
    pooled = {}
    for f, ts in times.items():
        if not ts or closed is not None:
            continue
        first = ts[0]
        pooled[f] = first._replace(times=np.concatenate([t.times for t in ts], axis=1),
                                   slopes=np.mean([t.slopes for t in ts], axis=0))
    return _Pattern(wave, pooled, levels, skip, closed, no_clock)


def _fit(wave, m, sym, p: Profile, lin: X.SignalLevels):
    m_min = int(p.value("min_samples_per_ui"))
    mean = X.average_repetitions(wave, m, sym.size)
    if m < m_min:
        mean, m = X.interpolate_capture(mean, m, m_min), m_min
    return X.periodic_linear_fit(mean, X.fit_amplitudes(sym, lin.es), m, int(p.value("fit_np")), int(p.value("fit_dp")),
                                 min_samples_per_ui=m_min)


def _jitter_values(pat: _Pattern, quantities, p: Profile, first_ui: int, main_hz, eoj_corners_hz):
    times = pat.times[main_hz]
    out, spreads, fits, eoj, warns = {}, {}, {}, {}, []
    tail = float(p.value("dual_dirac_tail"))
    for q in quantities:
        if q == "jrms_ui":
            spreads[q] = X.uncorrelated_jitter(times, excluded=X.J4U_EXCLUDED)
            out[q] = spreads[q].rms
        elif q == "j4u_ui":
            spreads[q] = X.uncorrelated_jitter(times, excluded=X.J4U_EXCLUDED)
            out[q] = spreads[q].span
        elif q == "j3u_ui":
            spreads[q] = X.uncorrelated_jitter(times, excluded=X.J3U_EXCLUDED)
            out[q] = spreads[q].span
        elif q == "j3u03_ui":
            spreads[q] = X.uncorrelated_jitter(times, labels=("R03", "F30"), excluded=X.J3U_EXCLUDED)
            out[q] = spreads[q].span
        elif q == "j4u03_ui":                           # 802.3ck-2022 120F.3.1.6: J4u on R03 and F30 only
            spreads[q] = X.uncorrelated_jitter(times, labels=("R03", "F30"), excluded=X.J4U_EXCLUDED)
            out[q] = spreads[q].span
        elif q == "jhrms_ui":
            sig = np.std(np.asarray(times.times, dtype=float), axis=1)
            fits[q] = X.slope_extrapolated_rms(sig, times.slopes)
            out[q] = fits[q].value
        elif q == "jh4u_ui":
            try:
                fits[q] = X.slope_extrapolated_j4u(times, tail=tail)
            except ValueError as e:
                warns.append(f"jh4u_ui not measured: {e} (capture more repetitions: periods=)")
                continue
            out[q] = fits[q].jh4u
        elif q in ("eoj_ui", "eoj03_ui"):
            for f in eoj_corners_hz:
                if f not in eoj:
                    eoj[f] = X.even_odd_jitter(pat.times[f], first_ui=first_ui)
            if q == "eoj_ui":
                per = {f: e.eoj for f, e in eoj.items()}
            else:
                per = {}
                for f, e in eoj.items():
                    i, j = e.labels.index("R03"), e.labels.index("F30")
                    per[f] = X.eoj03(e.per_transition[i], e.per_transition[j])
            out[q] = min(per.values())
            out[q + "_by_corner"] = per
        else:
            raise ProfileConflict(f"{p.name}: no jitter quantity {q!r}; built: {_JITTER}")
    return out, spreads, fits, eoj, warns


def fit_captures(captures, profile) -> X.PeriodicLinearFit:
    """The linear fit of a setting's captures, as :func:`characterize_captures` takes it: each capture read on the reference
    clock recovery unit's clock, its first repetitions left out while the unit settles, the repetitions averaged, interpolated
    to the clause's least M, and fitted with the profile's N_p and D_p on the amplitudes -1, -ES, ES, 1 (85.8.3.3.5).

    Parameters
    ----------
    captures : TxCapture or sequence of TxCapture
        Of the profile's ``fit_pattern``, at one setting.
    profile : Profile or str

    Raises
    ------
    ValueError, ProfileConflict
        No capture; captures of another pattern or rate.

    Notes
    -----
    The fit needs no transition: on a closed eye it is the fit on the clock recovered from the transitions that cross, and where
    none crosses near its boundary (no clock at all) the fit of the captures on their own grid, as aligned with their symbols.
    """
    p = _profile(profile)
    baud = float(p.value("baud_gbd")) * 1e9
    cs = [captures] if isinstance(captures, TxCapture) else list(captures)
    if not cs:
        raise ValueError("a setting has no capture to fit")
    fit_pattern = str(p.value("fit_pattern")).upper()
    if any(c.pattern.upper() != fit_pattern for c in cs):
        raise ProfileConflict(f"{p.name}: the fit's captures are of {fit_pattern} (the profile's fit_pattern)")
    pat = _measure_pattern([_check_capture(c, baud) for c in cs], p, None, (), baud)
    return _fit(pat.waveform, cs[0].samples_per_ui, np.asarray(cs[0].symbols), p, X.linearity(pat.levels))


def characterize_captures(captures, profile, *, reference=None, setting="preset 1", jitter=None, fixture_reference=None,
                          tp0v_erl_db=None, snr_isi_captures=None) -> TxCharacterization:
    """Every measurement of a profile on captures given (measured waveforms, or the captures of a run), and the verdict.

    Parameters
    ----------
    captures : TxCapture or sequence of TxCapture
        On the profile's ``fit_pattern`` (PRBS13Q), at the setting measured; several are pooled (their repetitions after the clock
        recovery settles). Their first repetitions, while the reference clock recovery unit settles
        (``cru_settle_time_constants``), are left out.
    profile : Profile or str
    reference : TxCapture, sequence of TxCapture, PeriodicLinearFit or array_like, optional
        The preset-1 captures, their fit, or r(k) itself. None: the captures' own fit when ``setting`` is preset 1, or when the
        profile takes v_f at the setting measured (``steady_state_reference`` "measured": 802.3ck-2022 120G.5.3, the equalization the
        transmitter uses); otherwise no v_f, v_peak, R_peak or coefficients (reported as not measured).
    setting : str, default "preset 1"
        The transmit equalizer setting of ``captures`` (rows of the limits that name a setting apply only at theirs).
    jitter : mapping of str to sequence of TxCapture, optional
        Captures of other patterns the profile allows for jitter (``{"PRBS9Q": [...]}``), each measured for the quantities the
        profile names for it.
    fixture_reference : TxReference, optional
        The reference values through the TP0 to TP0v fixture (:func:`tx_fixture_reference`; a KR profile): with the preset-1
        fit, dv_f and dR_peak of Annex 163A (v_f^(meas) over the profile's ``difference_nv``).
    tp0v_erl_db : float, optional
        ERL^(meas) at TP0v (:func:`tp0v_erl`): with ``fixture_reference``, dERL.
    snr_isi_captures : mapping of str to TxCapture or sequence of TxCapture, optional
        Captures of the profile's ``fit_pattern`` at other transmit equalizer settings, by a label: SNR_ISI is measured at each,
        and ``snr_isi_db`` is the highest (or, for ``snr_isi_settings`` "every", the lowest) over them and the setting measured.

    Returns
    -------
    TxCharacterization
        On a closed eye (a transition of the pattern's table, Table 120D-4 or Table 162-13, whose crossing of its threshold is not
        found within a UI of the recovered clock: 120D.3.1.8, 162.9.4.7, 179.9.4.7), a result, not an error: the quantities that need
        the transitions (J_RMS, J4u, J3u, J3u03, J4u03, even-odd jitter, EOJ03, JH_RMS, JH4u) are not measured on that pattern
        (``closed_eye`` names the pattern, the setting and the transitions; their limit rows are in ``not_measured`` with
        ``closed_eye`` True, and ``passed`` is never True), while the linear fit's pulse, the levels and R_LM, v_f, v_peak, R_peak,
        the coefficients, SNDR and SNR_ISI, which need none (85.8.3.3.5, 120D.3.1.2, 179.9.4.2.2, 179.9.4.6, 120D.3.1.7), are
        measured as on an open eye.

    Raises
    ------
    ValueError, ProfileConflict
        Captures of different samples per UI or patterns; a pattern the profile does not take; too few repetitions; a pattern of
        one symbol; a clock that places a transition beyond the capture's ends.
    """
    p = _profile(profile)
    caps = [captures] if isinstance(captures, TxCapture) else list(captures)
    if not caps:
        raise ValueError("give at least one capture")
    baud = float(p.value("baud_gbd")) * 1e9
    caps = [_check_capture(c, baud) for c in caps]
    fit_pattern = str(p.value("fit_pattern")).upper()
    if any(c.pattern.upper() != fit_pattern for c in caps):
        raise ProfileConflict(f"{p.name}: the fit's captures are of {fit_pattern} (the profile's fit_pattern)")
    warnings = []
    main_hz = float(p.value("cru_corner_mhz")) * 1e6
    corners = {k.upper(): tuple(float(f) * 1e6 for f in v) for k, v in p.value("eoj_cru_corners_mhz").items()}
    jq = {k.upper(): tuple(v) for k, v in p.value("jitter_quantities").items()}
    patterns = {fit_pattern: caps}
    for k, v in (jitter or {}).items():
        key = k.upper()
        if key not in jq:
            raise ProfileConflict(f"{p.name}: jitter is measured on {sorted(jq)}, not {k!r}")
        patterns[key] = [_check_capture(c, baud) for c in ([v] if isinstance(v, TxCapture) else v)]
        if any(c.pattern.upper() != key for c in patterns[key]):
            raise ProfileConflict(f"captures given for {key} are of another pattern")
    measured = {}
    for key, cs in patterns.items():
        table = jitter_table(p, key) if key in jq else None
        measured[key] = _measure_pattern(cs, p, table, corners.get(key, ()) if table is not None else (), baud)
    main = measured[fit_pattern]
    m, sym = caps[0].samples_per_ui, np.asarray(caps[0].symbols)
    lin = X.linearity(main.levels)
    fit = _fit(main.waveform, m, sym, p, lin)
    noise = X.low_slope_noise(main.waveform, m, sym, min_run=int(p.value("sndr_min_run")))
    sn = X.sndr(fit, noise.sigma_n, form=str(p.value("sndr_form")))
    # the preset-1 pulse
    r_fit = None
    if reference is None and (_norm(setting) == "preset 1" or _steady_at_setting(p)):
        r_fit = fit
    elif isinstance(reference, X.PeriodicLinearFit):
        r_fit = reference
    elif isinstance(reference, TxCapture) or (isinstance(reference, (list, tuple)) and reference and isinstance(reference[0], TxCapture)):
        rc = [reference] if isinstance(reference, TxCapture) else list(reference)
        rp = _measure_pattern([_check_capture(c, baud) for c in rc], p, None, (), baud)
        r_fit = _fit(rp.waveform, rc[0].samples_per_ui, np.asarray(rc[0].symbols), p, X.linearity(rp.levels))
    elif reference is not None:
        r = np.asarray(reference, dtype=float).ravel()
        if r.size != fit.pulse.size:
            raise ValueError(f"r(k) has {r.size} samples, the fit's pulse {fit.pulse.size}")
        r_fit = fit._replace(pulse=r, offset=np.zeros_like(fit.offset), error=np.zeros(0))
    ss = coefs = None
    if r_fit is not None:
        ss = X.steady_state(r_fit.pulse, r_fit.samples_per_ui, int(p.value("steady_state_nv")))
        if p.value("tx_taps") is not None:
            if r_fit.pulse.size != fit.pulse.size or r_fit.samples_per_ui != fit.samples_per_ui:
                raise ValueError("the preset-1 fit and the fit measured differ in M or N_p")
            coefs = X.tx_equalizer_coefficients(fit.pulse, r_fit.pulse, fit.samples_per_ui, taps=tuple(p.value("tx_taps")))
    q = {"rlm": lin.rlm, "es1": lin.es1, "es2": lin.es2, "es": lin.es, "sndr_db": sn.sndr_db, "sigma_e": sn.sigma_e,
         "sigma_n": sn.sigma_n, "signal": sn.signal}
    rule = str(p.value("snr_isi_settings"))
    if rule not in ("highest", "every"):
        raise ProfileConflict(f"{p.name}: snr_isi_settings is 'highest' or 'every', not {rule!r}")
    isi = measure_snr_isi(fit, p)
    by_setting = {str(setting): isi}
    for label, cs in (snr_isi_captures or {}).items():
        if str(label) in by_setting:
            raise ValueError(f"the setting {label!r} is measured already: give each setting for SNR_ISI once")
        by_setting[str(label)] = measure_snr_isi(fit_captures(cs, p), p)
    pick = max if rule == "highest" else min
    q["snr_isi_db"] = pick(s.snr_isi_db for s in by_setting.values())
    if ss is not None:
        q.update(vf_v=ss.vf, vpeak_v=ss.vpeak, rpeak=ss.rpeak)
    diff = None
    if fixture_reference is not None and r_fit is not None:
        diff = D.tx_differences(r_fit.pulse, r_fit.samples_per_ui, int(_kr(p).value("difference_nv")), fixture_reference,
                                erl_meas_db=tp0v_erl_db)
        q.update(dvf_v=diff.dvf_v, drpeak=diff.drpeak)
        if diff.derl_db is not None:
            q["derl_db"] = diff.derl_db
    jit, closed_eye = {}, {}
    for key, pat in measured.items():
        if pat.no_clock:
            warnings.append(f"{key}: no clock recovered (no transition crosses its threshold near its boundary): the capture is read "
                            "on its own grid, as aligned with its symbols, for the linear fit, the levels and SNDR")
        if key not in jq:
            continue
        if pat.closed is not None:
            closed_eye[key] = f"the eye is closed at {setting} on {key}: {pat.closed}"
            warnings.append(f"{key}: the jitter quantities {', '.join(jq[key])} not measured: {closed_eye[key]}")
            continue
        first_ui = int(patterns[key][0].first_ui)
        vals, spreads, fits, eoj, warns = _jitter_values(pat, jq[key], p, first_ui, main_hz, corners.get(key, (main_hz,)))
        warnings += [f"{key} {w}" for w in warns]
        jit[key] = {"times": pat.times[main_hz], "values": vals, "spreads": spreads, "slope_fits": fits, "eoj": eoj,
                    "skipped_repetitions": pat.skipped}
        for name, s in spreads.items():
            if name in ("j4u_ui", "j3u_ui", "j3u03_ui", "j4u03_ui") and s.tail_samples < 10:
                warnings.append(f"{key} {name}: {s.count} samples leave {s.tail_samples:.2g} beyond each end of the span; under about 10 "
                                "the span is the sample's own extent and understates it: capture more (captures=, periods=)")
    for key, vals in ((k, v["values"]) for k, v in jit.items()):
        for name in jq[key]:
            if name in vals:
                best = q.get(name)
                q[name] = vals[name] if best is None else min(best, vals[name])
    checks, missing = [], []
    for lim in tx_limits(p):
        if not lim.applies(setting):
            continue
        if lim.quantity not in q:
            shut = [k for k in closed_eye if lim.quantity in jq[k]]
            if shut:
                missing.append({"quantity": lim.quantity, "bound": lim.bound, "value": lim.value, "source": lim.source,
                                "why": _why_closed(p, setting, [closed_eye[k] for k in shut]), "closed_eye": True})
                continue
            missing.append({"quantity": lim.quantity, "bound": lim.bound, "value": lim.value, "source": lim.source,
                            "why": _why_not_measured(lim.quantity)})
            continue
        checks.append(_check(lim, float(q[lim.quantity])))
    if rule == "highest" and any(c.limit.quantity == "snr_isi_db" and not c.passed for c in checks):
        warnings.append(f"snr_isi_db: below its limit at the settings measured ({', '.join(by_setting)}); the clause takes the transmit "
                        "equalizer setting within the coefficient ranges with the highest SNR_ISI (162.9.4.3 e), 179.9.4.4): a "
                        "setting not measured may meet it (snr_isi_settings=)")
    not_measured = tuple(dict(r) for r in p.value("not_measured")) + tuple(missing)
    return TxCharacterization(q, tuple(checks), not_measured, fit, r_fit, lin, ss, coefs, noise, sn, jit, str(setting), tuple(warnings),
                              diff, fixture_reference, isi, by_setting, closed_eye)


def _steady_at_setting(p: Profile) -> bool:
    """Whether the profile takes v_f from the fit at the setting measured (802.3ck-2022 120G.5.3: the equalization the transmitter
    uses; ``steady_state_reference`` "measured") rather than from the preset-1 pulse."""
    return "steady_state_reference" in p.parameters and p.value("steady_state_reference") == "measured"


def _why_closed(p: Profile, setting, reasons) -> str:
    """Why a jitter quantity is not measured on a closed eye, and where the clause measures it (the profile's ``jitter_setting``)."""
    why = "not measured: " + "; ".join(reasons)
    rule = p.value("jitter_setting") if "jitter_setting" in p.parameters else None
    src = p.parameters["jitter_setting"].source if rule is not None else ""
    if rule == "compensating":
        why += (f". The clause measures the output jitter elsewhere: at {src}; this run at {setting} is not that measurement, and a "
                "setting that opens the eye may be")
    elif rule == "every":
        why += f". The jitter limits hold at every setting ({src}): at {setting} they are not proven"
    return why


def _why_not_measured(quantity: str) -> str:
    if quantity in ("dvf_v", "drpeak"):
        return ("not measured in this run: the differences of Annex 163A need the TP0 to TP0v fixture (fixture=) and the preset-1 "
                "pulse (reference=)")
    if quantity == "derl_db":
        return ("not measured in this run: dERL needs the TP0 to TP0v fixture (fixture=) and the transmitter's reflection at TP0v "
                "(tp0v_reflection=)")
    return "not measured in this run (v_f, v_peak and R_peak need the preset-1 pulse: reference=)"


# ------------------------------------------------------------------ the run

@dataclass(frozen=True)
class TxCharacterizationRun(Result):
    """What :func:`run_tx_characterization` gives: a :class:`~linkelf.engines.base.Result` whose ``values`` hold
    ``characterization`` (the :class:`TxCharacterization`), ``captures`` (per pattern), ``reference_captures``, ``periods``,
    ``captures_per_pattern``, ``setting`` and ``snr_isi_captures`` (per other setting); and the links it ran.

    Attributes
    ----------
    links : mapping of str to ConfiguredLink
        ``"measured"``, ``"preset 1"`` when a reference was run, ``"snr_isi: <label>"`` for each SNR_ISI setting.
    """

    links: Mapping[str, ConfiguredLink] = field(default_factory=dict)


def _clock_offset(link: Link) -> int:
    """UIs between a symbol and the transmitter's clock UI that carries it: a PamTransmitter's FFE delays the data by its main
    tap's index, and its clock jitter (``jitter_point="output"``) moves the FFE's output UIs; 0 otherwise."""
    found = [link.blocks[n] for n in link.through if isinstance(link.blocks[n], PamTransmitter)]
    if len(found) != 1 or found[0].jitter_point != "output":
        return 0
    return int(np.argmax(np.abs(np.asarray(found[0].ffe_taps, dtype=float))))


@runs_already_tracked                     # a clause's stress, already tracked
def _captures_of(engine, conf: ConfiguredLink, pattern: str, p: Profile, periods: int, settle: int, n: int, seed: int,
                 baud: float) -> tuple[list, list, object]:
    stim = pattern_stimulus(pattern)
    period = pattern_period(stim)
    main_hz = float(p.value("cru_corner_mhz")) * 1e6
    corners = [float(f) * 1e6 for f in p.value("eoj_cru_corners_mhz").get(pattern, ())]
    warm = max(_settle_repetitions(p, baud, f, period) for f in [main_hz, *corners])
    total = settle + warm + periods + 1
    block = conf.link.through[-1]
    out, warns, prov = [], [], None
    for i in range(n):
        res = engine.run(conf, stim, total * period, seed=seed + i)
        prov = prov or res.provenance
        warns += [f"{pattern}, seed {seed + i}: {w}" for w in res.provenance.warnings]
        y = np.asarray(res.values["outputs"][block][1], dtype=float)
        sym = np.asarray(res.values["symbols"])[:period]
        m = y.size // np.asarray(res.values["symbols"]).size
        found = align_capture(y[-min(4, periods) * period * m:], m, sym).offset
        start = settle * period * m + found - X.central_sample(m)
        n_keep = (warm + periods) * period * m
        if start < 0 or start + n_keep > y.size:
            raise ValueError("the run is too short for the aligned capture: the link's delay is more than a repetition")
        out.append(TxCapture(y[start: start + n_keep], m, sym, pattern, settle * period + _clock_offset(conf.link), baud))
    return out, warns, prov


def at_setting(tx: Link, state, what: str = "a state") -> Link:
    """The transmitter in a state: a Link as it is, or ``tx`` with a mapping of settings (:meth:`Link.with_settings
    <linkelf.blocks.link.Link.with_settings>`, keys ``"block.knob"``).

    Raises
    ------
    ValueError
        Anything else.
    """
    if isinstance(state, Link):
        return state
    if isinstance(state, Mapping):
        return tx.with_settings(state)
    raise ValueError(f"{what} is a Link or a mapping of settings ('block.knob': value), not {type(state).__name__}")


def run_tx_characterization(tx: Link, profile, *, tx_profiles=(), engine=None, setting="preset 1", reference="preset 1",
                            jitter_patterns=(), periods=None, captures=None, settle_periods=None, seed=0, fixture=None,
                            tp0v_reflection=None, package_class=None, t_fx_s=None, snr_isi_settings=None) -> TxCharacterizationRun:
    """A transmitter's characterization against a profile, through the time-domain engine.

    Parameters
    ----------
    tx : Link
        The transmitter, its last block the test point (:func:`observation_link`). Its jitter is the transmitter's
        (:class:`~linkelf.blocks.transmitter.PamTransmitter` jitter options and ``jitter_sources``); the reference clock recovery
        unit takes the slow part out, as the clause's does.
    profile : Profile or str
        A transmitter characterization profile, or its name; a design profile applied over it replaces its values, recorded.
    tx_profiles : sequence of Profile, optional
        Configure the links with these (the transmitter's design profile: its levels, its noise).
    engine : TimeDomainEngine, optional
    setting : str, default "preset 1"
        The transmitter's equalizer setting as given (which limit rows apply).
    reference : {"preset 1"}, TxCapture, PeriodicLinearFit, array_like or None, default "preset 1"
        The preset-1 pulse r(k): ``"preset 1"`` runs the link at preset 1 (:func:`preset1_link`) unless ``setting`` is preset 1,
        whose own fit is r(k), or the profile takes v_f at the setting measured (``steady_state_reference`` "measured": 802.3ck-2022
        120G.5.3), whose own fit gives v_f; otherwise as :func:`characterize_captures`'s.
    jitter_patterns : sequence of str, optional
        Patterns besides the fit's to measure jitter on (``("PRBS9Q",)``), as the profile allows.
    periods, captures, settle_periods : int, optional
        Repetitions kept per capture (a multiple of 6), time-domain runs (seeds ``seed`` on), repetitions run first; default
        the profile's choices.
    seed : int, default 0
    fixture : Network or str, optional
        A KR profile's TP0 to TP0v fixture (port 1 at TP0): a measured network, one modelled with the PCB trace model
        (:func:`pcb_trace_fixture`, :func:`example_fixture`), or the name of the link's own fixture block. Given, the run
        computes the reference values through it (:func:`tx_fixture_reference`) and from the preset-1 fit dv_f and dR_peak.
    tp0v_reflection : array_like, optional
        The transmitter's reflection at TP0v, on the fixture's frequencies and in its reference: with ``fixture``, dERL.
    package_class : str, optional
        The package class the transmitter adheres to (Clause 178: ``"class A"`` or ``"class B"``).
    t_fx_s : float, optional
        T_fx of both ERLs; None: twice the fixture's delay.
    snr_isi_settings : mapping of str to Link or mapping, optional
        Other transmit equalizer settings at which to measure SNR_ISI, by a label: each a Link (the transmitter in that state) or
        the settings that put ``tx`` there (``{"tx.ffe_taps": (...)}``, :func:`at_setting`). 162.9.4.3 and 179.9.4.4 take the
        setting with the highest SNR_ISI within the coefficient ranges; 120D.3.1.7 asks the limit at every setting.

    Returns
    -------
    TxCharacterizationRun
        A closed eye at the setting run (a long channel at a preset, say) is reported, not raised: as :func:`characterize_captures`,
        the transitions' quantities not measured with the reason (the closed eye and the setting), the rest measured.

    Raises
    ------
    ValueError, LinkError, ProfileConflict
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine

    p = _profile(profile)
    engine = TimeDomainEngine() if engine is None else engine
    periods = int(p.value("capture_periods") if periods is None else periods)
    n_caps = int(p.value("captures") if captures is None else captures)
    settle = int(p.value("settle_periods") if settle_periods is None else settle_periods)
    if periods < 6 or periods % 6 or n_caps < 1 or settle < 1:
        raise ValueError("periods is a multiple of 6 (the even-odd windows), captures and settle_periods at least 1")
    baud = float(p.value("baud_gbd")) * 1e9
    tb = next(b.timebase for b in tx.blocks.values() if getattr(b, "timebase", None) is not None)
    if not math.isclose(1.0 / tb.ui_s, baud, rel_tol=1e-6):
        raise ValueError(f"the transmitter runs at {1.0 / tb.ui_s:g} Bd, the profile at {baud:g} Bd")
    fit_pattern = str(p.value("fit_pattern")).upper()
    allowed = {k.upper() for k in p.value("jitter_quantities")}
    extra = tuple(str(x).upper() for x in jitter_patterns)
    bad = [x for x in extra if x not in allowed or x == fit_pattern]
    if bad:
        raise ProfileConflict(f"{p.name}: jitter patterns besides {fit_pattern} are {sorted(allowed - {fit_pattern})}, not {bad}")
    fixture_ref = erl_meas = fx = tfx = None                  # the reference side first: it needs no run, and refuses early
    if fixture is not None:
        fx = fixture_sparams(fixture, p, link=tx)
        tfx = fixture_t_fx_s(fx, p) if t_fx_s is None else float(t_fx_s)
        fixture_ref = tx_fixture_reference(p, fx, package_class=package_class, t_fx_s=tfx)
        if tp0v_reflection is not None:
            erl_meas = tp0v_erl(p, fx, tp0v_reflection, t_fx_s=tfx)
    elif tp0v_reflection is not None:
        raise ValueError("a reflection at TP0v is judged through its fixture: give fixture= as well")
    conf = configure(observation_link(tx, p), *tx_profiles)
    links = {"measured": conf}
    caps, warnings, prov = _captures_of(engine, conf, fit_pattern, p, periods, settle, n_caps, seed, baud)
    warnings = _pulse_mode_note(tx) + warnings
    jitter = {}
    for pat in extra:
        jitter[pat], w, _ = _captures_of(engine, conf, pat, p, periods, settle, n_caps, seed, baud)
        warnings += w
    ref = reference
    ref_caps = None
    if isinstance(reference, str):
        if _norm(reference) != "preset 1":
            raise ValueError(f"reference is 'preset 1', captures, a fit or r(k); not {reference!r}")
        if _norm(setting) == "preset 1" or _steady_at_setting(p):
            ref = None
        else:
            rconf = configure(observation_link(preset1_link(tx, p), p), *tx_profiles)
            links["preset 1"] = rconf
            ref_caps, w, _ = _captures_of(engine, rconf, fit_pattern, p, periods, settle, n_caps, seed, baud)
            warnings += w
            ref = ref_caps
    isi_caps = {}
    for label, state in (snr_isi_settings or {}).items():
        sconf = configure(observation_link(at_setting(tx, state, f"the SNR_ISI setting {label!r}"), p), *tx_profiles)
        links[f"snr_isi: {label}"] = sconf
        isi_caps[str(label)], w, _ = _captures_of(engine, sconf, fit_pattern, p, periods, settle, n_caps, seed, baud)
        warnings += w
    result = characterize_captures(caps, p, reference=ref, setting=setting, jitter=jitter, fixture_reference=fixture_ref,
                                   tp0v_erl_db=None if erl_meas is None else erl_meas.erl_db, snr_isi_captures=isi_caps)
    values = {"characterization": result, "captures": {fit_pattern: caps, **jitter}, "reference_captures": ref_caps,
              "periods": periods, "captures_per_pattern": n_caps, "setting": str(setting), "snr_isi_captures": isi_caps}
    if fx is not None:
        values["fixture"] = {"f_hz": fx.f_hz, "z0_ohm": fx.z0_ohm, "t_fx_s": tfx, "reference": fixture_ref,
                             "tp0v_erl": erl_meas, "package_class": _package_class(p, package_class)}
    methods = (("measurement", "tx_characterization"), ("cru_corner_mhz", str(p.value("cru_corner_mhz"))),
               ("averaging", str(p.value("averaging"))), ("jh_transitions", str(p.value("jh_transitions"))))
    prov = dataclasses.replace(prov, profiles=(p.name,) + tuple(x.name for x in tx_profiles), warnings=tuple(warnings) + result.warnings,
                               overrides=prov.overrides + tuple(p.replaced), methods=prov.methods + methods)
    return TxCharacterizationRun(values=values, budget={}, provenance=prov, links=links)
