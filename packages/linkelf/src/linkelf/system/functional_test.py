"""The transmitter functional test as a system measurement: a transmitter through the compliance channel, a variable optical
attenuator and a functional receiver, run on the time-domain engine, its symbol error histogram held against the profile's mask
(P802.3dj D3.3 180.9.8, 180.9.8.1, 180.9.8.2; Clauses 181 to 183 by reference).

A builder of the system catalog, beside :mod:`linkelf.system.tdecq`, whose captures go through the reference
receiver; this test's go through a functional receiver (FnRx), so it has its own builder. From a transmitter's link (its last
block gives an optical field), a TDECQ profile of the Clause 180 family and an optical receiver (ORx) given as a link of blocks,
:func:`functional_receiver` builds:

.. code-block:: text

    transmitter -> Reflections (return loss) -> SingleModeFiber (a dispersion corner) -> PmFiber (the mean DGD)
                -> OpticalAttenuator (the VOA, at Equation (180-16)'s level) -> the ORx's blocks, to its decisions

- the channel is the compliance channel of TDECQ (180.9.6.2, as :func:`~linkelf.system.tdecq.reference_receiver` builds it), its
  loss not the minimum but what the VOA adds (180.9.8.1);
- the VOA's level is :func:`voa_level` (Equations (180-16) to (180-20)): from the transmitter's measured TDECQ over that test fiber
  and its TECQ (a :class:`~linkelf.engines.timedomain.objective.TdecqReport` of :func:`~linkelf.system.tdecq.run_tdecq`), the
  profile's power budget and receive table, the ORx's own sensitivity at that TECQ (a property of the ORx, given), and the test
  fiber's loss (the modelled one) and MPI and DGD penalties (best estimates, given; default none);
- the ORx is the receiver to model (its photodetector to its decisions, which the engine aligns with the transmitted symbols).

:func:`run_functional_test` runs it for the profile's pattern (PRBS31Q for Clauses 180 and 181; Clauses 182 and 183 name PRBS31
through the inner FEC of Clause 177, which LinkElf does not generate: give a stimulus, and the run makes no compliance claim),
counts the errored test symbols per test block (:mod:`linkelf.core.analysis.optical.transmitter_functional`, with the test symbol
and the interleaved test block of Annex 174A.9.2, :mod:`linkelf.core.analysis.error_ratio`) and judges the histogram against Table
180-17's mask: each bin a
:class:`~linkelf.engines.timedomain.objective.Check`, proven when the run is as long as the clause's 60 s or its statistics settle
the bin at the profile's confidence; the verdict ``"pass"``, ``"fail"`` or ``"not proven"``, as TDECQ's. A
simulated run is far shorter than 60 s (2.3e9 test blocks at 106.25 GBd), so it can prove a fail and not a pass.

The transmitter under test takes the precoding the FnRx uses (180.9.8): ``precoding=True`` turns on the transmitter's precoder and the
ORx's decoder after its decision (:func:`~linkelf.system.stressed_rx.with_precoding`, P802.3dj D3.3 176.7.1.2), ``False`` turns both off,
and None, the default, leaves the links as they are.
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass, field
from typing import Mapping

import numpy as np

from linkelf.blocks.link import Link, LinkError
from linkelf.blocks.optical import OpticalAttenuator
from linkelf.core.analysis import error_ratio as E
from linkelf.core.analysis.optical import transmitter_functional as F
from linkelf.core.types import Stimulus
from linkelf.engines._jitter_account import runs_already_tracked
from linkelf.engines.base import Result
from linkelf.engines.timedomain.objective import TECQ, Check, TdecqReport
from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.system.config import ConfiguredLink, configure
from linkelf.system.stressed_rx import with_precoding
from linkelf.system.tdecq import _channel, _check_choices, _profile, _wavelength

__all__ = ["CHANNEL_BLOCKS", "FunctionalTestRun", "voa_level", "functional_receiver", "functional_checks", "run_functional_test"]

#: the blocks the builder puts between the transmitter and the ORx, in order (``fn_voa`` always; the others as the corner has them)
CHANNEL_BLOCKS = ("ref_orl", "ref_fiber", "ref_dgd", "fn_voa")

#: the patterns this builder can send, by the profile's name for them
_PATTERNS = {"PRBS31Q": Stimulus("PRBS31Q", convention="802.3")}


def _tft_profile(profile) -> Profile:
    p = _profile(profile)
    if "tft_mask" not in p.parameters:
        raise ProfileConflict(f"{p.name}: its clause states no transmitter functional test (P802.3dj D3.3 180.9.8 and its followers do)")
    _check_choices(p)
    bits, block = int(p.value("tft_test_symbol_bits")), int(p.value("tft_test_block_symbols"))
    if (bits, block) != (E.TEST_SYMBOL_BITS, E.CODEWORD_SYMBOLS):
        raise ProfileConflict(f"{p.name}: the test symbol and test block are Annex 174A.9.2's ({E.TEST_SYMBOL_BITS} bits, "
                              f"{E.CODEWORD_SYMBOLS} / p test symbols), not {bits} and {block}")
    return p


def voa_level(profile, *, tdecq_db: float, tecq_db: float, orx_sensitivity_dbm: float, test_fiber_loss_db: float | None = None,
              test_fiber_penalties_db: float = 0.0, test_fiber_tdecq_db: float | None = None) -> float:
    """The VOA's attenuation in dB, by a profile's numbers (P802.3dj D3.3 Equations (180-16) to (180-20);
    :func:`~linkelf.core.analysis.optical.transmitter_functional.voa_level_db`).

    Parameters
    ----------
    profile : Profile or str
        A profile whose clause has the test (``tft_*`` values).
    tdecq_db : float
        The transmitter's TDECQ measured over the test fiber: the TDECQ of Equation (180-18).
    tecq_db : float
        Its TECQ: of Equation (180-18), and where the receive table's sensitivity is read (Equation (180-20)).
    orx_sensitivity_dbm : float
        The ORx's sensitivity (OMA_outer) at that TECQ.
    test_fiber_loss_db : float, optional
        Default the modelled test fiber's: the profile's ``test_fiber_loss_db_per_km`` over its length.
    test_fiber_penalties_db : float, default 0
        The test fiber's MPI and DGD penalties (best estimate).
    test_fiber_tdecq_db : float, optional
        The transmitter's TDECQ over the test fiber (best estimate); default ``tdecq_db``, the measured one.

    Examples
    --------
    >>> round(voa_level("P802.3dj-D3.3-180-DR1", tdecq_db=2.0, tecq_db=1.5, orx_sensitivity_dbm=-3.5), 12)    # 3 + 0.3 + 2 - 2 + 0.7 - 1.5
    2.5
    """
    p = _tft_profile(profile)
    loss = (float(p.value("test_fiber_loss_db_per_km")) * float(p.value("test_fiber_length_m")) / 1e3
            if test_fiber_loss_db is None else float(test_fiber_loss_db))
    return F.voa_level_db(channel_insertion_loss_db=float(p.value("tft_channel_insertion_loss_db")),
                          penalties_allocation_db=float(p.value("tft_penalties_allocation_db")),
                          dut_tdecq_db=float(tdecq_db), dut_tecq_db=float(tecq_db), test_fiber_loss_db=loss,
                          test_fiber_penalties_db=float(test_fiber_penalties_db),
                          test_fiber_tdecq_db=float(tdecq_db if test_fiber_tdecq_db is None else test_fiber_tdecq_db),
                          rx_sensitivity_max_dbm=F.rx_sensitivity_dbm(p.value("rx_sensitivity_oma_max"), float(tecq_db)),
                          orx_sensitivity_dbm=float(orx_sensitivity_dbm), test_margin_db=float(p.value("tft_test_margin_db")))


def functional_receiver(tx: Link, profile, orx: Link, *, corner: str, voa_db: float, wavelength_nm: float | None = None) -> Link:
    """The link of one functional test: the transmitter, the compliance channel at a corner, the VOA and the ORx, from blocks.

    Parameters
    ----------
    tx : Link
        The transmitter, its through path ending in an optical field.
    profile : Profile or str
        A profile whose clause has the test.
    orx : Link
        The optical receiver: its through path from a block that takes the field (a photodetector) to one that decides (observable
        ``"symbols"``: a :class:`~linkelf.blocks.receiver.DecisionFeedback`, an MLSE detector).
    corner : {"min", "max"}
        The test fiber's dispersion corner.
    voa_db : float
        The VOA's attenuation (:func:`voa_level`), 0 or more.
    wavelength_nm : float, optional
        Default the transmitter's laser's.

    Returns
    -------
    Link
        The transmitter's blocks and paths, then :data:`CHANNEL_BLOCKS` as the corner has them, then the ORx's through path.

    Raises
    ------
    LinkError
        A transmitter that gives no field; an ORx that does not start on the field or does not end in a decision; names taken twice.
    ProfileConflict
        A profile without the test, or a wavelength in none of its lanes.
    """
    p = _tft_profile(profile)
    if corner not in ("min", "max"):
        raise ValueError(f"corner is 'min' or 'max', not {corner!r}")
    if not float(voa_db) >= 0:
        raise ValueError(f"the VOA attenuates: voa_db is 0 or more, not {voa_db!r}")
    last = tx.blocks[tx.through[-1]]
    if last.output_domain != "field":
        raise LinkError(f"the transmitter's last block {tx.through[-1]!r} gives {last.output_domain}: the functional test takes an optical field")
    first, end = orx.blocks[orx.through[0]], orx.blocks[orx.through[-1]]
    if getattr(first, "input_domain", None) != "field":
        raise LinkError(f"the ORx's first block {orx.through[0]!r} does not take the optical field: start it with a photodetector")
    if "symbols" not in getattr(end, "observables", ()):
        raise LinkError(f"the ORx's last block {orx.through[-1]!r} makes no decision: end it with a decision block")
    taken = (set(CHANNEL_BLOCKS) | set(tx.blocks)) & set(orx.blocks) | set(CHANNEL_BLOCKS) & set(tx.blocks)
    if taken:
        raise LinkError(f"block names taken twice by the transmitter, the channel and the ORx: {sorted(taken)}")
    tb = next(b.timebase for b in tx.blocks.values() if getattr(b, "timebase", None) is not None)
    lam = _wavelength(tx) if wavelength_nm is None else float(wavelength_nm)
    blocks = _channel(p, tb, lam, corner) + [OpticalAttenuator("fn_voa", float(voa_db))]
    rx = [orx.blocks[n] for n in orx.through]
    return dataclasses.replace(tx, blocks={**tx.blocks, **{b.name: b for b in blocks}, **{b.name: b for b in rx}},
                               through=tuple(tx.through) + tuple(b.name for b in blocks) + tuple(orx.through),
                               aggressors=list(tx.aggressors), routes=list(tx.routes))


def functional_checks(hist: F.ErrorHistogram, profile, baud_hz: float | None = None) -> tuple[tuple, str]:
    """A histogram held against a profile's mask: one :class:`~linkelf.engines.timedomain.objective.Check` per bin (quantity
    ``"tft_h<k>"``, the measured fraction against Hmax(k)) and one for the bins beyond the mask (``"tft_beyond"``), and the verdict
    (:func:`~linkelf.core.analysis.optical.transmitter_functional.judge_error_histogram`, the clause's 60 s at the profile's rate).

    Examples
    --------
    >>> checks, verdict = functional_checks(F.error_histogram([0] * 100 + [9]), "P802.3dj-D3.3-180-DR1")
    >>> verdict, checks[-1].quantity, checks[-1].passed, checks[-1].proven
    ('fail', 'tft_beyond', False, True)
    """
    p = _tft_profile(profile)
    mask = np.array([h for _, h in sorted(p.value("tft_mask"))], dtype=float)
    ks = [int(k) for k, _ in sorted(p.value("tft_mask"))]
    if ks != list(range(1, len(ks) + 1)):
        raise ProfileConflict(f"{p.name}: tft_mask lists k = 1 to K in order, not {ks}")
    baud = float(p.value("baud_gbd")) * 1e9 if baud_hz is None else float(baud_hz)
    need = F.blocks_in(float(p.value("tft_min_duration_s")), baud, p=int(p.value("tft_p")))
    rows, verdict = F.judge_error_histogram(hist, mask, blocks_required=need, confidence=float(p.value("tft_confidence")))
    src = p.parameters["tft_mask"].source
    checks = tuple(Check("tft_beyond" if r.beyond else f"tft_h{r.k}", "max", r.limit, r.fraction, r.limit - r.fraction, r.passed,
                         (f"{p.parameters['standard'].value} 180.9.8: no test block beyond k = {len(mask)}" if r.beyond else src), r.proven)
                   for r in rows)
    return checks, verdict


def _overall(verdicts) -> str:
    """The verdict over corners: a fail anywhere fails, else one not proven leaves it not proven, else a pass."""
    v = list(verdicts)
    if any(x == "fail" for x in v):
        return "fail"
    return "not proven" if any(x == "not proven" for x in v) else "pass"


@dataclass(frozen=True)
class FunctionalTestRun(Result):
    """What :func:`run_functional_test` gives: a :class:`~linkelf.engines.base.Result` with the links it ran.

    ``values``: ``verdict`` (``"pass"``, ``"fail"``, ``"not proven"``, over the corners), and per corner ``histograms``
    (:class:`~linkelf.core.analysis.optical.transmitter_functional.ErrorHistogram`), ``checks`` (tuple of
    :class:`~linkelf.engines.timedomain.objective.Check`), ``verdicts``, ``voa_level_db``, ``ser`` and ``ber`` (the run's),
    ``block_errors`` (errored test symbols per test block) and ``counted`` (the first UI counted and the transmitted symbols from
    it); and ``blocks_required`` (the clause's 60 s in test blocks), ``pattern`` and ``convention`` (the stimulus), ``symbols``.

    Attributes
    ----------
    links : mapping of str to ConfiguredLink
        The link of each corner.
    """

    links: Mapping[str, ConfiguredLink] = field(default_factory=dict)


@runs_already_tracked                     # a clause's stress, already tracked
def run_functional_test(tx: Link, profile, orx: Link, *, tdecq: TdecqReport | None = None, tdecq_db: Mapping[str, float] | None = None,
                        tecq_db: float | None = None, orx_sensitivity_dbm: float, corners=("min", "max"), n_symbols: int = 200_000,
                        test_fiber_penalties_db: float = 0.0, tx_profiles=(), engine=None, stimulus: Stimulus | None = None,
                        seed: int = 0, wavelength_nm: float | None = None, precoding: bool | None = None) -> FunctionalTestRun:
    """The transmitter functional test of a transmitter against a profile, through the time-domain engine.

    Parameters
    ----------
    tx : Link
        The transmitter (:func:`functional_receiver`).
    profile : Profile or str
        A profile whose clause has the test (P802.3dj D3.3 Clauses 180 to 183).
    orx : Link
        The optical receiver (:func:`functional_receiver`).
    tdecq : TdecqReport, optional
        The transmitter's TDECQ run (:func:`~linkelf.system.tdecq.run_tdecq`), with TECQ: TDECQ per corner and TECQ for the VOA's
        level. Or give ``tdecq_db`` (per corner) and ``tecq_db``.
    orx_sensitivity_dbm : float
        The ORx's sensitivity (OMA_outer) at the transmitter's TECQ (Equation (180-20)).
    corners : sequence of {"min", "max"}, default both
        The test fiber's corners, each a run and a histogram.
    n_symbols : int, default 200,000
        Symbols per run (a test block is 2,720 PAM4 symbols, taken in sets of four interleaved ones: 10,880).
    test_fiber_penalties_db : float, default 0
        The test fiber's MPI and DGD penalties in Equation (180-19) (best estimate).
    tx_profiles : sequence of Profile, optional
        Configure the links with these (the transmitter's and the ORx's design profiles: levels, noise).
    engine : TimeDomainEngine, optional
    stimulus : Stimulus, optional
        Default the profile's pattern; another one is recorded as an override and the run makes no compliance claim.
    seed : int, default 0
    wavelength_nm : float, optional
    precoding : bool, optional
        The transmitter's precoding and the ORx's decoding, as the FnRx needs (180.9.8: the transmitter under test is configured with
        the precoding the FnRx uses): both on, or both off (:func:`~linkelf.system.stressed_rx.with_precoding`, which adds a precoder
        and a decoder where there are none). None, the default: the links as they are.

    Returns
    -------
    FunctionalTestRun

    Raises
    ------
    ValueError
        No TDECQ for a corner, no TECQ; a corner other than "min" and "max"; a run whose decisions hold no whole test block.
    ProfileConflict
        A profile without the test, or a pattern this builder cannot send and no stimulus.
    LinkError
        As :func:`functional_receiver`.
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine

    p = _tft_profile(profile)
    engine = TimeDomainEngine() if engine is None else engine
    corners = tuple(corners)
    if not corners or any(c not in ("min", "max") for c in corners) or len(set(corners)) != len(corners):
        raise ValueError(f"corners are 'min' and 'max', each at most once, at least one; not {corners}")
    if tdecq is not None:
        tdecq_db = {c: tdecq.results[c].tdecq_db for c in corners if c in tdecq.results}
        tecq_db = tdecq.quantities.get("tecq_db", np.nan) if tecq_db is None else tecq_db
    tdecq_db = dict(tdecq_db or {})
    missing = [c for c in corners if c not in tdecq_db]
    if missing:
        raise ValueError(f"no TDECQ for the corner(s) {missing}: give the TDECQ run (tdecq=) or tdecq_db per corner")
    if tecq_db is None or not np.isfinite(float(tecq_db)):
        raise ValueError(f"no TECQ: run TDECQ with tecq=True (its capture {TECQ!r}) or give tecq_db")
    name = str(p.value("tft_pattern"))
    overrides = ()
    if stimulus is None:
        if name not in _PATTERNS:
            raise ProfileConflict(f"{p.name}: the test pattern is {name!r} ({p.parameters['tft_pattern'].source}), which this builder does "
                                  "not generate: give a stimulus (the run then makes no compliance claim)")
        stimulus = _PATTERNS[name]
    elif (stimulus.pattern.upper(), stimulus.convention) != (name.upper(), "802.3"):
        overrides = (f"pattern {stimulus.pattern} in place of the profile's {name}: no compliance claim",)
    lanes_p = int(p.value("tft_p"))
    per_set = E.INTERLEAVE * E.TEST_SYMBOL_PAM4 * (E.CODEWORD_SYMBOLS // lanes_p)       # PAM4 symbols of a set of test blocks
    hists, checks, verdicts, levels, links, sers, bers, blocks, sent, warnings, prov = {}, {}, {}, {}, {}, {}, {}, {}, {}, [], None
    for corner in corners:
        level = voa_level(p, tdecq_db=float(tdecq_db[corner]), tecq_db=float(tecq_db), orx_sensitivity_dbm=orx_sensitivity_dbm,
                          test_fiber_penalties_db=test_fiber_penalties_db)
        if level < 0:
            warnings.append(f"{corner}: the VOA level is {level:.3f} dB, below 0: the test fiber and ORx corrections ask for gain; run at 0 dB")
        link = functional_receiver(tx, p, orx, corner=corner, voa_db=max(level, 0.0), wavelength_nm=wavelength_nm)
        if precoding is not None:
            link = with_precoding(link, precoding)
        conf = configure(link, *tx_profiles)
        res = engine.run(conf, stimulus, int(n_symbols), seed=seed)
        prov = prov or res.provenance
        warnings += [f"{corner}: {w}" for w in res.provenance.warnings]
        v = res.values
        if "decisions" not in v:
            raise ValueError("the run made no decisions: the ORx's last block decides")
        dec_start, dec = v["decisions"]
        sym, delay, first = np.asarray(v["symbols"]), int(v["delay_ui"]), int(v["counted_from_ui"])
        last = min(sym.size, dec_start + dec.size - delay)
        decided = np.asarray(dec)[first + delay - dec_start: last + delay - dec_start]
        errors = F.test_block_errors(F.pam4_bit_errors(decided, sym[first:last]), p=lanes_p)
        if errors.size == 0:
            raise ValueError(f"{corner}: {last - first} decided symbols hold no whole set of test blocks ({per_set} PAM4 symbols): "
                             "give more n_symbols")
        hists[corner] = F.error_histogram(errors, k_max=len(p.value("tft_mask")))
        blocks[corner], sent[corner] = errors, (first, sym[first:last])
        checks[corner], verdicts[corner] = functional_checks(hists[corner], p)
        levels[corner], links[corner], sers[corner], bers[corner] = level, conf, float(v["ser"]), float(v["ber"])
    verdict = _overall(verdicts.values())
    need = F.blocks_in(float(p.value("tft_min_duration_s")), float(p.value("baud_gbd")) * 1e9, p=lanes_p)
    provenance = dataclasses.replace(prov, profiles=(p.name,) + tuple(x.name for x in tx_profiles), warnings=tuple(warnings),
                                     overrides=prov.overrides + tuple(p.replaced) + overrides,
                                     methods=prov.methods + (("functional_test", "180.9.8"),))
    values = {"verdict": verdict, "verdicts": verdicts, "histograms": hists, "checks": checks, "voa_level_db": levels, "ser": sers,
              "ber": bers, "block_errors": blocks, "counted": sent, "blocks_required": need, "pattern": stimulus.pattern,
              "convention": stimulus.convention,
              "symbols": int(n_symbols)}
    if precoding is not None:
        values["precoding"] = bool(precoding)
    return FunctionalTestRun(values=values, budget={}, provenance=provenance, links=links)
