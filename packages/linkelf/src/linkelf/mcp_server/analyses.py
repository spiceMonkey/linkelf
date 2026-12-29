"""The analyses ``run`` starts, each one function of the package on a kept link, with its memory class, its estimate and the Python
that reruns it.

**The analyses** (:data:`ANALYSES`), by the link they run on (:func:`link_kind`: a link a standard's config sheet configured, the
link a design profile describes, or a link of blocks), each the package's own generic function: none names a design. A sheet is an input only: its link runs the same
analyses as any link, at its settings, and no result is a COM figure or a verdict against a clause's COM requirement.

.. list-table::
   :header-rows: 1
   :widths: 18 18 64

   * - analysis
     - engine
     - the package's function, by link
   * - ``ber``
     - statistical
     - :func:`~linkelf.system.run.run_system` on the electrical NRZ reference link (its profile's own receiver search first, unless
       ``settings_from`` names a run's settings, :class:`~linkelf.engines.base.NoSearch`); on a link of blocks the
       engine's own run at the link's settings, :meth:`StatisticalEngine.run
       <linkelf.engines.statistical.engine.StatisticalEngine.run>` on the configured link (the walk), and on a link a standard's sheet
       configured :func:`~linkelf.system.sheet_run.run_sheet_link`, the same with the sheet's own noise (never a sheet's search); on a
       linear link of equally spaced levels :func:`~linkelf.system.link_analysis.walk_ber` of the walk too. The statistical engine judges linear
       links: a link with a curve that is not linear, every optical design's among them, runs in the time domain
   * - ``ber``
     - time_domain
     - :func:`~linkelf.system.run.run_system` with the time-domain engine: errors counted over ``n_symbols``, with their 99 %
       interval (an optical design's receiver search counts its candidates first); with a :class:`~linkelf.core.types.Stimulus` on a
       link of blocks, or on a sheet's link through :func:`~linkelf.system.sheet_run.run_sheet_link`
   * - ``sensitivity``
     - time_domain
     - :func:`~linkelf.system.link_analysis.optical_sensitivity` on the optical designs' links: the receiver sensitivity (OMA at the
       target) and the power margin, counted (the optical NRZ reference link's 1e-12 by extrapolation from counted points); where the
       design names a TDEC profile, the sensitivity against that profile's limit (:func:`~linkelf.system.tdec.judge_sensitivity`). The
       400G link takes it with its DFE, not with its MLSD, whose levels would not follow the light. The micro-VCSEL and micro-LED lanes do
       not take it: their ``ber`` reads the target itself, bit by bit, and gives the margin and the sensitivity from that reading
   * - ``tdecq``
     - time_domain
     - :func:`~linkelf.system.tdecq.run_tdecq` on a design's transmitter (``options`` ``{"part": "transmitter"}``) through the test
       its profile names (the 100G pluggable's: 100GBASE-DR; the 200G silicon-photonics pluggable's: 800GBASE-DR4); on the 400G
       link's transmitter through its design's own set-up, an exploration figure that judges no limit
   * - ``tdec``
     - time_domain
     - :func:`~linkelf.system.tdec.run_tdec` on the micro-ring co-packaged NRZ design's transmitter (the same option) through the
       test its profile names (the OCI's), RIN_OMA with the test's reflector at its phases
       (:func:`~linkelf.system.tdec.rin_test_links`) unless ``rin_test`` is false
   * - ``jitter_transfer``, ``jitter_tolerance``
     - either
     - :func:`~linkelf.system.link_analysis.link_jitter_transfer` and :func:`~linkelf.system.link_analysis.link_jitter_tolerance` on
       the links with a clock recovery (the two NRZ reference links), the tolerance against the profile's mask; the transfer on the
       micro-ring link too, at the frequencies ``f_hz`` gives

Any other pairing is refused with what to run instead: for the three designs for exploration by what their builder says it holds (a
transmitter's test, a reading of its own, how its receiver follows the light; :class:`~linkelf.system._designs.Builder`). Their runs build
the link again from its profile, so a link of theirs that was edited is refused too, with the design values to change instead
(:func:`_refuse_edits`), and each result carries how far the design may be trusted (the plan's ``trust``). Before a job is queued, a link
the engine would refuse is refused with the engine's own reasons (:func:`~linkelf.mcp_server.checks.engine_checks`, as ``check_link`` reads them).

**Memory classes** (:func:`memory_class`, the classes of :data:`~linkelf.mcp_server.jobs.MEMORY_GB`): heavy for a time-domain count
longer than :data:`TD_HEAVY_SYMBOLS` symbols, what it keeps growing with its length; on the micro-ring link for every ``ber``,
``sensitivity`` and ``jitter_transfer`` (its run with its receiver's search held :data:`MRM_PEAK_GB` GB), and for ``tdec`` on its
transmitter above :data:`TDEC_SAMPLES_PER_UI` samples per UI, whose memory and time grow with the grid; light for everything else: the electrical NRZ
link's runs under 0.4 GB, a walk through the pulse, the walk of a sheet's link at its settings up to 2.7 GB, the other optical designs'
time-domain runs (each count one at a time, its receiver's search and its sensitivity's trials too; the optical NRZ
reference link's run with its search, its loop's S-curve and its count held :data:`NRZ_OPTICAL_PEAK_GB` GB called directly, light),
TDECQ 0.6 GB (the silicon-photonics pluggable's 0.7 GB), TDEC :data:`MRM_TX_PEAK_GB` GB on its profile's grid,
and the NRZ reference links' jitter sweeps, which run one count or one walk at a time. The queue
holds each job to its class (:mod:`~linkelf.mcp_server.jobs`). No analysis here searches the settings a sheet permits:
``optimize`` does (:mod:`~linkelf.mcp_server.searches`).

**Estimates** (:func:`estimate`): first the timings measured on this machine and kept in the workspace, the median of the last runs
of the same key (the analysis, the engine, the link's kind and model, whether it searches, the symbols or frequencies it runs);
otherwise the package's table (:data:`TIMINGS`), timings measured when this version was built on an arm64 laptop with 16 GB, or stated in
the package's own notes, combined by what the run does (its receiver's search, its walk, its symbols, its frequencies, its trials);
where neither gives a basis, none, and the run starts only with ``accept_cost``. The two pluggables are one kind of link, each with
its own timings (the 200G silicon-photonics pluggable's under ``siph_pluggable`` and ``siph_pluggable_tx``), keyed so in the
measured runs too.

**A run's memory** (:func:`memory_need`): the most the last runs of the same key held on this machine; otherwise :data:`MEMORY`, what a run
of the kind held at its default length and what a time-domain count keeps per million symbols past it, measured when this version was
built; a transmitter's test in proportion to its grid. It says what to change for the run to hold less, and how many symbols fit.

**The snippet** (:func:`snippet`) is the Python that reruns a job without the server: it reads the link's spec from the workspace,
makes the profile again and calls the same function with the same arguments. The worker runs exactly that text, so a result and its
snippet cannot part; every value written into it is a number, a name the tool's schema allows, or a path the server resolved.
:func:`snippet_parts` gives its pieces, which a sweep (:mod:`~linkelf.mcp_server.sweeps`) puts in a function of its points.
"""

from __future__ import annotations

import math

from linkelf.mcp_server import library as L
from linkelf.mcp_server.jobs import ANY_ADVICE, MEMORY_GB, Analysis, Estimate, MemoryNeed
from linkelf.mcp_server.library import ToolError

__all__ = ["ANALYSES", "ENGINES", "KINDS", "TD_HEAVY_SYMBOLS", "TIMINGS", "link_kind", "memory_class", "memory_need", "plan", "estimate",
           "engine_refusal", "snippet_parts", "snippet", "execute", "ANALYSIS"]

#: the analyses ``run`` takes, with the engines each runs in
ANALYSES = {"ber": ("statistical", "time_domain"), "sensitivity": ("time_domain",),
            "tdecq": ("time_domain",), "tdec": ("time_domain",), "jitter_transfer": ("statistical", "time_domain"),
            "jitter_tolerance": ("statistical", "time_domain")}
#: the engines
ENGINES = ("statistical", "time_domain")
#: the kinds of link (:func:`link_kind`)
KINDS = ("reference", "nrz", "nrz_optical", "pluggable", "pluggable_tx", "mrm", "mrm_tx", "cpx", "cpx_tx", "vcsel", "micro_led", "blocks")
#: a time-domain count longer than this, in symbols, is heavy
TD_HEAVY_SYMBOLS = 8_000_000
#: the peak memory of the optical designs' time-domain runs with their receiver's search, GB, measured called directly on the machine
#: this version was built on : each is light
NRZ_OPTICAL_PEAK_GB, PLUGGABLE_PEAK_GB, SIPH_PEAK_GB = 0.71, 1.13, 1.47
#: TDECQ of a pluggable's transmitter (the silicon-photonics one's, the larger), and one walk of a sheet's link, GB
TDECQ_PEAK_GB, WALK_PEAK_GB = 0.7, 2.7
#: the micro-ring link's: its time-domain runs with their search, and TDEC of its transmitter on its profile's grid of
#: :data:`TDEC_SAMPLES_PER_UI` samples per UI, with the RIN test's reflector and without
MRM_PEAK_GB, MRM_TX_PEAK_GB, MRM_TX_BARE_PEAK_GB = 3.53, 2.0, 1.18
#: the 400G link's and its transmitter's TDECQ, and the two directly driven lanes', each its reading and its counts: all light
CPX_PEAK_GB, CPX_TX_PEAK_GB, VCSEL_PEAK_GB, MICRO_LED_PEAK_GB = 0.69, 0.67, 0.35, 0.3
#: the samples per UI the 400G transmitter's TDECQ was measured at, its profile's: its memory and time are taken in proportion to the grid
_CPX_TDECQ_SAMPLES = 32
#: the samples per UI TDEC's memory and time were measured at; both are taken in proportion to the grid (at 128 a run held 3.84 GB and
#: took 439 s, 4 GB and 486 s in proportion), and a finer grid is a heavy job
TDEC_SAMPLES_PER_UI = 64

#: the kinds the estimates and the memory classes are keyed by: what was measured, by the profile a link was built from
_DESIGN_KIND = {"nrz-25g-reference": "nrz", "nrz-optical-reference": "nrz_optical", "pam4-100g-pluggable": "pluggable",
                "pam4-200g-siph-pluggable": "pluggable", "nrz-200g-mrm-cpo": "mrm", "pam4-400g-cpx-dr-tfln": "cpx",
                "nrz-32g-vcsel-npo-mmf": "vcsel", "nrz-4g-micro-led-npo": "micro_led"}
#: the kinds whose design builds its transmitter alone, for its transmitter's test: ``<kind>_tx``
_WITH_TRANSMITTER = ("pluggable", "mrm", "cpx")
#: the designs' links a run searches the receiver of, unless ``settings_from`` names a run's settings
_SEARCHED = ("nrz", "nrz_optical", "pluggable", "mrm", "cpx", "vcsel", "micro_led")
#: each design's profile, by its name: the module and the function that make it
_PROFILE = {"nrz-25g-reference": ("linkelf.profiles.nrz_reference", "nrz_reference_profile"),
            "nrz-optical-reference": ("linkelf.profiles.nrz_reference", "nrz_optical_reference_profile"),
            "pam4-100g-pluggable": ("linkelf.profiles.pam4_pluggable", "pam4_pluggable_profile"),
            "pam4-200g-siph-pluggable": ("linkelf.profiles.siph_pluggable", "siph_pluggable_profile"),
            "nrz-200g-mrm-cpo": ("linkelf.profiles.mrm_cpo_nrz", "mrm_cpo_nrz_profile"),
            "pam4-400g-cpx-dr-tfln": ("linkelf.profiles.cpx_400g", "cpx_400g_profile"),
            "nrz-32g-vcsel-npo-mmf": ("linkelf.profiles.vcsel_npo", "vcsel_npo_profile"),
            "nrz-4g-micro-led-npo": ("linkelf.profiles.micro_led_npo", "micro_led_npo_profile")}
#: a design that shares its kind with another but has its own timings: by its profile id, the key its kind's timings
#: and this machine's measured runs are read under
_TIMING_KIND = {"design/pam4-200g-siph-pluggable": {"pluggable": "siph_pluggable", "pluggable_tx": "siph_pluggable_tx"}}
_TD_DEFAULT_SYMBOLS = 1_000_000

#: the package's table of timings, seconds, measured on the machine this version was built on (an arm64 laptop with 16 GB, one run
#: alone) unless the note says the package's own notes state it: per kind of link, its receiver's search before a run with no
#: settings given, one walk at the found settings by model (``quiet``: the transmitter's jitter and the laser's noise off), a
#: time-domain count per million symbols, the sensitivity search's trials, TDECQ, and the walks' jitter sweeps
TIMINGS = {
    # a link a standard's sheet configured, at its settings: the 802.3ck KR link of a recorded channel with four crosstalk paths
    "reference": {"walk_s": {"model": 4.2}, "td_s_per_msym": {"model": 4.5}},
    "nrz": {"search_s": 272.9, "walk_s": {"model": 3.7}, "td_s_per_msym": {"model": 8.6},
            "jitter_transfer_s": {"statistical": 1.5}, "jitter_tolerance_s_per_f": {"statistical": 632.0}},
    # the optical designs in the time domain at 32 samples per UI: their receiver's search counted at a stressed
    # point, a count per million symbols at the design point, and the sensitivity's counted trials; the optical NRZ link's search
    # includes its loop's S-curve and the extrapolation to its target (383 s and 75 s), which its every run makes, and its
    # sensitivity is that extrapolation, no further run
    "nrz_optical": {"search_s": 458.4, "td_s_per_msym": {"model": 11.2}, "sensitivity_s": 0.0},
    "pluggable": {"search_s": 110.0, "td_s_per_msym": {"model": 10.7}, "sensitivity_s": 7.4},
    # TDECQ on the profiles' TDECQ grid, 64 samples per UI (26.7 s and 35.5 s at 32)
    "pluggable_tx": {"tdecq_s": 82.3},
    "siph_pluggable": {"search_s": 84.7, "td_s_per_msym": {"model": 9.1}, "sensitivity_s": 9.7},
    "siph_pluggable_tx": {"tdecq_s": 168.0},
    # the micro-ring co-packaged link on its 2.5D crossing at 32 samples per UI, and TDEC on the profile's TDEC grid (64): the two
    # patterns, then RIN_OMA with the test's reflector at eight phases
    "mrm": {"search_s": 896.4, "td_s_per_msym": {"model": 126.0}, "sensitivity_s": 612.8,
            "jitter_transfer_s_per_f": 228.5},
    "mrm_tx": {"tdec_s": 37.3, "rin_test_s": 205.1},
    # the designs for exploration: the 400G link's receiver solve, and its count at its profile's 32 samples per UI (a sensitivity's trials
    # beside them), and TDECQ of its transmitter there; the two directly driven lanes' reading, the counts that check it, and the count at
    # the lane's own light. Each measured once, on a machine of the same kind that ran other work beside it
    "cpx": {"search_s": 2.3, "td_s_per_msym": {"model": 11.7}, "sensitivity_s": 15.1},
    "cpx_tx": {"tdecq_s": 151.7},
    "vcsel": {"reading_s": 47.2, "check_s": 203.6, "td_s_per_msym": {"model": 245.0}},
    "micro_led": {"reading_s": 41.0, "td_s_per_msym": {"model": 222.0}},
}
#: what a run of each kind of link holds, GB, at up to a million symbols with its receiver's search, and what a time-domain count keeps
#: for each further million, measured on the same machine; a link of blocks and a sheet's by whether a loop runs (``closed_loop``)
MEMORY = {
    "blocks/open_loop": (0.28, 0.08), "blocks/closed_loop": (0.28, 0.13), "reference/open_loop": (WALK_PEAK_GB, 0.08),
    "reference/closed_loop": (WALK_PEAK_GB, 0.13), "nrz": (0.4, 0.13), "nrz_optical": (NRZ_OPTICAL_PEAK_GB, 0.11),
    "pluggable": (PLUGGABLE_PEAK_GB, 0.1), "siph_pluggable": (SIPH_PEAK_GB, 0.12), "mrm": (MRM_PEAK_GB, 0.13), "cpx": (CPX_PEAK_GB, 0.1),
    "vcsel": (VCSEL_PEAK_GB, 0.12), "micro_led": (MICRO_LED_PEAK_GB, 0.12),
}
#: where an entry of :data:`TIMINGS` does not come from a run measured when this version was built, what it comes from
TIMING_NOTES: dict = {"reference.walk_s": "a sheet's link with four crosstalk paths; more paths or a finer sheet take longer"}
#: the jitter sweeps' frequencies by default (:func:`~linkelf.system.link_analysis.link_jitter_tolerance`: seven)
_JTOL_DEFAULT_F = 7
#: a worker's own time, seconds: its start, its imports and its result written, measured on a link of three blocks (a workspace's
#: first job also builds matplotlib's font cache, some 8 s more)
WORKER_S = 1.2


# ------------------------------------------------------------------ the kind of link

def link_kind(record: dict) -> str:
    """The kind of a kept link (:data:`KINDS`), from how it was made and its profile."""
    base, ref = record["base"], record["profile"]
    if base["kind"] == "reference":
        return "reference"
    if base["kind"] == "profile":
        kind = _DESIGN_KIND[ref["name"]]
        if kind in _WITH_TRANSMITTER and base.get("options", {}).get("part") == "transmitter":
            return f"{kind}_tx"
        return kind
    return "blocks"


def _builder(record: dict):
    """The builder of a design's link (:class:`~linkelf.system._designs.Builder`), whose properties say what its run is; None for any
    other link."""
    from linkelf.system._designs import builder_of

    ref = record["profile"]
    return builder_of(L.make_profile(None, ref)) if record["base"]["kind"] == "profile" else None


def _model(link) -> str:
    """The pluggable's model as its link carries it: ``full`` (the laser's noise), ``jitter`` (the transmitter's jitter alone) or
    ``quiet`` (neither)."""
    if _laser_noise(link):
        return "full"
    return "jitter" if _tx_jitter(link) else "quiet"


def _laser_noise(link) -> bool:
    return any((getattr(b, "linewidth_hz", 0) or 0) > 0 or getattr(b, "rin_db_per_hz", None) is not None
               or getattr(b, "phase_noise", None) is not None for b in link.blocks.values())


def _tx_jitter(link) -> bool:
    return any(bool(getattr(b, "has_jitter", False)) for b in link.blocks.values() if type(b).__name__ == "PamTransmitter")


# ------------------------------------------------------------------ the plan: what a job runs

def _refuse_lane(analysis: str, kind: str, design) -> None:
    """What a design's builder says it lacks for ``analysis``, refused with what to run instead: a transmitter's test or a clock
    recovery it does not have, or a target its own reading judges."""
    words, whole = _KIND_WORDS[kind], not kind.endswith("_tx")
    own = "Run analysis='ber' with engine='time_domain'" + ("" if whole else " on the link end to end (options {'part': 'link'})")
    if analysis in ("ber", "sensitivity") and not whole:
        raise ToolError(f"{words} ends in light, with no receiver: judge it by analysis='tdecq', or run the link end to end (options "
                        "{'part': 'link'})")
    if analysis == "sensitivity" and design.reading:
        raise ToolError(f"sensitivity extends the straight line of Q through counted points, which leaves out the noise that grows with the "
                        f"light and so reads better than {words} is: its verdict is its own reading, bit by bit. {own}: its result gives the "
                        "margin and the receiver sensitivity at the target from that reading")
    if analysis in ("tdec", "tdecq") and not design.tdec_profile and not design.tdecq_profile:
        if design.tdecq_setup is None:
            raise ToolError(f"{analysis} is a transmitter's test and {words} has none: no standard's test fits such a lane, and its design "
                            f"builds no transmitter alone. {own}: its result gives the launched light, the margin and the eye")
        if analysis == "tdec":
            raise ToolError(f"TDEC is the test of an NRZ transmitter and {words} sends PAM4: run analysis='tdecq' on its transmitter "
                            "(options {'part': 'transmitter'}), an exploration figure")
        if whole:
            raise ToolError(f"tdecq runs on the transmitter alone, and this is {words}: make its transmitter (create_link with options "
                            "{'part': 'transmitter'})")
    if analysis in ("jitter_transfer", "jitter_tolerance"):
        clock = "ideal but for a stated random jitter (design_values rx_clock_rj_ui)" if design.reading else "ideal, at the phase its receiver is solved at"
        raise ToolError(f"{analysis} reads a clock recovery, and {words} has none: its sampler's clock is {clock}. {own}")


def _refuse_unfollowed(link, kind: str, design) -> None:
    """Refuse a sensitivity whose search would leave the detector's levels behind the light: a design that does not say how its receiver
    follows the power (``count_at_power``) is moved as any link is, its slicer's levels with the photocurrent, and a sequence detector's
    levels are not among them."""
    from linkelf.blocks.receiver import DecisionFeedback

    if design is None or design.count_at_power is not None or any(isinstance(b, DecisionFeedback) for b in link.blocks.values()):
        return
    raise ToolError(f"sensitivity moves the light's power and its slicer's levels with it, and a sequence detector's levels would stay behind: "
                    f"{_KIND_WORDS[kind]} takes it with a DFE (options {{'detector': 'dfe'}}). With this detector, sweep analysis='ber' over "
                    "vary='design_value', name='channel_loss_db', which solves the receiver again at each loss")


def _refuse_edits(entry: dict, kind: str, design) -> None:
    """Refuse a link whose edits its design's run would leave out: one built again from its profile (``rebuilt_with``), on its first
    part. The settings the run takes (``run_settings``) are what a sweep of one lays over, and pass."""
    if design is None or design.rebuilt_with is None or kind.endswith("_tx"):
        return
    taken = set(design.run_settings or ())
    out = [op for op in entry.get("history", ()) if not (op.get("op") == "set" and set(op["settings"]) <= taken)]
    if out:
        said = "; ".join(f"{op['op']} " + (", ".join(op["settings"]) if op["op"] == "set" else str(op.get("block", "")) if
                                           isinstance(op.get("block", ""), str) else str(op["block"].get("name", ""))) for op in out)
        raise ToolError(f"the run of {_KIND_WORDS[kind]} builds its link again from its profile, so this link's edits ({said}) would be left "
                        "out of it: change the design's values instead (design_values in create_link, or edit_link's swap_profile; a sweep "
                        "with vary='design_value'), which describe_profile lists"
                        + (f". The settings its run takes: {sorted(taken)}, by a sweep with settings_from" if taken else ""))


def _refuse_pairing(analysis: str, engine: str, kind: str, design=None) -> None:
    where = {"sensitivity": "the optical reference designs (design/nrz-optical-reference, design/pam4-100g-pluggable, "
                            "design/pam4-200g-siph-pluggable, design/nrz-200g-mrm-cpo, design/pam4-400g-cpx-dr-tfln)",
             "tdecq": "a PAM4 design's transmitter (create_link from='profile', profile design/pam4-100g-pluggable, "
                      "design/pam4-200g-siph-pluggable or design/pam4-400g-cpx-dr-tfln, options {'part': 'transmitter'})",
             "tdec": "an NRZ design's transmitter (create_link from='profile', profile design/nrz-200g-mrm-cpo, options {'part': "
                     "'transmitter'})",
             "jitter_transfer": "the NRZ reference links (design/nrz-25g-reference, design/nrz-optical-reference), and, in the time "
                                "domain at frequencies given (f_hz), design/nrz-200g-mrm-cpo's link",
             "jitter_tolerance": "the NRZ reference links (design/nrz-25g-reference, design/nrz-optical-reference)",
             "ber": "a reference design's link, a link of blocks or a sheet's link"}
    # what another analysis judges is said first, whatever engine was asked for
    if kind in _BY_BUILDER and design is not None:
        _refuse_lane(analysis, kind, design)
    if analysis == "ber" and kind == "mrm_tx":
        raise ToolError("the micro-ring link's transmitter alone ends in light, with no receiver: judge it by analysis='tdec', or run "
                        "the link end to end (options {'part': 'link'})")
    if analysis == "tdecq" and kind in ("mrm", "mrm_tx"):
        raise ToolError("TDECQ is the test of a PAM4 transmitter and the micro-ring link sends NRZ: run analysis='tdec' on its "
                        "transmitter (options {'part': 'transmitter'})")
    if analysis == "tdec" and kind in ("pluggable", "pluggable_tx"):
        raise ToolError("TDEC is the test of an NRZ transmitter and the pluggable sends PAM4: run analysis='tdecq' on its transmitter "
                        "(options {'part': 'transmitter'})")
    if analysis == "jitter_tolerance" and kind == "mrm":
        raise ToolError(f"{analysis} runs on {where[analysis]}: the micro-ring link's profile holds no jitter mask to judge it against; "
                        "jitter_transfer (f_hz given) reads its loop's transfer")
    if engine not in ANALYSES[analysis]:
        raise ToolError(f"{analysis} runs with engine={' or '.join(repr(e) for e in ANALYSES[analysis])}, not {engine!r}")
    if engine == "statistical" and kind in _CURVED_KINDS:
        raise ToolError(f"{_KIND_WORDS[kind]} has curves that are not linear, and the statistical engine judges linear links only: "
                        f"run {analysis} with engine='time_domain'")
    ok = {"ber": ("nrz", "nrz_optical", "pluggable", "mrm", "cpx", "vcsel", "micro_led", "blocks", "reference"),
          "sensitivity": ("nrz_optical", "pluggable", "mrm", "cpx"), "tdecq": ("pluggable_tx", "cpx_tx"), "tdec": ("mrm_tx",),
          "jitter_transfer": ("nrz", "nrz_optical", "mrm"), "jitter_tolerance": ("nrz", "nrz_optical")}[analysis]
    if analysis == "ber" and kind == "pluggable_tx":
        raise ToolError("the pluggable's transmitter alone ends in light, with no receiver: judge it by analysis='tdecq', or run "
                        "the link end to end (options {'part': 'link'})")
    if kind not in ok:
        raise ToolError(f"{analysis} runs on {where[analysis]}; this link is {_KIND_WORDS[kind]}")


#: the kinds of link whose curves are not all linear: they run in the time domain
_CURVED_KINDS = ("nrz_optical", "pluggable", "pluggable_tx", "mrm", "mrm_tx", "cpx", "cpx_tx", "vcsel", "micro_led")
#: the kinds whose analyses their design's builder says, by what it holds and what it leaves out (:func:`_refuse_lane`)
_BY_BUILDER = ("cpx", "cpx_tx", "vcsel", "micro_led")
_KIND_WORDS = {"reference": "a link a standard's sheet configured", "nrz": "the NRZ reference link", "nrz_optical": "the optical NRZ reference link",
               "pluggable": "the pluggable's end-to-end link", "pluggable_tx": "the pluggable's transmitter", "mrm": "the micro-ring co-packaged NRZ link",
               "mrm_tx": "the micro-ring co-packaged NRZ link's transmitter", "cpx": "the 400G co-packaged or near-package link",
               "cpx_tx": "the 400G co-packaged or near-package link's transmitter", "vcsel": "the micro-VCSEL lane",
               "micro_led": "the micro-LED lane", "blocks": "a link of blocks"}


def plan(ws, entry: dict, link, analysis: str, engine: str, args: dict, settings_job: dict | None = None) -> dict:
    """What a job of ``analysis`` on a kept link runs: the function, its arguments, its kind and model (plain JSON, kept in the job's
    record). ``settings_job`` is the record of the finished job ``settings_from`` names.

    Raises
    ------
    ToolError
        An analysis the link or the engine does not take, an argument it does not take, or settings from a job that has none.
    """
    if analysis not in ANALYSES:
        raise ToolError(f"no analysis {analysis!r}; the analyses are {sorted(ANALYSES)}")
    if engine not in ENGINES:
        raise ToolError(f"no engine {engine!r}; the engines are {list(ENGINES)}")
    record = entry["record"]
    kind = link_kind(record)
    design = _builder(record)
    _refuse_pairing(analysis, engine, kind, design)
    _refuse_edits(entry, kind, design)
    if analysis == "sensitivity":
        _refuse_unfollowed(link, kind, design)
    td = engine == "time_domain"
    allowed = set()
    if analysis == "ber" and td:
        allowed |= {"n_symbols", "seed"} | ({"pattern"} if kind in ("blocks", "reference") else set())
    if analysis == "ber" and td and design is not None and "check" in design.run_options:
        allowed.add("check")
    if analysis in ("jitter_transfer", "jitter_tolerance"):
        allowed.add("f_hz")
    if kind in _SEARCHED and analysis in ("ber", "sensitivity", "jitter_transfer", "jitter_tolerance"):
        allowed.add("settings_from")
    if analysis == "tdec":
        allowed |= {"seed", "rin_test"}
        from linkelf.system.tdec import RIN_REFLECTOR

        if RIN_REFLECTOR in link.blocks:
            raise ToolError(f"this transmitter holds the RIN test's reflector ({RIN_REFLECTOR}) already, which would change its other "
                            "figures: make it without the option rin_test; tdec adds the reflector for RIN_OMA by itself")
    given = {k for k, v in args.items() if v is not None}
    if design is not None and design.run_settings == () and "settings_from" in allowed:
        allowed.discard("settings_from")
        if settings_job is not None:
            raise ToolError(f"{_KIND_WORDS[kind]}'s run reads its target, bit by bit, where it finds its receiver's settings itself; given "
                            "settings it would only count, and no count reaches such a target: run it without settings_from")
    if analysis == "jitter_transfer" and kind == "mrm" and "f_hz" not in given:
        raise ToolError("jitter_transfer on the micro-ring link needs f_hz: its profile holds no loop bandwidth to take the frequencies "
                        "from")
    if given - allowed:
        raise ToolError(f"{analysis} in the {engine} engine on {_KIND_WORDS[kind]} takes {sorted(allowed) or 'no arguments'}; not "
                        f"{sorted(given - allowed)}")
    if settings_job is not None:
        if settings_job.get("link") != entry["handle"] and not _same_design(ws, settings_job, record):
            raise ToolError(f"settings_from {settings_job['job']} ran on another design's link: give a job of a link of the same design")
    model = _model(link) if kind in ("pluggable", "blocks", "reference") else "model"
    at_settings = kind in ("blocks", "reference") and engine == "statistical"
    p = {"analysis": analysis, "engine": engine, "kind": kind, "model": model, "link": entry["handle"],
         "walk_ber": bool(at_settings and _walk_gives_ber(link, kind)), "arguments": {},
         "settings_from": None if settings_job is None else settings_job["job"],
         "profile_id": L.profile_id_of(record["profile"])}
    trust = L.DESIGNS[record["profile"]["name"]].trust if design is not None else ()
    if trust:
        p["trust"] = list(trust)
    a = p["arguments"]
    if analysis == "sensitivity" and design is not None and design.rebuilt_with is not None:
        p["design_symbols"] = _default_symbols(design)                    # what its run counts at the design point before the trials
    if td and analysis == "ber":
        a["n_symbols"] = int(args.get("n_symbols") or _default_symbols(design))
        if args.get("seed") is not None:
            a["seed"] = int(args["seed"])
        if "check" in allowed:
            a["check"] = True if args.get("check") is None else bool(args["check"])
        if kind in ("blocks", "reference"):
            a["pattern"] = str(args.get("pattern") or "random")
            a["mode"] = "closed_loop" if link.routes else "open_loop"
            a.setdefault("seed", 1)
    if analysis == "tdec":
        a["rin_test"] = True if args.get("rin_test") is None else bool(args["rin_test"])
        p["samples_per_ui"] = int(next(b.timebase.samples_per_ui for b in link.blocks.values() if getattr(b, "timebase", None) is not None))
        held, most = _tdec_gb(p), MEMORY_GB["heavy"]
        if held > most:
            grid = int(most * TDEC_SAMPLES_PER_UI / _tdec_gb({**p, "samples_per_ui": TDEC_SAMPLES_PER_UI}))
            raise ToolError(f"tdec at {p['samples_per_ui']} samples per UI would hold some {held:.3g} GB, more than a heavy job's {most:g} "
                            f"GB: build the transmitter at {grid} samples per UI or fewer (options {{'samples_per_ui': ...}}); its "
                            f"profile's grid is {TDEC_SAMPLES_PER_UI}")
        if args.get("seed") is not None:
            a["seed"] = int(args["seed"])
    if analysis == "tdecq" and design.tdecq_setup is not None:           # its grid is an option, and its time and memory follow it
        p["samples_per_ui"] = int(next(b.timebase.samples_per_ui for b in link.blocks.values() if getattr(b, "timebase", None) is not None))
        held, most = _cpx_tdecq_gb(p), MEMORY_GB["light"]
        if held > most:
            raise ToolError(f"tdecq at {p['samples_per_ui']} samples per UI would hold some {held:.3g} GB, more than a light job's {most:g} "
                            f"GB: build the transmitter at {int(most * _CPX_TDECQ_SAMPLES / CPX_TX_PEAK_GB)} samples per UI or fewer "
                            f"(options {{'samples_per_ui': ...}}); its profile's grid is {_CPX_TDECQ_SAMPLES}")
    if analysis in ("jitter_transfer", "jitter_tolerance") and args.get("f_hz") is not None:
        a["f_hz"] = [float(f) for f in args["f_hz"]]
    p["function"] = _function(analysis, kind, engine)
    return p


def _default_symbols(design) -> int:
    """The symbols a count runs where none are asked for: the design's run's own default where its verdict is not that count's to give or
    its run builds its link again (``rebuilt_with``); one million for any other link."""
    import inspect

    if design is None or design.rebuilt_with is None:
        return _TD_DEFAULT_SYMBOLS
    return int(inspect.signature(design.run).parameters["n_symbols"].default)


def engine_refusal(ws, record: dict, link, engine: str) -> str:
    """Why a run of a kept link in ``engine`` would be refused, in the package's words, read before any job; empty: it would run."""
    from linkelf.mcp_server.checks import engine_checks

    (conf, problems, _), _ = L.captured(L.configured, ws, record, link)
    if conf is None:
        return f"the link cannot be configured with its profile: {'; '.join(problems)} (check_link gives every reason)"
    if engine == "statistical" and conf.reference_options:           # a sheet's link runs at its settings: the walk's refusals
        from linkelf.engines.statistical.walk import walk_refusal

        why, _ = L.captured(walk_refusal, conf)
        problems = [why] if why else []
    else:
        check, _ = L.captured(engine_checks, conf, (engine,))
        problems = [] if check[engine]["runs"] else check[engine]["problems"]
    return (f"the {engine.replace('_', '-')} engine refuses this link: {'; '.join(problems)} (check_link gives every reason)" if problems
            else "")


def _same_design(ws, job: dict, record: dict) -> bool:
    try:
        other = ws.get("links", job["link"])["record"]
    except Exception:                                                     # noqa: BLE001  any failure: not the same design
        return False
    return link_kind(other) == link_kind(record) and (other["profile"] or {}).get("name") == (record["profile"] or {}).get("name")


def _walk_gives_ber(link, kind) -> bool:
    """Whether :func:`~linkelf.system.link_analysis.walk_ber` reads the link's walk: a link of blocks whose transmitter sends equally
    spaced levels, a power of two of them, to a slicer with no thresholds set; a sheet's link of two levels."""
    from linkelf.engines.statistical.walk import by_sides

    tx = link.blocks.get(link.through[0]) if link.through else None
    n = getattr(tx, "n_levels", None)
    if kind != "blocks" or not n or n == 2:
        return n == 2
    last = link.blocks.get(link.through[-1])
    return not n & (n - 1) and hasattr(last, "levels_v") and not hasattr(last, "depth") and not by_sides(link)


def _function(analysis: str, kind: str, engine: str = "statistical") -> str:
    if kind == "reference":
        return "linkelf.system.sheet_run.run_sheet_link"
    if kind == "blocks":
        return ("linkelf.engines.statistical.engine.StatisticalEngine.run" if engine == "statistical" else
                "linkelf.system.run_system")
    return {"tdecq": "linkelf.system.run_tdecq", "tdec": "linkelf.system.run_tdec", "jitter_transfer": "linkelf.system.link_jitter_transfer",
            "jitter_tolerance": "linkelf.system.link_jitter_tolerance", "sensitivity": "linkelf.system.optical_sensitivity",
            "ber": "linkelf.system.run_system"}[analysis]


# ------------------------------------------------------------------ memory class

def _tdec_gb(p: dict) -> float:
    """The memory ``tdec`` holds on a planned job's grid, GB: what was measured, in proportion to the grid."""
    return (MRM_TX_PEAK_GB if p["arguments"]["rin_test"] else MRM_TX_BARE_PEAK_GB) * p["samples_per_ui"] / TDEC_SAMPLES_PER_UI


def _cpx_tdecq_gb(p: dict) -> float:
    """The memory ``tdecq`` holds on the 400G transmitter's grid, GB: what was measured, in proportion to the grid."""
    return CPX_TX_PEAK_GB * p["samples_per_ui"] / _CPX_TDECQ_SAMPLES


def memory_class(p: dict) -> tuple[str, str]:
    """``(class, why)`` of a planned job (module notes)."""
    kind, engine, analysis = p["kind"], p["engine"], p["analysis"]
    n = p["arguments"].get("n_symbols")
    if engine == "time_domain" and n is not None and n > TD_HEAVY_SYMBOLS:
        return "heavy", f"a time-domain count of {n:,} symbols, more than {TD_HEAVY_SYMBOLS:,}: what it keeps grows with its length"
    if kind == "mrm":
        return "heavy", (f"the micro-ring link's time-domain runs with their search held {MRM_PEAK_GB:g} GB, more than a light job's "
                         "3 GB: one count at a time")
    if analysis == "tdec":
        grid = p["samples_per_ui"]
        why = f"TDEC of a transmitter at {grid} samples per UI holds some {_tdec_gb(p):.3g} GB"
        return ("heavy", why + f", more than {TDEC_SAMPLES_PER_UI} samples per UI") if grid > TDEC_SAMPLES_PER_UI else ("light", why)
    return "light", {"reference": (f"one walk of a sheet's link at its settings (the 802.3ck KR link of a recorded channel held some "
                                   f"{WALK_PEAK_GB:g} GB)"),
                     "nrz": "the NRZ reference link's runs held under 0.4 GB",
                     "nrz_optical": f"the optical NRZ reference link's time-domain run with its search held {NRZ_OPTICAL_PEAK_GB:g} GB",
                     "pluggable": (f"the pluggable's time-domain run with its search held {PLUGGABLE_PEAK_GB:g} GB (the 200G "
                                   f"silicon-photonics pluggable's {SIPH_PEAK_GB:g} GB): one count at a time"),
                     "pluggable_tx": "TDECQ of a transmitter",
                     "cpx": f"the 400G link's time-domain run with its receiver's solve held {CPX_PEAK_GB:g} GB",
                     "cpx_tx": f"TDECQ of the 400G transmitter held {CPX_TX_PEAK_GB:g} GB at {_CPX_TDECQ_SAMPLES} samples per UI",
                     "vcsel": f"the micro-VCSEL lane's reading and its counts held {VCSEL_PEAK_GB:g} GB",
                     "micro_led": f"the micro-LED lane's reading and its count held {MICRO_LED_PEAK_GB:g} GB",
                     "blocks": "a walk through the pulse, or a short count"}[kind]


def _count_gb(kind: str, mode: str, symbols: float) -> float | None:
    """What a count of ``symbols`` on a link of ``kind`` holds, GB (:data:`MEMORY`)."""
    held = MEMORY.get(f"{kind}/{mode}", MEMORY.get(kind))
    return None if held is None else held[0] + held[1] * max(symbols - 1e6, 0.0) / 1e6


def symbols_that_fit(kind: str, mode: str, limit_gb: float) -> int:
    """The longest count on a link of ``kind`` whose estimate stays within ``limit_gb``, to two figures, down."""
    base, per = MEMORY.get(f"{kind}/{mode}", MEMORY.get(kind))
    n = 1e6 + (limit_gb - base) / per * 1e6
    step = 10.0 ** (math.floor(math.log10(n)) - 1)
    return int(n // step * step)


def memory_need(queue, p: dict, *, key: str | None = None, symbols: float | None = None) -> MemoryNeed:
    """What a planned job is expected to hold (module notes). ``key`` and ``symbols``: a search's own, whose counts are kept together.

    Returns
    -------
    MemoryNeed
    """
    kind, analysis, a = p["kind"], p["analysis"], p["arguments"]
    n = symbols if symbols is not None else a.get("n_symbols", p.get("design_symbols"))
    td = p["engine"] == "time_domain"
    held_kind = _timing_kind(p)
    counted = td and (f"{held_kind}/{a.get('mode', '')}" in MEMORY or held_kind in MEMORY)
    if analysis in ("tdec", "tdecq") and "samples_per_ui" in p:
        advice = f"build the transmitter at fewer samples per UI than {p['samples_per_ui']} (options {{'samples_per_ui': ...}})"
    elif counted and n is not None:
        fits = symbols_that_fit(held_kind, a.get("mode", ""), MEMORY_GB["heavy"])
        advice = f"count fewer symbols (up to some {fits:,} are estimated to fit a heavy job)"
    else:
        advice = ANY_ADVICE
    rows = queue.measured_memory(_key(p) if key is None else key)
    if rows:
        return MemoryNeed(rows[0], f"measured on this machine: the most the last {rows[1]} run(s) of this kind held", advice)
    table = "the package's table, measured when this version was built"
    if analysis == "tdec":
        return MemoryNeed(_tdec_gb(p), f"{table}: TDEC in proportion to its {p['samples_per_ui']} samples per UI", advice)
    if analysis == "tdecq":
        held = _cpx_tdecq_gb(p) if "samples_per_ui" in p else TDECQ_PEAK_GB
        return MemoryNeed(held, f"{table}: TDECQ of a transmitter of this kind", advice)
    if counted:
        gb = _count_gb(held_kind, a.get("mode", ""), n or _TD_DEFAULT_SYMBOLS)
        return MemoryNeed(gb, f"{table}: a count of {int(n or _TD_DEFAULT_SYMBOLS):,} symbols on {_KIND_WORDS[kind]}", advice)
    if kind == "reference":
        return MemoryNeed(WALK_PEAK_GB, f"{table}: one walk of a sheet's link", advice)
    return MemoryNeed(None, f"the package's table has no memory of {analysis} on {_KIND_WORDS[kind]} in the "
                            f"{p['engine'].replace('_', '-')} engine; none measured on this machine yet", advice)


# ------------------------------------------------------------------ estimates

def _timing_kind(p: dict) -> str:
    """The key the planned job's timings are read under: its kind, or a design's own (:data:`_TIMING_KIND`)."""
    return _TIMING_KIND.get(p.get("profile_id"), {}).get(p["kind"], p["kind"])


def _key(p: dict) -> str:
    a = p["arguments"]
    parts = [p["analysis"], p["engine"], _timing_kind(p), p["model"], "settings" if p["settings_from"] else "search"]
    if "n_symbols" in a:
        parts.append(f"{a['n_symbols']}sym")
    if "f_hz" in a:
        parts.append(f"{len(a['f_hz'])}f")
    if p["analysis"] == "tdecq" and p.get("samples_per_ui", _CPX_TDECQ_SAMPLES) != _CPX_TDECQ_SAMPLES:
        parts.append(f"{p['samples_per_ui']}spui")
    if "check" in a:
        parts.append("checked" if a["check"] else "unchecked")
    if "rin_test" in a:
        parts.append("reflector" if a["rin_test"] else "no_reflector")
        if p["samples_per_ui"] != TDEC_SAMPLES_PER_UI:
            parts.append(f"{p['samples_per_ui']}spui")
    return "/".join(parts)


def _entry(kind: str, name: str, model: str):
    """``(value, note)`` of a table entry, by the link's model where the entry has one."""
    t = TIMINGS.get(kind, {}).get(name)
    if isinstance(t, dict):
        t = t.get(model if model in t else "model", t.get(model))
    return t, TIMING_NOTES.get(f"{kind}.{name}.{model}") or TIMING_NOTES.get(f"{kind}.{name}")


def _table(p: dict, record: dict) -> tuple[float | None, str]:
    """The package's table read for a planned job (module notes): ``(seconds or None, basis)``."""
    kind, model, a, analysis, engine = _timing_kind(p), p["model"], p["arguments"], p["analysis"], p["engine"]
    none = (None, f"the package's table has no timing of {analysis} on {_KIND_WORDS[p['kind']]} in the {engine.replace('_', '-')} "
                  "engine")
    terms, notes = [], []

    def take(name, what, times=1.0, unit=""):
        value, note = _entry(kind, name, model)
        if value is None:
            raise LookupError
        terms.append((value * times, f"{what} {value:g} s{unit}" + (f" times {times:g}" if times != 1.0 else "")))
        if note:
            notes.append(note)

    try:
        if "reading_s" in TIMINGS.get(kind, {}):                         # read at settings given too: no search of its own
            take("reading_s", "its reading, bit by bit")
            if a.get("check"):
                take("check_s", "the counts that check it")
        elif p["kind"] in _SEARCHED and not p["settings_from"]:
            take("search_s", "its receiver's search")
        if analysis == "ber" and engine == "statistical":
            take("walk_s", "one walk")
        elif analysis == "ber":
            if p["kind"] == "reference":
                take("walk_s", "the walk its sheet's noise is read from")
            take("td_s_per_msym", "the count", a["n_symbols"] / 1e6, " per million symbols")
        elif analysis == "sensitivity":
            take("td_s_per_msym", "the design point's count", p.get("design_symbols", _TD_DEFAULT_SYMBOLS) / 1e6, " per million symbols")
            take("sensitivity_s", "its sensitivity's counted trials")
        elif analysis == "tdecq":
            grid = p["samples_per_ui"] / _CPX_TDECQ_SAMPLES if "samples_per_ui" in p else 1.0
            take("tdecq_s", "TDECQ", grid, f" at {_CPX_TDECQ_SAMPLES} samples per UI" if "samples_per_ui" in p else "")
        elif analysis == "tdec":
            grid, per = p["samples_per_ui"] / TDEC_SAMPLES_PER_UI, f" at {TDEC_SAMPLES_PER_UI} samples per UI"
            take("tdec_s", "TDEC and the other rows", grid, per)
            if a["rin_test"]:
                take("rin_test_s", "RIN_OMA with the test's reflector at its phases", grid, per)
        elif analysis == "jitter_transfer" and engine == "statistical":
            take("jitter_transfer_s", "the loop's transfer")
        elif analysis == "jitter_transfer" and kind == "mrm":
            take("jitter_transfer_s_per_f", "the loop's transfer", len(a["f_hz"]), " per frequency")
        elif analysis == "jitter_tolerance" and engine == "statistical":
            n = len(a.get("f_hz") or ()) or _JTOL_DEFAULT_F
            take("jitter_tolerance_s_per_f", "the tolerance", n, " per frequency")
        else:
            return none
    except LookupError:
        return none
    terms.append((WORKER_S, f"the worker's own {WORKER_S:g} s"))
    basis = "the package's table of timings measured when this version was built: " + " + ".join(w for _, w in terms)
    return sum(s for s, _ in terms), basis + (f" ({'; '.join(dict.fromkeys(notes))})" if notes else "")


def estimate(queue, p: dict, record: dict):
    """The estimate of a planned job (module notes): measured on this machine first, then the package's table, else none.

    Returns
    -------
    Estimate
    """
    key = _key(p)
    rows = queue.measured(key)
    if rows:
        seconds = sorted(s for _, s in rows)[len(rows) // 2]
        return Estimate(seconds, f"measured on this machine: the median of the last {len(rows)} run(s) of this kind ({key}), kept in "
                                 "the workspace", key)
    seconds, basis = _table(p, record)
    if seconds is None:
        basis += "; none measured on this machine yet"
    return Estimate(seconds, basis, key)


# ------------------------------------------------------------------ the snippet, which the worker runs

def _tdecq_profile(ref) -> str:
    """The TDECQ profile a design's transmitter is judged against, as its builder names it."""
    from linkelf.system._designs import builder_of

    design = None if ref is None else builder_of(L.make_profile(None, ref)) if ref["family"] == "design" else None
    if design is None or not design.tdecq_profile:
        raise ToolError("tdecq runs on a design's transmitter whose profile names its TDECQ test")
    return design.tdecq_profile


def _tdec_profile(ref) -> str:
    """The TDEC profile a design's transmitter, and its receiver's sensitivity, are judged against, as its builder names it; empty
    where it names none."""
    from linkelf.system._designs import builder_of

    design = None if ref is None or ref["family"] != "design" else builder_of(L.make_profile(None, ref))
    return "" if design is None else design.tdec_profile


def _engine_line(engine: str) -> tuple[str, str]:
    if engine == "statistical":
        return "from linkelf.engines.statistical.engine import StatisticalEngine", "StatisticalEngine()"
    return "from linkelf.engines.timedomain import TimeDomainEngine", "TimeDomainEngine()"


def snippet_parts(ws, p: dict, record: dict, *, kept: str | None = None, over: str = "") -> tuple[list, list]:
    """``(imports, body)``: the lines of a planned job's snippet. ``kept`` is the expression that reads the link's record (default: its
    file's own path), ``over`` one that gives settings laid over those a job's ``settings_from`` gave (a sweep's value)."""
    kind, analysis, engine, a = p["kind"], p["analysis"], p["engine"], p["arguments"]
    fn = p["function"].rpartition(".")[2]
    imports = ["import json", "from pathlib import Path", "", "from linkelf.blocks import Link", "from linkelf.blocks.spec import decode"]
    eng_import, eng = _engine_line(engine)
    imports.append(eng_import)
    path = f"Path({str(ws.root / 'links' / (p['link'] + '.json'))!r})" if kept is None else kept
    body = [f"kept = json.loads({path}.read_text(encoding='ascii'))['record']",
            "link = Link.from_spec(kept['link'])"]
    ref = record["profile"]
    if ref is None:
        body.append("profile = None")
    elif ref["family"] == "sheet":
        imports.append("from linkelf.profiles import catalog_profile")
        body.append(f"profile = catalog_profile({ref['name']!r}, {ref['sheet']['path']!r}, values={ref['values']!r})")
    else:
        module, maker = _PROFILE[ref["name"]]
        imports.append(f"from {module} import {maker}")
        body.append(f"profile = {maker}(**{{k: decode(v) for k, v in kept['profile']['values'].items()}})")
    if p["settings_from"]:
        path = ws.root / "jobs" / p["settings_from"] / "settings.json"
        body.append(f"settings = decode(json.loads(Path({str(path)!r}).read_text(encoding='ascii')))")
        if over:
            body.append(f"settings = {{**settings, **{over}}}")
    after = []
    if fn == "run_sheet_link":                           # a sheet's link at its settings, with the sheet's own noise
        imports.append("from linkelf.system import configure")
        imports.append("from linkelf.system.sheet_run import run_sheet_link" + (", walk_sheet_link" if p.get("walk_ber") else ""))
        body.append("conf = configure(link, profile)")
        call = f"run_sheet_link(conf, {eng})"
        if engine == "time_domain":
            imports.append("from linkelf.core.types import Stimulus")
            call = (f"run_sheet_link(conf, {eng}, stimulus=Stimulus({a['pattern']!r}), n_symbols={a['n_symbols']!r}, seed={a['seed']!r}, "
                    f"mode={a['mode']!r})")
        elif p.get("walk_ber"):
            imports.append("from linkelf.system.link_analysis import walk_ber")
            after.append("ber = walk_ber(walk_sheet_link(conf))")
    elif fn == "run":                                    # a link of blocks, at its settings: the engine's own run
        imports.append("from linkelf.system import configure")
        body.append(f"conf = {'configure(link, profile)' if ref is not None else 'configure(link)'}")
        call = f"{eng}.run(conf)"
        if p.get("walk_ber"):
            imports += ["from linkelf.engines.statistical.walk import walk", "from linkelf.system.link_analysis import walk_ber"]
            after.append("ber = walk_ber(walk(conf))")
    elif fn == "run_system" and kind == "blocks":
        imports.append("from linkelf.system import configure, run_system")
        imports.append("from linkelf.core.types import Stimulus")
        conf = "configure(link, profile)" if ref is not None else "configure(link)"
        call = (f"run_system({conf}, {eng}, stimulus=Stimulus({a['pattern']!r}), n_symbols={a['n_symbols']!r}, "
                f"seed={a['seed']!r}, mode={a['mode']!r})")
    elif fn == "run_tdecq" and _builder(record).tdecq_setup is not None:             # an exploration's own test: no standard's fits it
        imports += ["from linkelf.system import run_tdecq", "from linkelf.system._designs import builder_of"]
        call = "run_tdecq(link, builder_of(profile).tdecq_setup(profile), tecq=False)"
    elif fn == "run_tdecq":
        imports.append("from linkelf.system import run_tdecq")
        call = f"run_tdecq(link, {_tdecq_profile(ref)!r})"
    elif fn == "run_tdec":
        name = _tdec_profile(ref)
        if not name:
            raise ToolError("tdec runs on a design's transmitter whose profile names its TDEC test")
        imports.append("from linkelf.system import " + ("rin_test_links, run_tdec" if a["rin_test"] else "run_tdec"))
        call = (f"run_tdec(link, {name!r}" + (f", seed={a['seed']!r}" if "seed" in a else "")
                + (", rin_links=rin_test_links(link, profile))" if a["rin_test"] else ")"))
    else:                                                # a design profile's link: the generic call, configured with its profile
        imports.append(f"from linkelf.system import configure, {fn}")
        body.append("conf = configure(link, profile)")
        kw = []
        if fn == "run_system":
            if p["settings_from"]:
                imports.append("from linkelf.engines.base import NoSearch")
                kw.append("optimizer=NoSearch(settings)")
        elif p["settings_from"]:
            kw.append("settings=settings")
        for k in ("n_symbols", "seed", "check"):
            if k in a:
                kw.append(f"{k}={a[k]!r}")
        if "f_hz" in a:
            kw.append(f"f_hz={a['f_hz']!r}")
        call = f"{fn}(conf, {eng}{''.join(', ' + k for k in kw)})"
        if analysis == "sensitivity" and _tdec_profile(ref):
            imports.append("from linkelf.system import judge_sensitivity")
            after.append(f"standing = judge_sensitivity(result, {_tdec_profile(ref)!r})")
    return imports, [*body, f"result = {call}", *after]


def snippet(ws, p: dict, record: dict, workers: int) -> str:
    """The Python that reruns the planned job without the server (module notes); it leaves its result in ``result``, and on a
    linear link run at its settings the walk's bit error ratio in ``ber``, after a sensitivity of a design that names a
    TDEC profile its standing against that profile's limit in ``standing``. ``workers`` is the queue's worker count, which
    no analysis's call takes today."""
    imports, body = snippet_parts(ws, p, record)
    return "\n".join([*imports, "", *body, ""])


# ------------------------------------------------------------------ the worker's side

def execute(ctx) -> None:
    """A package analysis in its worker (:class:`~linkelf.mcp_server.jobs.JobContext`): build the link again from the workspace
    (its files checked), run the job's snippet, then write the result (:mod:`~linkelf.mcp_server.results`) and draw its plots."""
    from linkelf.mcp_server import results

    rec = ctx.record
    p = rec["plan"]
    ws = ctx.workspace
    ctx.phase("building the link")
    entry = ws.get("links", p["link"])
    record = entry["record"]
    ws.checked_files(record["files"])
    code = rec["snippet"]
    ctx.phase(f"running {p['function']} in the {p['engine'].replace('_', '-')} engine")
    namespace: dict = {"__name__": "linkelf_mcp_job"}
    _, said = L.captured(exec, compile(code, f"<{rec['job']}>", "exec"), namespace)
    results.write(ctx, namespace["result"], said, record, namespace.get("link"), namespace.get("profile"), ber=namespace.get("ber"),
                  standing=namespace.get("standing"))


#: the analysis every ``run`` job is: the package's function its plan names, run by :func:`execute`
ANALYSIS = Analysis("package", "an analysis of the package on a kept link", execute)
