"""Configure: a profile reaches the blocks, through the link.

A profile is configuration and constraints. :func:`configure` combines profiles, resolves them through a
mapping table (:mod:`linkelf.system.table`), assigns what they give to copies of the blocks, places the declared noise,
settles the gain controls that are not Live, and builds the setting space. The result is a :class:`ConfiguredLink`: an
engine runs that and reads no profile. Nothing here runs anything, and nothing starts a search: the space is what one would
be allowed to try.

**Conflicts.** The block is the one place a setting acts, so a block built with a value other than the profile's is a
conflict, not a choice between the two. ``on_conflict="refuse"``, the default, reports it;
``on_conflict="replace"`` takes the profile's value and lists the change in :attr:`ConfigRecord.changes`. What a block is
built with and has no knob for, its structure, cannot be replaced, so a conflict there is always reported.

**Names.** A profile names parameters, never knobs: the table takes each name to its knob, so a value reaches a
block by one road, without exception. A dotted name that starts with a block of the link is refused, under either
``on_conflict``. To set a knob directly, a design or a test gives ``settings``, which is not a profile. Whatever acted on
nothing is listed in :attr:`ConfigRecord.unused`, so nothing is ignored in silence.

**Problems.** Every step runs even after another has failed, and :class:`ConfigureError` lists all they found. One
problem's message is the message of the step that found it.

**What the run still does.** Adaptation loops that are not Live are settled by the run, not here, and a run builds the
network sections after that, so that a setting held by a loop is what a section cascades.
"""

from __future__ import annotations

import dataclasses
import hashlib
from contextlib import contextmanager
from dataclasses import dataclass, field
from functools import reduce
from operator import attrgetter
from typing import Literal, Mapping, NamedTuple

import numpy as np

from linkelf.blocks.analog import Ctle
from linkelf.blocks.channel import PackagedChannel
from linkelf.blocks.gain import Vga
from linkelf.blocks.linear import AcCoupling, SlowCorner
from linkelf.blocks.link import Link, LinkError
from linkelf.blocks.network import Network, S2pNetwork, S4pNetwork, SeriesImpedance, TouchstoneNetwork
from linkelf.blocks.noise import PlacedNoise, place_noise
from linkelf.blocks.receiver import AdcQuantizer, DecisionFeedback, Sampler, SymbolFFE
from linkelf.blocks.transmitter import _SKIP_FRAMES, JitterDoubleCountWarning, PamTransmitter
from linkelf.core.noise.optical.laser import RinDoubleCountWarning, rin_from_xoma
from linkelf.core.signal.dsp.taps import ctle_qualification, tx_ffe_sweep
from linkelf.core.parameters import Parameters, reference_options
from linkelf.io.com_config import ConfigError
from linkelf.engines.adapters import GainControl
from linkelf.engines.base import EngineOptions
from linkelf.engines.space import Axis, ColumnAtLeast, Constraint, PairAllowed, SettingSpace, SumAtMost
from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.profiles.design import (ADC_CHAIN_NAMES, BANK_BLOCKS, SECTION_RULE_NAMES, TAP_LIMIT_NAMES, adc_chain_from_profile,
                                     bank_setting, check_bank_limits, check_profile_banks, ffe_anchor_from_profile, section_rules,
                                     tap_rules_from_profile)
from linkelf.profiles.standard import profile_record
from linkelf.system._designs import _devices
from linkelf.system.reference import channel_differences, package_scenarios, path_amplitudes, sheet_parameters
from linkelf.system.table import SHEET_BINDINGS, BindingTable, _listed
from linkelf.warn import _warn_outside

__all__ = ["ConfigRecord", "DeviceTableUse", "ConfiguredLink", "ConfigureError", "configure", "at_settings"]

#: what configure reads by name, whatever the table holds: what a run needs from a profile, and what describes it
_READ = frozenset(s.lower() for s in (
    "annex", "modulation", "standard", "noise", "noise_set", "noise_through", "link_spec", "n_levels", "ffe_anchor_tap", "impulse response truncation threshold",
    "N_bg", "N_bf", "N_f", *ADC_CHAIN_NAMES, *SECTION_RULE_NAMES, *TAP_LIMIT_NAMES, *(f"{b}_floating_banks" for b in BANK_BLOCKS),
    *(f"{b}_{k}" for b in BANK_BLOCKS for k in ("N_bg", "N_bf", "N_f"))))

#: read together as one chain and compared with the blocks by :func:`_check_adc_range`, not one by one
_JOINT = frozenset({"adc_full_scale_v", "adc_clip_backoff_db", "ac_coupled"})

#: the table's parts of a link that are a type of block on the through path
_ON_THROUGH = {"tx": PamTransmitter, "ctle": Ctle, "vga": Vga, "adc": AdcQuantizer, "sampler": Sampler}

#: the knobs of a search, by the names of the statistical engine's space
_TX, _CTLE, _SHELF, _OFFSET, _ANCHOR = ("tx.ffe_taps", "ctle.main.dc_gain_db", "ctle.shelf.dc_gain_db", "sampler.phase_samples",
                                        "sampler.anchor")

#: stands for no profile at all: a kind of neither sort leaves a section at its plain rules
_NO_PROFILE = Profile("", "none")


class ConfigureError(LinkError):
    """What stops a link being configured: every problem found, not the first.

    Parameters
    ----------
    causes : sequence of Exception
        What each step raised, in the order the steps ran.

    Attributes
    ----------
    causes : tuple of Exception
    problems : tuple of str
        Their texts, each once. The text of a single problem is the whole message.

    Examples
    --------
    >>> print(ConfigureError([LinkError("the ADC is wrong")]))
    the ADC is wrong
    >>> print(ConfigureError([LinkError("the ADC is wrong"), ValueError("so is the VGA")]))
    link cannot be configured:
      - the ADC is wrong
      - so is the VGA
    """

    def __init__(self, causes):
        self.causes = tuple(causes)
        self.problems = tuple(dict.fromkeys(str(e) for e in self.causes))
        super().__init__(self.causes)

    def __str__(self) -> str:
        if len(self.problems) == 1:
            return self.problems[0]
        return "link cannot be configured:\n  - " + "\n  - ".join(self.problems)


class DeviceTableUse(NamedTuple):
    """A device table a design's circuit read, as a run's record names it.

    Attributes
    ----------
    block : str
        The circuit: ``"ctle"``, ``"tia"`` or ``"driver"``.
    side : str
        ``"tx"`` or ``"rx"``: the die it sits on.
    table : str
        The table's name (:class:`~linkelf.devices.DeviceTable`).
    digest : str
        Its digest (:meth:`DeviceTable.digest <linkelf.devices.DeviceTable.digest>`): two runs that read the same figures name the
        same digest.
    named_by : str
        The profile's row that named it and what it holds (``"rx_device_table = example_finfet"``), or ``"the design's own rows"``
        where none is named.
    temperature_k : float
        The circuit's temperature, K: the design's row, else the table's provenance, else 300 K.
    provenance : tuple of (str, object)
        The table's provenance block (where its figures were read), as pairs; empty where it has none.
    """

    block: str
    side: str
    table: str
    digest: str
    named_by: str
    temperature_k: float
    provenance: tuple = ()


@dataclass(frozen=True)
class ConfigRecord:
    """What a run records of how its link was configured. An engine copies this and decides nothing from it.

    Attributes
    ----------
    names : tuple of str
        The profile's name, combined profiles as ``"standard+design"``. Empty with no profile.
    annex : str
        The annex whose procedures the profile names; ``""`` when it names none.
    methods : tuple of (str, str)
        (procedure, method), the annex's or the profile's choice.
    overrides : tuple of str
        One line per procedure override.
    noise_set : str
        ``"standard"``, ``"physical"``, or ``""`` when the profile names none.
    changes : tuple of str
        What changed the blocks, one line each: a knob set directly, a value replaced, the noise placed.
    unused : tuple of str
        Parameters and limits that acted on nothing: no binding, no block to take it, or a role with nothing to do here.
    digest : str
        Of the resolved settings, the paths, the engine options and the setting space.
    device_tables : tuple of DeviceTableUse
        Each device table a design's circuits read where they are built, with its digest and provenance; empty for
        a profile that names none (a standard, a sheet, a design at its system level).
    """

    names: tuple[str, ...] = ()
    annex: str = ""
    methods: tuple[tuple[str, str], ...] = ()
    overrides: tuple[str, ...] = ()
    noise_set: str = ""
    changes: tuple[str, ...] = ()
    unused: tuple[str, ...] = ()
    digest: str = ""
    device_tables: tuple = ()


@dataclass(frozen=True)
class ConfiguredLink:
    """A link with its settings resolved: what an engine runs.

    Attributes
    ----------
    link : Link
        The blocks carry the settings. Its ``edits`` are those of the link given: what configure does is not an edit.
    space : SettingSpace or None
        What an optimizer may do with the settings, inside the profiles' limits. None: they list nothing to vary.
    engine : EngineOptions
        Resolved numbers and named methods, with no profile in them.
    reference_options : mapping
        A sheet's options for its reference search, kept as data, when a whole sheet configures a link with a channel. Empty: there is
        no sheet to run.
    record : ConfigRecord
    placed : PlacedNoise, optional
        What the noise placement did, which a run reports. None: no noise was declared.
    settled : mapping
        What was settled here, which a run reports: {gain control's name: {"mode", "vga", "gain_db", "rule"}}.
    profile : Profile, optional
        The profiles given, combined: what :func:`~linkelf.system.lower.lower` reads of a sheet that no block holds.
        A run of a link reads none of it.
    """

    link: Link
    space: SettingSpace | None
    engine: EngineOptions
    reference_options: Mapping[str, object]
    record: ConfigRecord
    placed: PlacedNoise | None = None
    settled: Mapping[str, dict] = field(default_factory=dict)
    profile: Profile | None = None


def _same(a, b) -> bool:
    """Whether two settings are one: numbers as the ADC's range has always been compared, anything else exactly."""
    if a is None or b is None:
        return a is b
    x, y = np.asarray(a), np.asarray(b)
    if x.shape != y.shape:
        return False
    if x.dtype.kind in "biuf" and y.dtype.kind in "biuf":
        return bool(np.all(np.isclose(x, y)))
    return bool(np.all(x == y))


def _text(value) -> str:
    if isinstance(value, (float, np.floating, np.integer)) or type(value) is int:
        return f"{value:g}"
    return np.array2string(value, threshold=8) if isinstance(value, np.ndarray) else repr(value)


def _token(value) -> str:
    """A setting as text that identifies it and holds no memory address."""
    if isinstance(value, np.ndarray):
        if value.dtype == object:
            return _token(value.tolist())
        return f"{value.dtype}{value.shape}{hashlib.sha256(np.ascontiguousarray(value).tobytes()).hexdigest()}"
    if isinstance(value, np.generic):
        return repr(value.item())
    if isinstance(value, (tuple, list)):
        return "(" + ",".join(_token(v) for v in value) + ")"
    if isinstance(value, dict):
        return "{" + ",".join(f"{k}:{_token(v)}" for k, v in sorted(value.items(), key=lambda kv: str(kv[0]))) + "}"
    if dataclasses.is_dataclass(value) and not isinstance(value, type):
        return type(value).__name__ + _token({f.name: getattr(value, f.name) for f in dataclasses.fields(value)})
    return repr(value) if value is None or isinstance(value, (bool, int, float, str)) else type(value).__name__


def _digest(link: Link, options: EngineOptions, space) -> str:
    state = [[(n, type(el).__name__, _token(dict(el.settings()))) for n, el in sorted({**link.blocks, **link.adapters}.items())], link.through,
             [dataclasses.astuple(a) for a in link.aggressors], [dataclasses.astuple(r) for r in link.routes], options,
             None if space is None else space.digest()]
    if link.feeds:                                                  # side chains, and the components configure chose
        state += [sorted(link.feeds.items()), [(n, el.polarizations) for n, el in sorted(link.blocks.items()) if _makes_light(el)]]
    if link.feed_symbols:                                           # whose symbols a side chain carries
        state += [sorted(link.feed_symbols.items())]
    return hashlib.sha256(_token(state).encode()).hexdigest()[:16]


def _makes_light(block) -> bool:
    """A block that makes an optical field, whose polarization components configure chooses: a laser, an EML."""
    return block.output_domain == "field" and "polarizations" in getattr(block, "__dataclass_fields__", {})


def _polarizations(job: "_Job") -> None:
    """One or two polarization components for the whole link: two when one of its blocks is polarization-dependent
    or a source of light was built with two, one otherwise. A source built with one in a link that needs two is refused."""
    sources = {n: el for n, el in job.link.blocks.items() if _makes_light(el)}
    if not sources:
        return
    dependent = sorted(n for n, el in job.link.blocks.items() if el.polarization_dependent)
    asked = {n: el.polarizations for n, el in sources.items() if el.polarizations is not None}
    want = 2 if dependent or 2 in asked.values() else 1
    for n, k in asked.items():
        if k != want:
            job.problem(LinkError(f"{n!r} is built with one polarization component, and {', '.join(map(repr, dependent))} "
                                  f"{'is' if len(dependent) == 1 else 'are'} polarization-dependent: the link carries two"))
    for n, el in sources.items():
        if el.polarizations is None:
            job.with_block(n, dataclasses.replace(el, polarizations=want))
    why = f"{', '.join(map(repr, dependent))} polarization-dependent" if dependent else "no block polarization-dependent"
    job.changes.append(f"polarization: {want} component{'s' if want == 2 else ''} for the link ({why})")


class _Job:
    """A configuration under way: the link so far, what changed it, what stopped it."""

    def __init__(self, link: Link, on_conflict: str):
        self.link, self.on_conflict = link, on_conflict
        self.problems, self.changes, self.used = [], [], set()

    def problem(self, error: Exception) -> None:
        self.problems.append(error)

    @contextmanager
    def step(self):
        """Run on after a step fails, keeping what it raised."""
        try:
            yield
        except (ValueError, NotImplementedError) as e:
            self.problem(e)

    def with_block(self, name: str, block) -> None:
        blocks = {**self.link.blocks, name: block}
        self.link = dataclasses.replace(self.link, blocks=blocks, aggressors=list(self.link.aggressors), routes=list(self.link.routes))

    def set_knob(self, name: str, knob: str, value, why: str) -> None:
        """A knob of a block, listed. No edit of the link: this is the configuration of it."""
        el = self.link.blocks[name]
        old = getattr(el, knob, None)
        if knob in el.knobs() and _same(old, value):
            return
        self.with_block(name, el.with_settings(**{knob: value}))
        self.changes.append(f"{name}.{knob}: {_text(old)} to {_text(value)} ({why})")

    def conflict(self, name: str, knob: str, value, why: str, error: Exception) -> None:
        """A profile's value against a block's: reported, or replaced where the block has a knob for it."""
        if self.on_conflict == "replace" and knob in self.link.blocks[name].knobs():
            with self.step():
                self.set_knob(name, knob, value, why)
        else:
            self.problem(error)


def _settle_gain_controls(job: _Job) -> dict:
    """Settle every gain control that is not Live: it has no feedback, so no route is left.

    Returns what was settled ({control name: {"mode", "vga", "gain_db", "rule"}})."""
    link = job.link
    blocks, routes, settled = dict(link.blocks), list(link.routes), {}
    routed = set()
    for r in link.routes:
        with job.step():
            gc = link.adapters.get(r.source)
            if r.setting != "gain" or not isinstance(gc, GainControl):
                continue
            routed.add(r.source)
            vga = blocks.get(r.target)
            if not isinstance(vga, Vga):
                raise LinkError(f"gain route target {r.target!r} is not a Vga")
            if gc.mode == "live":
                continue
            routes.remove(r)
            changes = {"gain_input": False}
            if gc.mode == "fixed":
                if vga.bypass:
                    raise LinkError(f"{r.source!r} is Fixed but its VGA {r.target!r} is bypassed")
                changes["gain_db"] = gc.fixed_gain_db(vga)
            blocks[r.target] = dataclasses.replace(vga, **changes)
            settled[r.source] = {"mode": gc.mode, "vga": r.target, "gain_db": blocks[r.target].setting.gain_db,
                                 "rule": gc.rule}
    for n, el in link.adapters.items():
        if isinstance(el, GainControl) and n not in routed and el.mode != "off":
            job.problem(LinkError(f"gain control {n!r} has no route to a VGA: link.add_route({n!r}, vga, 'gain', latency_ui)"))
    if settled:
        job.link = dataclasses.replace(link, blocks=blocks, aggressors=list(link.aggressors), routes=routes)
    return settled


def _check_adc_range(job: _Job, profile: Profile) -> None:
    """A profile's ``adc_full_scale_v``, ``adc_clip_backoff_db`` and given ``vga_gain_db`` are the circuit's:
    an ADC or a VGA built with other values is a conflict, not a silent choice between the two."""
    try:
        chain = adc_chain_from_profile(profile)
    except ProfileConflict as e:
        job.problem(LinkError(str(e)))
        return
    if chain is None or chain.full_scale_v is None:
        return
    for n, el in job.link.blocks.items():
        if isinstance(el, AdcQuantizer) and el.adc is not None:
            if not np.isclose(el.full_scale_v, chain.full_scale_v):
                job.conflict(n, "full_scale_v", chain.full_scale_v, "adc_full_scale_v", LinkError(
                    f"ADC {n!r} has full scale {el.full_scale_v:g} V, the profile {chain.full_scale_v:g} V"))
            if not np.isclose(el.clip_backoff_db, chain.clip_backoff_db):
                job.conflict(n, "clip_backoff_db", chain.clip_backoff_db, "adc_clip_backoff_db", LinkError(
                    f"ADC {n!r} has clip backoff {el.clip_backoff_db:g} dB, the profile {chain.clip_backoff_db:g} dB"))
        if (isinstance(el, Vga) and not chain.solved and not el.gain_input and not el.bypass
                and not np.isclose(el.setting.gain_db, chain.gain_db)):
            job.conflict(n, "gain_db", chain.gain_db, "vga_gain_db", LinkError(
                f"VGA {n!r} is at {el.setting.gain_db:g} dB, the profile gives {chain.gain_db:g} dB"))


def _levels_act(block) -> bool:
    """Whether a block's ``n_levels`` acts: a transmitter's, a clock recovery's and a mapper's always; a driver's only where it takes
    the symbols (``kind="symbols"``; behind a transmitter it takes a waveform and reads none); a precoder's and a decoder's only when
    enabled; none of a bypassed block."""
    from linkelf.blocks.analog import TxDriver
    from linkelf.blocks.receiver import RxPrecodingDecoder
    from linkelf.blocks.tx_dsp import TxPrecoder

    if getattr(block, "n_levels", None) is None or getattr(block, "bypass", False):
        return False
    if isinstance(block, TxDriver):
        return block.kind == "symbols"
    if isinstance(block, (TxPrecoder, RxPrecodingDecoder)):
        return bool(block.enabled)
    return True


def _level_disagreements(link: Link) -> list[str]:
    """Where a link's blocks disagree on the number of levels: each block whose ``n_levels`` acts (a transmitter, a driver of symbols,
    a clock recovery, an enabled precoder or decoder; :func:`_levels_act`) against the others of its lane.

    A lane is the through path with every clock recovery of the link (a loop sits on no path and decides the through path's
    symbols), and each crosstalk path by itself: an aggressor's own blocks agree with its own transmitter, which may send another
    modulation than the victim's.

    Parameters
    ----------
    link : Link

    Returns
    -------
    list of str
        One line per lane whose blocks disagree, naming each block's ``n_levels``; empty when they agree.

    Examples
    --------
    >>> from linkelf.blocks import DigitalCdr, Link, PamTransmitter, Sampler, TxDriver
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> link = Link.chain(PamTransmitter("tx", tb, n_levels=2), TxDriver("drv", tb, bandwidth_hz=2e10, kind="waveform"),
    ...                   Sampler("smp", tb, phase_samples=4.0))
    >>> _level_disagreements(link)                        # a driver of a waveform reads no levels
    []
    >>> link.blocks["cdr"] = DigitalCdr("cdr", tb, kp=0.01)
    >>> _level_disagreements(link)
    ['the through path: tx 2, cdr 4']
    """
    from linkelf.blocks.clock import ClockRecovery

    lanes = [("the through path", [*link.through, *(n for n, b in link.blocks.items() if isinstance(b, ClockRecovery))])]
    lanes += [(f"crosstalk path {a.name}", list(a.blocks)) for a in link.aggressors]
    out = []
    for where, names in lanes:
        held = {n: int(link.blocks[n].n_levels) for n in dict.fromkeys(names) if _levels_act(link.blocks[n])}
        if len(set(held.values())) > 1:
            out.append(f"{where}: " + ", ".join(f"{n} {v}" for n, v in held.items()))
    return out


def _check_levels(job: _Job) -> None:
    """The blocks of a lane send and decide one modulation: a transmitter of two levels with a clock recovery or a
    driver left at the default of four is refused, whatever ``on_conflict`` says, since nothing replaces a block's structure."""
    for line in _level_disagreements(job.link):
        job.problem(LinkError(f"blocks disagree on n_levels on {line}: give every block of a lane the number of levels its transmitter "
                              "sends"))


def _check_banks(job: _Job, profile: Profile) -> None:
    """A profile's bank settings and limits are the circuit's. It selects nothing: a block on the through
    path built with other banks is a conflict, and a block outside the limits is refused, whatever ``on_conflict`` says."""
    with job.step():
        check_profile_banks(profile)
    for n, el in job.link.blocks.items():
        if isinstance(el, PamTransmitter):
            block, cursor = "tx_ffe", None
        elif isinstance(el, SymbolFFE):
            block, cursor = "rx_ffe", int(el.cursor)
        elif isinstance(el, DecisionFeedback):
            block, cursor = "dfe", None
        else:
            continue
        with job.step():
            want = bank_setting(profile, block)
            differs = want is not None and want != el.floating_banks and n in job.link.through
            if differs and job.on_conflict == "replace":
                job.set_knob(n, "floating_banks", want, f"{block}_floating_banks")
                el, differs = job.link.blocks[n], False
            check_bank_limits(profile, block, el.floating_banks, cursor=cursor)
            if differs:
                raise ProfileConflict(f"{n!r} holds floating banks {el.floating_banks}, the profile {profile.name} gives {want}")


def link_parts(link: Link, part: str) -> list[str]:
    """The blocks of a link that a table calls ``part``."""
    if part in ("tx_fext", "tx_next"):
        return [a.blocks[0] for a in link.aggressors
                if a.kind == part[3:] and isinstance(link.blocks.get(a.blocks[0]), PamTransmitter)]
    if part == "section":                                          # the sections that stand on the link already
        return [n for n, b in link.blocks.items() if isinstance(b, PackagedChannel)]
    kind = _ON_THROUGH.get(part)
    return [] if kind is None else [n for n in link.through if isinstance(link.blocks.get(n), kind)]


def _bind(job: _Job, profile: Profile, table: BindingTable) -> None:
    """What the table says is a value of a block, against that block."""
    bindings = {b.parameter.lower(): b for b in table}
    for name, parameter in profile.parameters.items():
        b = bindings.get(name.lower())
        if b is None or b.role not in ("value", "structure") or b.parameter in _JOINT:
            continue
        part, _, path = b.target.partition(".")
        with job.step():
            want = parameter.value if b.to_block is None else b.to_block(parameter.value)
            for n in link_parts(job.link, part):
                try:
                    have = attrgetter(path)(job.link.blocks[n])
                except AttributeError:                                     # a block of this kind does not hold it yet
                    continue
                job.used.add(name)
                if not _same(have, want):
                    error = LinkError(f"{n}.{path} is {_text(have)}, the profile gives {_text(want)} ({name})")
                    if b.role == "structure":
                        job.problem(error)
                    else:
                        job.conflict(n, path, want, name, error)


def _check_channels(job: _Job, profile: Profile, table: BindingTable) -> Parameters | None:
    """Each :class:`~linkelf.blocks.channel.PackagedChannel` against the sheet of a profile that holds one, and the transmitters' amplitudes
    of its package case. A profile that is not a whole sheet says nothing of a channel, so its names stay as they are.

    Returns the sheet's parameters, None when a link has no such sheet."""
    channels = {n: b for n, b in job.link.blocks.items() if isinstance(b, PackagedChannel)}
    rows = {b.parameter.lower() for b in table if b.role == "channel"}
    if not channels or not rows:
        return None
    try:
        par = sheet_parameters(profile)
    except ConfigError:
        return None
    amplitudes = {b.parameter.lower() for b in table if b.target.endswith(".amplitude_v")}
    job.used |= {n for n in profile.parameters if n.rpartition("/")[2].lower() in rows | amplitudes}
    for n, block in channels.items():
        with job.step():
            differs = channel_differences(block, par)
            if differs:
                raise LinkError(f"{n} is not the channel of the profile's sheet: {', '.join(differs)}")
    row = next((b.package_case for b in channels.values() if b.kind == "thru"), None)
    want = {} if row is None else path_amplitudes(par, row)
    paths = [("thru", job.link.through[0]), *((a.kind, a.blocks[0]) for a in job.link.aggressors)]
    for kind, n in paths:
        tx = job.link.blocks[n]
        if isinstance(tx, PamTransmitter) and kind in want and not _same(tx.amplitude_v, want[kind]):
            job.conflict(n, "amplitude_v", want[kind], f"the amplitude of package case {row}",
                         LinkError(f"{n}.amplitude_v is {_text(tx.amplitude_v)}, the sheet's package case {row} gives {_text(want[kind])}"))
    return par


#: a sheet's transmitter jitter (Table 93A-1) and the transmitter field that holds it on the sheet's link
_SHEET_JITTER_FIELDS = (("sigma_RJ", "jitter_rj_ui"), ("A_DD", "jitter_dd_ui"))


def _sheet_jitter_held(job: _Job, profile: Profile) -> None:
    """Mark used a profile's ``sigma_RJ`` and ``A_DD`` (a sheet's transmitter jitter, Table 93A-1) that the through path's transmitter
    holds at the profile's value (a sheet's link carries them on its transmitter,
    :func:`~linkelf.system.reference.reference_link`), so they reach a block and leave the record's ``unused``. A transmitter that
    holds another value leaves the profile's out, and a run of the link says so (JitterNotTakenWarning)."""
    tx = next((job.link.blocks[n] for n in job.link.through if isinstance(job.link.blocks[n], PamTransmitter)), None)
    if tx is None:
        return
    given = {n.lower(): n for n in profile.parameters}
    for name, held in _SHEET_JITTER_FIELDS:
        n = given.get(name.lower())
        if n is None:
            continue
        value = np.ravel(np.asarray(profile.parameters[n].value if profile.parameters[n].value is not None else 0.0, dtype=object))
        try:
            value = float(value[0]) if value.size == 1 else None
        except (TypeError, ValueError):
            value = None
        if value is None:
            continue
        if _same(float(getattr(tx, held)), value):
            job.used.add(n)


def _measured(link: Link) -> list[str]:
    """The networks of the through path that can hold a capacitor nothing shows."""
    return [n for n in link.through if isinstance(link.blocks[n], (TouchstoneNetwork, S2pNetwork, S4pNetwork, PackagedChannel))]


def _caps(link: Link) -> dict:
    """The capacitors a link shows, ``ac_cap`` by name: each states AC coupling with its value."""
    return {n: AcCoupling(b.c_f, 2 * b.z0_ohm) for n in link.through for b in (link.blocks[n],)
            if isinstance(b, SeriesImpedance) and b.per_leg and b.c_f is not None and np.isfinite(b.c_f)}


def _after_section(link: Link, name: str) -> str:
    """The last block of the run of networks ``name`` stands in: a corner goes after it, not inside the section."""
    through = list(link.through)
    k = through.index(name)
    while k + 1 < len(through) and isinstance(link.blocks[through[k + 1]], Network):
        k += 1
    return through[k]


def _ac_coupling(job: _Job, profile: Profile, table: BindingTable) -> None:
    """AC coupling is stated, never detected: by an ``ac_cap`` with its value, or by ``ac_coupled``, here from a profile. The
    default says nothing, and behaves as off. An off beside a capacitor the link shows is a conflict. What is stated gets its slow corner."""
    b = next((r for r in table if r.parameter == "ac_coupled"), None)
    parameter = next((p for k, p in profile.parameters.items() if k.lower() == "ac_coupled"), None)
    stated = None
    if b is not None and parameter is not None:
        with job.step():
            stated = b.to_block(parameter.value)
            job.used.add(parameter.name)
    for n in _measured(job.link):
        block = job.link.blocks[n]
        if stated is not None and getattr(block, "ac_coupled", None) is None and hasattr(block, "ac_coupled"):
            with job.step():
                job.set_knob(n, "ac_coupled", stated, "ac_coupled")
    caps = _caps(job.link)
    corners = dict(caps)
    for n in _measured(job.link):
        held = getattr(job.link.blocks[n], "ac_coupled", stated)
        if held is False and caps:
            job.problem(LinkError(f"{n} says it is not AC coupled, and the link holds {', '.join(caps)}"))
        elif isinstance(held, AcCoupling):
            corners[n] = held
    for n, coupling in corners.items():
        with job.step():
            corner = SlowCorner(f"{n}_corner", coupling, job.link.blocks[n].timebase if hasattr(job.link.blocks[n], "timebase") else _timebase(job.link))
            job.link = job.link.insert(corner, after=_after_section(job.link, n))
            job.changes.append(f"{n}: AC coupling's corner at {coupling.corner_hz:g} Hz")


def _timebase(link: Link):
    return next(b.timebase for b in link.blocks.values() if getattr(b, "timebase", None) is not None)


def _lists(profile: Profile, name: str) -> bool:
    """Whether a profile lists anything under a sheet's name, in any case."""
    return any(k.lower() == name.lower() and _listed(p.value) is not None for k, p in profile.parameters.items())


def _qualified(listed: dict):
    """The CTLE gain pairs a sheet qualifies, {(shelf gain, main gain): allowed}. The rule is the search's own, from the shared core."""
    qual = np.atleast_2d(ctle_qualification("CL120d", listed["g_DC"], listed["g_DC_HP"], listed.get("G_Qual"), listed.get("G2_Qual")))
    return {(float(lf), float(g)): qual[j, i] != 0 for j, lf in enumerate(listed["g_DC_HP"]) for i, g in enumerate(listed["g_DC"])}


def _space(job: _Job, profile: Profile, table: BindingTable) -> SettingSpace | None:
    """What a search may try, from the table's axes and constraints, inside the profile's limits. None: it lists nothing.

    The Tx FFE is many parameters and one knob, whose rows have the cursor the other taps leave, and the transmitters of the
    far-end aggressors move with it. A sampling offset counts from an instant solved per row. The receiver's taps are not in
    the table yet, so they are no axes here."""
    bindings = {b.parameter.lower(): b for b in table if b.role in ("axis", "constraint")}
    listed, names = {}, {}
    for name, parameter in profile.parameters.items():
        b = bindings.get(name.lower())
        value = None if b is None else parameter.value if b.to_block is None else b.to_block(parameter.value)
        if value is not None:
            listed[b.parameter], names[b.parameter] = value, name
    taps = {int(k[2:-1]): v for k, v in listed.items() if k.startswith("c(") and k != "c(0)"}
    axes, constraints, taken = [], [], set()
    n_pre = 0
    if taps:
        n_pre, n_post = max(0, -min(taps)), max(0, max(taps))
        sweep = tx_ffe_sweep([taps.get(-k, 0.0) for k in range(n_pre, 0, -1)], [taps.get(k, 0.0) for k in range(1, n_post + 1)])
        rows = np.atleast_2d(sweep.taps)
        cursor = sweep.cursor_column
        rows = np.pad(rows, ((0, 0), (n_pre - cursor, n_post - (rows.shape[1] - cursor - 1))))
        columns = tuple("" if k == n_pre else f"c({k - n_pre})" for k in range(rows.shape[1]))
        axes.append(Axis(_TX, values=rows, tied=("tx_fext.ffe_taps",), columns=columns))
        taken |= {f"c({k})" for k in taps}
    if "g_DC" in listed:
        axes.append(Axis(_CTLE, values=listed["g_DC"], source="g_DC"))
        taken.add("g_DC")
    if "g_DC_HP" in listed and not _lists(profile, "f_HP_Z"):               # with f_HP_Z the shelf follows the main gain
        axes.append(Axis(_SHELF, values=listed["g_DC_HP"], source="g_DC_HP"))
        taken.add("g_DC_HP")
    if "sample_adjustment" in listed:
        axes += [Axis(_ANCHOR, solved_by="instant", source="ts_anchor"),
                 Axis(_OFFSET, values=listed["sample_adjustment"], relative_to=_ANCHOR, source="sample_adjustment", fixed=True)]
        taken.add("sample_adjustment")
    if not axes:
        return None
    if "c(0)" in listed and taps:
        c0_min = float(listed["c(0)"])
        constraints.append(Constraint("c(0)", (_TX,), ColumnAtLeast(_TX, n_pre, c0_min), "c(0)", values={"c(0)": listed["c(0)"]}))
        taken.add("c(0)")
    if {"g_DC", "g_DC_HP"} <= taken and {"G_Qual", "G2_Qual"} & set(listed):
        bands = _qualified(listed)
        constraints.append(Constraint("G_Qual", (_CTLE, _SHELF), PairAllowed(_SHELF, _CTLE, bands), "G_Qual, G2_Qual",
                                      values={k: listed[k] for k in ("G_Qual", "G2_Qual") if k in listed}))
        taken |= {"G_Qual", "G2_Qual"} & set(listed)
    if "GDC_MIN" in listed and "g_DC" in taken:
        gdc_min, gains = float(listed["GDC_MIN"]), (_CTLE, _SHELF) if "g_DC_HP" in taken else (_CTLE,)
        if gdc_min != 0:
            constraints.append(Constraint("GDC_MIN", gains, SumAtMost(gains, gdc_min), "GDC_MIN", after_apply=True,
                                          values={"GDC_MIN": listed["GDC_MIN"]}))
        taken.add("GDC_MIN")
    job.used |= {names[k] for k in taken}
    applies = {n.lower() for a in axes for n in (a.source, a.knob, *a.columns) if n}
    job.used |= {n for n in profile.limits if n.lower() in applies}
    return SettingSpace(tuple(axes), tuple(constraints)).narrow(dict(profile.limits))


def configure(link: Link, *profiles: Profile, table: BindingTable = SHEET_BINDINGS, settings: Mapping[str, object] | None = None,
              on_conflict: Literal["refuse", "replace"] = "refuse", noise=None, noise_options: Mapping | None = None) -> ConfiguredLink:
    """A link with profiles resolved into its blocks, ready for an engine.

    Parameters
    ----------
    link : Link
        Not changed: the blocks that change are copies, under the same names.
    *profiles : Profile
        Combined from left to right (:meth:`Profile.apply <linkelf.profiles.base.Profile.apply>`). None: the link as built.
    table : tuple of Binding, default :data:`~linkelf.system.table.SHEET_BINDINGS`
        Where parameters go. With an empty table only what a run reads by name counts: the ADC's range and the VGA,
        floating banks and tap limits, a section's truncation,
        ``n_levels``, the noise.
    settings : mapping, optional
        Keys ``"block.knob"``, applied first, as :meth:`Link.with_settings <linkelf.blocks.link.Link.with_settings>` does,
        so a bypass among them is an edit of the link. This is how a design or a test sets a knob directly. A profile is then
        compared with the blocks as they stand, so a setting it contradicts is a conflict.
    on_conflict : {"refuse", "replace"}, default "refuse"
        What a block built with another value than the profile's gets: refused, or replaced and listed.
    noise : NoiseSet or sequence of NoiseDeclaration, optional
        Noise to place (:func:`~linkelf.blocks.noise.place_noise`). Default: the profile's ``noise`` parameter.
    noise_options : mapping, optional
        Keywords of :func:`~linkelf.blocks.noise.place_noise`. Where it gives no ``transfers``, a profile's ``noise_through`` (block
        names, such as a photoreceiver's ``("tia",)``) gives them: noise declared at those blocks' inputs is placed through their
        transfer curves (a TIA's input-referred current noise through its transimpedance). Where it gives no ``section_rules``,
        the profile's (:func:`linkelf.profiles.design.section_rules`), so a measured TIA's input noise is referred through its
        section as the run cascades it.

    Returns
    -------
    ConfiguredLink

    Raises
    ------
    ConfigureError
        Everything found, at once. Its ``causes`` hold what each step raised. Among them, under either ``on_conflict``, a lane whose
        blocks disagree on the number of levels: a transmitter, a driver that takes the symbols, a clock recovery, or
        an enabled precoder or precoding decoder whose ``n_levels`` is not the others' on the through path with the link's clock
        recoveries, or on one crosstalk path.
    ValueError
        ``on_conflict`` is neither choice.

    Warns
    -----
    JitterDoubleCountWarning
        The through path's transmitter and sampler hold the same jitter: the same timing source, the same duty-cycle distortion or
        bounded jitter, or the same pair of lumped figures (:func:`~linkelf.core.noise.jitter.shared_between_clocks`):
        both are applied, so if it is one clock's jitter it is counted twice. A warning only: nothing is refused or changed.
    RinDoubleCountWarning
        A profile's laser RIN (a parameter whose name ends in ``rin_db_per_hz``) is marked as taken from a RIN_xOMA figure
        (:func:`~linkelf.core.noise.optical.laser.rin_from_xoma`: its source names the figure) and the link holds a
        :class:`~linkelf.blocks.optical.Reflections` block: the figure was measured with a return loss, so the reflection's noise
        may be counted twice. A warning only.

    Notes
    -----
    In order: the settings, route latencies, the polarization components of an optical link (two
    when a block is polarization-dependent, set on its sources of light), noise placement, gain controls that are not Live,
    the ADC's range, floating banks, the lanes' numbers of levels, whether noise landed inside a
    section, the table's values, a channel against its sheet, the setting space. A block's
    name never changes and no block is added except the noise adders of a placement, so a run's seeded streams are those of
    the link and its noise. No step starts a search.

    Examples
    --------
    >>> from linkelf.blocks import AdcQuantizer, Link, PamTransmitter, Sampler
    >>> from linkelf.core.types import TimeBase
    >>> from linkelf.profiles.design import design_profile
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
    >>> link = Link.chain(PamTransmitter("tx", tb), Sampler("smp", tb, phase_samples=4.0), AdcQuantizer("adc", tb, 6, full_scale_v=0.5))

    ``settings`` sets a knob, and what acted on nothing is listed:

    >>> conf = configure(link, design_profile("rx-a", values={"adc_full_scale_v": 0.5, "datasheet": "B"}), settings={"adc.n_bits": 5})
    >>> conf.link.blocks["adc"].n_bits, link.blocks["adc"].n_bits
    (5, 6)
    >>> conf.record.changes, conf.record.unused
    (('adc.n_bits: 6 to 5 (settings)',), ('datasheet',))

    A profile names parameters, never knobs:

    >>> configure(link, design_profile("rx-c", values={"adc.n_bits": 5}))
    Traceback (most recent call last):
    linkelf.system.config.ConfigureError: 'adc.n_bits': a profile names parameters, not knobs; give a knob to configure(settings=...)

    A value that differs from the block's is a conflict:

    >>> configure(link, design_profile("rx-b", values={"adc_full_scale_v": 0.4}))
    Traceback (most recent call last):
    linkelf.system.config.ConfigureError: ADC 'adc' has full scale 0.5 V, the profile 0.4 V
    >>> configure(link, design_profile("rx-b", values={"adc_full_scale_v": 0.4}), on_conflict="replace").record.changes
    ('adc.full_scale_v: 0.5 to 0.4 (adc_full_scale_v)',)
    """
    if on_conflict not in ("refuse", "replace"):
        raise ValueError(f'on_conflict must be "refuse" or "replace", not {on_conflict!r}')
    try:
        profile = reduce(Profile.apply, profiles) if profiles else _NO_PROFILE
    except ProfileConflict as e:
        raise ConfigureError((e,)) from e
    job = _Job(link, on_conflict)
    for key, value in (settings or {}).items():
        with job.step():
            block, _, knob = key.rpartition(".")
            old = getattr(job.link.adapters.get(block, job.link.blocks.get(block)), knob, None)
            job.link = job.link.with_settings({key: value})
            job.changes.append(f"{key}: {_text(old)} to {_text(value)} (settings)")
    _refuse_knob_names(job, profile)
    return _resolved(job, profile, table, noise, noise_options, named=bool(profiles))


def _jitter_replaced(link: Link, placed: PlacedNoise) -> list:
    """What a placement's declared jitter replaced at each clock, as lines of
    :attr:`ConfigRecord.changes`: a random or dual-Dirac figure the block held that the declared one replaced, and each mechanism
    of its ``jitter_extra`` replaced by a declared one of its kind (those of other kinds stay). A figure replaced by the same value
    (a builder that built what it declares) is not a change and is not listed."""
    out = []
    for name, fields in placed.fields.items():
        before, after = link.blocks.get(name), placed.link.blocks.get(name)
        if before is None or after is None or not hasattr(before, "jitter_rj_ui"):
            continue
        for f, what in (("jitter_rj_ui", "random jitter"), ("jitter_dd_ui", "dual-Dirac jitter")):
            old, new = float(getattr(before, f)), float(getattr(after, f))
            if f in fields and old and old != new:
                out.append(f"{name}.{f}: {_text(old)} to {_text(new)} (the declared {what} replaces the block's)")
        if "jitter_extra" in fields:
            gone = [lv for lv in before.jitter_extra if lv not in after.jitter_extra]
            out += [f"{name}.jitter_extra: {lv!r} replaced by the declared {type(lv).__name__}" for lv in gone]
    return out


def _jitter_homes(link: Link) -> None:
    """Warn where the through path's transmitter and sampler hold the same jitter (the one-home rule): a
    :class:`~linkelf.blocks.transmitter.JitterDoubleCountWarning` per input held on both
    (:func:`~linkelf.core.noise.jitter.shared_between_clocks`), at the caller's line. It reads the through path's blocks as they
    are, listing no block's stages."""
    from linkelf.core.noise.jitter import shared_between_clocks

    through = [link.blocks[n] for n in getattr(link, "through", ()) if n in link.blocks]
    tx = next((b for b in through if isinstance(b, PamTransmitter)), None)
    sampler = next((b for b in through if isinstance(b, Sampler)), None)
    for text in shared_between_clocks(tx, sampler):
        _warn_outside(text, JitterDoubleCountWarning, stacklevel=3, skip_file_prefixes=_SKIP_FRAMES)


def _rin_homes(link: Link, profile: Profile) -> None:
    """Warn where a profile's laser RIN is marked as taken from a RIN_xOMA figure and the link reflects light: a
    :class:`~linkelf.core.noise.optical.laser.RinDoubleCountWarning` per such parameter, naming the reflection blocks."""
    marked = [name for name, par in profile.parameters.items()
              if name.endswith("rin_db_per_hz") and rin_from_xoma(getattr(par, "source", ""))]
    if not marked:
        return
    reflections = [name for name, block in link.blocks.items() if type(block).__name__ == "Reflections"]
    for name in marked if reflections else ():
        _warn_outside(f"{name}: the laser's RIN is taken from a RIN_xOMA figure ({profile.parameters[name].source}), measured with "
                      f"a stated optical return loss, so it already holds reflection-induced noise; the link also reflects its light "
                      f"({', '.join(reflections)}): if that reflection is the one the figure was measured with, its noise is counted "
                      f"twice. Give the laser's own RIN, or leave the reflection out.",
                      RinDoubleCountWarning, stacklevel=3, skip_file_prefixes=_SKIP_FRAMES)


def _refuse_knob_names(job: _Job, profile: Profile) -> None:
    """A profile names parameters, never knobs, so a dotted name that starts with a block of the link is refused,
    under either ``on_conflict``. Any other name goes on, through the table or to ``unused``."""
    for name in profile.parameters:
        if any(name.startswith(f"{block}.") for block in (*job.link.blocks, *job.link.adapters)):
            job.problem(LinkError(f"{name!r}: a profile names parameters, not knobs; give a knob to configure(settings=...)"))


def _resolved(job: _Job, profile: Profile, table: BindingTable, noise, noise_options, *, named: bool = True) -> ConfiguredLink:
    """The steps from the link as given to what a run takes. ``named``: a profile was given, not the stand-in for none."""
    edits = job.link.edits
    with job.step():
        job.link = job.link.with_route_latencies()
    _polarizations(job)
    if noise is None and "noise" in profile.parameters:           # a design profile's declared noise
        noise = profile.value("noise")
    spans = job.link.section_ends()
    placed = None
    if noise is not None:
        through = tuple(profile.value("noise_through")) if "noise_through" in profile.parameters else ()
        if through and "transfers" not in (noise_options or {}):
            noise_options = {**(noise_options or {}),
                             "transfers": {n: job.link.blocks[n].transfer for n in through if n in job.link.blocks}}
        with job.step():
            # a measured TIA's input noise is referred through its section as the run cascades it
            placed = place_noise(job.link, noise, **{"section_rules": section_rules(profile), **(noise_options or {})})
            replaced = _jitter_replaced(job.link, placed)
            job.link = placed.link
            job.changes += [f"noise {row['source_id']} at {row['node']}: {row['how']}" for row in placed.record]
            job.changes += replaced
    _jitter_homes(job.link)
    _rin_homes(job.link, profile)
    settled = _settle_gain_controls(job)
    _check_adc_range(job, profile)
    _check_banks(job, profile)
    _check_levels(job)
    with job.step():
        job.link.check_section_ends(spans)
    _bind(job, profile, table)
    sheet = _check_channels(job, profile, table)
    _sheet_jitter_held(job, profile)
    _ac_coupling(job, profile, table)
    space = None
    with job.step():
        space = _space(job, profile, table)
        if sheet is not None:
            space = dataclasses.replace(space or SettingSpace(()), scenarios=package_scenarios(sheet, job.link))
    n_levels = rules = anchor = about = None
    with job.step():
        n_levels = int(profile.value("n_levels")) if "n_levels" in profile.parameters else None
    with job.step():
        rules = section_rules(profile)
    with job.step():
        anchor = ffe_anchor_from_profile(profile)
    with job.step():
        about = profile_record(profile)
    tables = ()
    with job.step():
        tables = tuple(DeviceTableUse(*t) for t in _devices.tables_used(profile))     # each table loaded once
        job.used |= set(_devices.rows_read(profile))
    if job.problems:
        raise ConfigureError(job.problems)
    options = EngineOptions(n_levels=n_levels, section_rules=rules, tap_rules=tap_rules_from_profile(profile), ffe_anchor=anchor,
                            ffe_anchor_given="ffe_anchor_tap" in profile.parameters)
    done = dataclasses.replace(job.link, aggressors=list(job.link.aggressors), routes=list(job.link.routes), edits=edits)
    unused = tuple(n for n in dict.fromkeys((*profile.parameters, *profile.limits)) if n.lower() not in _READ and n not in job.used)
    record = ConfigRecord(names=about.names if named else (), annex=about.annex, methods=about.methods, overrides=about.overrides,
                          noise_set=about.noise_set, changes=tuple(job.changes), unused=unused, digest=_digest(done, options, space),
                          device_tables=tables)
    return ConfiguredLink(done, space, options, {} if sheet is None else reference_options(sheet), record, placed, settled, profile if named else None)


def at_settings(conf: ConfiguredLink, settings: Mapping[str, object]) -> ConfiguredLink:
    """The same configuration with other settings on its blocks: what a search chose, say.

    Parameters
    ----------
    conf : ConfiguredLink
    settings : mapping
        Keys ``"block.knob"``, as :meth:`Link.with_settings <linkelf.blocks.link.Link.with_settings>` takes them.

    Returns
    -------
    ConfiguredLink
        Its record's digest is of these settings, and the rest of its record is the configuration's.
    """
    link = conf.link.with_settings(settings)
    return dataclasses.replace(conf, link=link, record=dataclasses.replace(conf.record, digest=_digest(link, conf.engine, conf.space)))
