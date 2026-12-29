"""A configured link as the statistical engine's input: the bridge from block settings to a reference run.

:func:`lower` takes a :class:`~linkelf.system.config.ConfiguredLink` to a :class:`~linkelf.engines.statistical.setup.SheetSetup`.
The mapping table says where everything goes, and it is read here, row by row:

1. The profile's sheet goes through the sheet's reader, which derives a lot, and only the fields a row names are kept
   (:data:`~linkelf.system.table.READER_FIELDS` names what the reader works out itself). A row that names the wrong field
   leaves the right one empty.
2. A row with a ``to_field`` then takes its value from the link: a block's setting, an axis of the setting space, or the numbers
   of a constraint, so that what a block holds is what runs. If the link has no such part, the sheet's value stands.
3. The ``channel`` rows have no ``to_field``. A :class:`~linkelf.blocks.channel.PackagedChannel` is built from those fields by one
   function and is compared with them as a whole, so a channel that differs is refused here, not silently run as the sheet says.
   Its measured file is not one of them: the run opens the files :func:`lower` is given (by default the link's own,
   :func:`channel_files`). Files given are compared with the link's channels: a ``PackagedChannel`` on the through path that
   holds another file than the through file given, and a crosstalk path whose ``PackagedChannel`` holds a file that is not among the
   files of its kind given (each file standing for one path, so a path more than the files is one of them), are what the run would
   leave out, and are refused with the blocks of row 6; a path fewer than the files is row 8's.
4. An enabled precoder or precoding decoder (P802.3dj D3.3 176.7.1.2) has no row: a sheet's parameters hold none, so the run is
   that of the link with them off, as a walk takes them. The setup names them
   (:attr:`~linkelf.engines.statistical.setup.SheetSetup.precoded`), and the run's provenance gives the walk's warning
   (:func:`~linkelf.engines.statistical.walk.precoding_warning`), so the two statistical entries treat the link alike.
5. A stage that only a time-domain run takes, a sinusoidal interferer, has no row either, and is refused here with the walk's
   message (:func:`~linkelf.engines.statistical.walk.refuse_time_domain_stages`), as a walk refuses it.
6. Any other block the sheet's run would leave out is refused (:func:`unread_blocks`): a block that no row reads and that the
   sheet's own reference link (:func:`~linkelf.system.reference.reference_link`) does not hold. Whether the reference link holds a
   block is decided by its type and its place, never by its name (a link built by hand may call its blocks anything, as the table's
   parts say):

   - the through path, in signal order, holds at most one of each of a transmitter, a :class:`~linkelf.blocks.channel.PackagedChannel`,
     a CTLE (when the sheet has one), a VGA, a sampler, an ADC, an Rx FFE (when the sheet has one), a DFE and a precoding decoder
     (row 4), each after the one before it; a second of a type, or one out of that order, is not the reference link's;
   - each crosstalk path holds its transmitter, the delay a search sets and its ``PackagedChannel``, last, and joins where the reference
     link's join: before the CTLE, or before the sampler when the link holds no CTLE;
   - a block on a side chain, or on no path at all (a clock recovery routed to the sampler), is not;
   - a noise adder that :func:`~linkelf.system.config.configure`'s noise placement put on the link
     (:attr:`~linkelf.system.config.ConfiguredLink.placed`) is the profile's declared noise, not a block of the link given:
     the sheet's run takes the noise its own parameters define, the standard's, and says so when the profile's noise set is
     ``"physical"`` (its declarations are the time domain's), so it is not refused;
   - a bypassed block is a through and counts for none, as in a walk, unless it is of a type the sheet's run reads (a transmitter, a
     channel, a CTLE, a sampler, an ADC, an Rx FFE, and a VGA under an ADC chain): the run would take the sheet's whatever the bypass
     says, so it is refused;
   - a block whose curve, or 2D LUT, is not linear is refused: the sheet's run is linear;
   - a VGA and an ADC, which the reference link leaves out (:mod:`~linkelf.system.reference`), are the sheet's when its parameters
     carry them: a VGA that is a flat gain and nothing else (no bandwidth, declared noise, measured response or gain control), on the
     part of the through path the crosstalk shares and before the sampler, under an ADC chain the profile names with a full scale (its
     gain is then the chain's: a given gain, which configure holds equal to the block's, or the chain's rule, a knob it solves per
     candidate); an ADC after the sampler and before the Rx FFE that is a through (N_qb 0, which the ``N_qb`` row
     reads) or whose full scale and backoff the profile names (configure holds them equal), its bits read by the
     ``N_qb`` row.

7. Every setting of a block the sheet's run reads reaches the run or is refused (:func:`unread_settings`): each field of a
   block row 6 places, compared with the field of the block the sheet's reference link holds at the same place, built from the
   parameters the run takes (so a value a row reads from the link is the link's there too, and equal), to the bit: the run takes the
   reference link's value, so any difference is one it leaves out. Not compared:

   - a search's own settings, which it sets again and solves (whose warning names held taps): the Tx FFE's taps, the
     CTLE's setting (and its shelf's, for a shelf of its own), the sampling phase, the Rx FFE's taps, the DFE's taps and levels, each
     crosstalk path's delay, and the channel's package case, a scenario;
   - what row 6 decides (a bypass, a curve), what row 4 takes as off (a precoder, a precoding decoder), what configure holds equal to a
     parameter the profile names (an ADC's full scale and backoff, a VGA's gain and its limits, a channel's truncation), what
     :func:`~linkelf.system.reference.channel_differences` compares (row 3), and what configure's noise placement set from the profile's
     declared noise (a transmitter's per-UI noise, a clock's jitter, as for a placed noise adder);
   - a field that changes nothing at the block's other settings: a transmitter's jitter model (``jitter_mode``, ``jitter_point``,
     ``max_offset_ui``) with no jitter (``max_offset_ui`` then sets only the hold's delay, a shift in time the sheet's run, which
     places its own sampling instant, does not read) and its SNR's reference with no SNR, a sampler's reach with no jitter or timing input, a CTLE's
     first sample of UI 0 with no setting input, a DFE's delay of the known symbols when it feeds back decisions, an ADC's mode as a
     through, and a channel's largest grid step (a sheet's channel holds its file) and its presets' rate with no presets.

   A transmitter's parts are compared as what they make: its Tx FFE (``ffe.<field>``, its taps the search's), its level table
   (``levels``), and whether a DAC converts (``dac``) and a memoryless DPD acts (``dpd``). A driver's FFE's own fields (its segments, skews,
   tap jitter, pole and circuit) are compared with their defaults, at which it is the DSP FFE; what sizes its circuit or is reported is not
   compared. A VGA and an ADC, which the reference link
   leaves out, are compared with the ones the sheet's ADC chain stands for (row 6). A sheet's parameter that stands for a refused
   setting is not the same quantity, so no row reads one: SNR_TX is the transmitter's noise referred to the pulse's peak (Equation
   (93A-30)), not a noise in volts per symbol, and the reference link holds it on no block, so a row reading a block's
   would replace the sheet's on every sheet. Annex 93A's sigma_RJ and A_DD (Table 93A-1, 93A.1.6) are the transmitter's jitter as
   the standard's per-symbol term, each symbol's pulse moved by its own offset (Equations (93A-28) and (93A-32)): the reference link's
   transmitter holds them as that, ``jitter_mode="pulse"`` at ``jitter_point="symbol"``, so a link's transmitter is
   compared with it, and one that holds other jitter, or none, is refused (the sheet's run takes the sheet's, through the annex's
   term; a time-domain run of the link takes the block's, never both). So too R_LM:
   the factor 93A.1.6 c) puts on A_s, every eye alike and for any number of levels (two included), not a level
   table, which would shrink the middle eye and widen the outer ones; its row has no place on a link, the sheet's value reaches the
   run, and a level table on the link is refused here (the transmitter's ``levels``), while a walk of the link alone and a
   time-domain run take the levels its transmitter holds.
   Each refusal names the block, the setting, its value and the reference link's, and whether a walk or only a time-domain run reads
   the block's, or neither (:class:`UnreadSetting`).
8. What the sheet's run runs and the link lacks is refused (:func:`missing_blocks`): a transmitter and a sampler, which every
   reference link holds, and on a sheet whose run has a signal path a CTLE when the sheet has one, an Rx FFE when it has one, a DFE,
   and on a link with a channel one crosstalk path per crosstalk file the run opens. A run of return loss alone (``ERL_ONLY``, or a
   two-port file) runs none of those, so a return-loss sheet's link, a transmitter and a sampler, lowers.

Rows 6 and 8 are read first, on the sheet's parameters; row 7 on the parameters the run takes, so a link refused for its blocks is not
also read for their settings. A refusal is one ``NotImplementedError`` naming each block or setting and why, and saying whether a walk
(``StatisticalEngine().run(conf)``, which evaluates the settings the blocks hold and searches nothing) takes the link
(:func:`~linkelf.engines.statistical.walk.walk_refusal`); a time-domain run takes every block and setting, and there
:func:`~linkelf.system.run.run_system` takes a search (:class:`~linkelf.engines.base.GridSearch`,
:class:`~linkelf.engines.base.BayesianSearch`). No statistical search takes such a link: the statistical engine's search on a sheet's
link is this one.

So on a sheet's own link the result is what the sheet gives directly (:func:`~linkelf.engines.statistical.setup.sheet_setup`), field
by field, at any settings a search chose (:func:`~linkelf.system.reference.to_time_domain_settings`), and every block and setting of
a link either reaches the run or is refused, in both directions: what the link holds and the run would leave out (rows 6 and 7), and
what the run would run that the link lacks (row 8). The one setting the run solves and only warns of is a VGA's gain under an ADC chain
whose gain is solved, as a run warns of held taps (:func:`~linkelf.system.run.run_system`).

Examples
--------
A link needs a whole sheet to lower:

>>> from linkelf.blocks import Link, PamTransmitter, Sampler
>>> from linkelf.core.types import TimeBase
>>> from linkelf.system import configure
>>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
>>> conf = configure(Link.chain(PamTransmitter("tx", tb, n_levels=2), Sampler("sampler", tb, phase_samples=4)))
>>> lower(conf)
Traceback (most recent call last):
ValueError: a link needs a profile holding a whole sheet to lower: this one has none
"""

from __future__ import annotations

import dataclasses
from operator import attrgetter
from pathlib import Path
from typing import NamedTuple, Sequence

import numpy as np

from linkelf.blocks.analog import Ctle, DriverFfe
from linkelf.blocks.channel import PackagedChannel
from linkelf.blocks.gain import Vga
from linkelf.blocks.linear import SampleDelay
from linkelf.blocks.network import TouchstoneNetwork
from linkelf.blocks.receiver import AdcQuantizer, DecisionFeedback, RxPrecodingDecoder, Sampler, SymbolFFE
from linkelf.blocks.stages import Filter, TransferCurve
from linkelf.blocks.transmitter import PamTransmitter
from linkelf._reference import ComQuirks
from linkelf.core.noise.jitter import PeriodicJitter
from linkelf.core.parameters import Parameters, get_field, set_field, truth
from linkelf.io import com_params as CP
from linkelf.profiles.base import ProfileConflict
from linkelf.profiles.design import adc_chain_from_profile
from linkelf.profiles.standard import _sheet_named, modulation_name, profile_methods
from linkelf.system.config import ConfiguredLink, link_parts
from linkelf.system.reference import ChannelFiles, _flat, channel_differences, sheet_cells
from linkelf.system.table import SHEET_BINDINGS, READER_FIELDS, BindingTable, LowerContext

__all__ = ["lower", "lowered_parameters", "channel_files", "unread_blocks", "unread_settings", "UnreadSetting", "missing_blocks"]

_NOTHING = object()


def _file_of(block):
    """The measured file a :class:`~linkelf.blocks.channel.PackagedChannel` holds."""
    return next(n.path for n in _flat(block.through) if isinstance(n, TouchstoneNetwork))


def channel_files(conf: ConfiguredLink) -> ChannelFiles:
    """The measured files of a link's channel, through first, then the crosstalk paths by kind.

    Returns
    -------
    ChannelFiles
        Empty paths when the link has no :class:`~linkelf.blocks.channel.PackagedChannel`.
    """
    link = conf.link
    through = next((link.blocks[n] for n in link.through if isinstance(link.blocks[n], PackagedChannel)), None)
    if through is None:
        return ChannelFiles("")
    paths = [(a.kind, link.blocks[a.blocks[-1]]) for a in link.aggressors if isinstance(link.blocks[a.blocks[-1]], PackagedChannel)]
    return ChannelFiles(_file_of(through), [_file_of(b) for kind, b in paths if kind == "fext"],
                        [_file_of(b) for kind, b in paths if kind == "next"])


def _resolved(path, base: Path) -> Path:
    """A file's path as a run opens it: relative to ``base``, links followed."""
    p = Path(path)
    return (p if p.is_absolute() else Path(base) / p).resolve()


def _unread_files(conf: ConfiguredLink, files: ChannelFiles, base_dir=None) -> tuple:
    """What the link's channels hold that the files given to :func:`lower` leave out, each ``(name, why)`` (module notes, row 3): the through ``PackagedChannel``'s file when the run opens another, and each crosstalk path whose ``PackagedChannel``'s file is not
    among the files of its kind the run opens (each file given standing for one path), so a path more than the files given is one
    of them. A file given is read as the run opens it, relative to ``base_dir`` (default: the current directory); a link's, relative
    to the current directory, where its block read it. Empty for a link with no channel, which takes its channel from the files."""
    link = conf.link
    through = next((link.blocks[n] for n in link.through if isinstance(link.blocks[n], PackagedChannel)), None)
    if through is None:
        return ()
    here, base = Path.cwd(), Path.cwd() if base_dir is None else Path(base_dir)
    out = []
    held = _file_of(through)
    if _resolved(held, here) != _resolved(files.thru, base):
        out.append((through.name, f"its PackagedChannel holds {held}, and the run opens {files.thru or 'no file'} as the through channel"))
    for kind, given in (("fext", files.fext), ("next", files.next)):
        left = [_resolved(f, base) for f in given]
        for a in link.aggressors:
            block = link.blocks[a.blocks[-1]]
            if a.kind != kind or not isinstance(block, PackagedChannel):
                continue
            held = _file_of(block)
            if _resolved(held, here) in left:
                left.remove(_resolved(held, here))
                continue
            opens = ", ".join(str(f) for f in given) if given else "none"
            out.append((a.name, f"its PackagedChannel holds {held}, which is not among the {kind} files the run opens ({opens})"))
    return tuple(out)


def _column(axis, name):
    """The values a column of an axis of rows takes, in the order they first come."""
    return np.array(list(dict.fromkeys(np.asarray(axis.values)[:, axis.columns.index(name)].tolist())))


def _from_link(conf: ConfiguredLink, b):
    """What the link says of a row, ``_NOTHING`` if it has no such part."""
    space = conf.space
    if b.role == "axis":
        if space is None:
            return _NOTHING
        for a in space.axes:
            if b.parameter in a.columns:
                return _column(a, b.parameter)
            if a.source == b.parameter and a.values is not None:
                return a.values
        return _NOTHING
    if b.role == "constraint":
        if space is None:
            return _NOTHING
        return next((c.values[b.parameter] for c in space.constraints if b.parameter in c.values), _NOTHING)
    part, _, path = b.target.partition(".")
    names = link_parts(conf.link, part)
    if not names:
        return _NOTHING
    try:
        return attrgetter(path)(conf.link.blocks[names[0]])
    except AttributeError:                                         # a block of this kind does not hold it, or has no such stage
        return _NOTHING


def _context(conf: ConfiguredLink, par: Parameters) -> LowerContext:
    channel = next((conf.link.blocks[n] for n in conf.link.through if isinstance(conf.link.blocks[n], PackagedChannel)), None)
    return LowerContext(0 if channel is None else int(channel.package_case), par.ctle.kind)


def lowered_parameters(conf: ConfiguredLink, *, table: BindingTable = SHEET_BINDINGS, command: dict | None = None) -> Parameters:
    """The parameters of a configured link: see the module notes. The counts of the channel files are :func:`lower`'s.

    Parameters
    ----------
    conf : ConfiguredLink
    table : BindingTable, default SHEET_BINDINGS
    command : dict, optional
        The command line's controls (:func:`~linkelf.io.com_params.parameters_from_sheet`). Default: frequency domain.

    Returns
    -------
    Parameters

    Raises
    ------
    ValueError
        A sheet's Tx FFE tap no row names.
    """
    if conf.profile is None:
        raise ValueError("a link needs a profile holding a whole sheet to lower: this one has none")
    sheet = CP.parameters_from_sheet(sheet_cells(conf.profile), dict(command or _COMMAND))
    par = Parameters()
    named = {path for b in table for path in (b.engine_field, *b.also) if path}
    stray = {f"tx.ffe_steps.{k}" for k in sheet.tx.ffe_steps} - named
    if stray:
        raise ValueError(f"no row of the table names {sorted(stray)}")
    for path in sorted(named) + list(READER_FIELDS):
        value = get_field(sheet, path)
        if value is not None:
            set_field(par, path, value)
    return par


def _settle(par: Parameters, conf: ConfiguredLink, table: BindingTable) -> Parameters:
    """Step 2 and 3 of the module notes, on parameters with their derived values."""
    context = _context(conf, par)
    for b in table:
        if b.to_field is None or not b.engine_field:
            continue
        value = _from_link(conf, b)
        if value is not _NOTHING:
            set_field(par, b.engine_field, b.to_field(value, get_field(par, b.engine_field), context))
    for n in conf.link.through:
        block = conf.link.blocks[n]
        if isinstance(block, PackagedChannel):
            differs = channel_differences(block, par)
            if differs:
                raise ValueError(f"{n} is not the channel of the sheet, so a reference run cannot hold it: {', '.join(differs)}")
    return par


#: the command line a sheet is read with here: frequency domain
_COMMAND = {"TESTING": 0, "TDMODE": False, "GET_FD": True, "CONFIG2MAT_ONLY": False}

#: the through path of a sheet's reference link in signal order (module notes, row 6): what a message calls each place, and the type
#: that stands there. The VGA and the ADC are places the table's rows read; the precoding decoder is row 4's
_THROUGH = (("transmitter", PamTransmitter), ("channel", PackagedChannel), ("CTLE", Ctle), ("VGA", Vga), ("sampler", Sampler), ("ADC", AdcQuantizer),
            ("Rx FFE", SymbolFFE), ("DFE", DecisionFeedback), ("precoding decoder", RxPrecodingDecoder))
#: a crosstalk path of a sheet's reference link: its transmitter, the delay a search sets, and its channel, last
_CROSSTALK = (("transmitter", PamTransmitter), ("delay", SampleDelay), ("channel", PackagedChannel))
#: the types the sheet's run takes whatever a bypass says, so a bypassed one is refused (module notes, row 6); a VGA too, under an ADC
#: chain with a full scale (:func:`unread_blocks`)
_READ_WHATEVER = (PamTransmitter, PackagedChannel, Ctle, Sampler, AdcQuantizer, SymbolFFE)
#: the places whose name takes "an"
_AN = {"ADC": "an", "Rx FFE": "an"}


def _placed(names, link, places, refuse, path, declared=frozenset()) -> dict:
    """The blocks of a path that stand at a place of ``places``, in its order, ``{place index: name}``; ``refuse(name, why)`` for the
    rest. A bypassed block of no place is a through, and counts for none; so does one of ``declared``, a noise adder configure's
    placement put there."""
    taken, last = {}, -1
    for n in names:
        block = link.blocks[n]
        k = next((i for i, (_, kind) in enumerate(places) if isinstance(block, kind)), None)
        if k is None:
            if not block.bypass and n not in declared:
                refuse(n, f"a block ({type(block).__name__}) that no row of the mapping table reads and the sheet's reference link does "
                          "not hold")
            continue
        what = places[k][0]
        if block.bypass:
            if isinstance(block, _READ_WHATEVER):
                refuse(n, f"bypassed, but the sheet's run takes the sheet's {what} whatever the link's bypass says")
            continue
        if k in taken:
            refuse(n, f"a second {what} on {path}, after {taken[k]}, and the sheet's run reads one")
        elif k < last:
            refuse(n, f"{_AN.get(what, 'a')} {what} after the {places[last][0]} {taken[last]}, out of the order of the sheet's reference link")
        else:
            taken[k], last = n, k
    return taken


def _profile_chain(profile):
    """The profile's ADC chain (:func:`~linkelf.profiles.design.adc_chain_from_profile`), None with no profile; ``False`` when it
    conflicts, which :func:`lower` refuses on its own."""
    if profile is None:
        return None
    try:
        return adc_chain_from_profile(profile)
    except ProfileConflict:
        return False


def _bent(block) -> bool:
    """A block whose curve, or 2D LUT, is not linear (:func:`~linkelf.blocks.paths.nonlinear_blocks`'s test, on any path)."""
    return not block.bypass and any(isinstance(s, (TransferCurve, Filter)) and not s.is_linear for s in block.stages())


def unread_blocks(conf: ConfiguredLink, par: Parameters | None = None) -> tuple:
    """The blocks of a sheet's link that :func:`lower` would leave out, each with why (module notes, row 6).

    Parameters
    ----------
    conf : ConfiguredLink
        Configured with a profile that holds a whole sheet.
    par : Parameters, optional
        The sheet's (:func:`lowered_parameters`): whether it has a CTLE and an Rx FFE. Default: read here.

    Returns
    -------
    tuple of (str, str)
        ``(name, why)``: a block's name, or a crosstalk path's for what its path lacks or where it joins, in the order of the paths; each
        once, with the first reason found. Empty on a sheet's own link (:func:`~linkelf.system.reference.reference_link`).

    Examples
    --------
    >>> from linkelf.blocks import ConvolutionFIR, DecisionFeedback, Link, PamTransmitter, Sampler
    >>> from linkelf.core.types import TimeBase
    >>> from linkelf.profiles.design import design_profile
    >>> from linkelf.system import configure
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> link = Link.chain(PamTransmitter("tx", tb, n_levels=2), ConvolutionFIR("fir", [1.0, 0.5], tb), Sampler("smp", tb, phase_samples=4),
    ...                   DecisionFeedback("dfe", np.array([-1.0, 1.0]), tb), DecisionFeedback("dfe2", np.array([-1.0, 1.0]), tb))
    >>> par = Parameters()
    >>> par.ctle.include, par.ffe.use = 0, False
    >>> for n, why in unread_blocks(configure(link, design_profile("p", values={"n_levels": 2})), par):
    ...     print(n, "|", why)
    fir | a block (ConvolutionFIR) that no row of the mapping table reads and the sheet's reference link does not hold
    dfe2 | a second DFE on the through path, after dfe, and the sheet's run reads one
    """
    link = conf.link
    par = lowered_parameters(conf) if par is None else par
    out: dict = {}

    def refuse(name, why):
        out.setdefault(name, why)

    for chain_names in link.feeds.values():                                         # a side chain: the reference link has none
        for n in chain_names:
            refuse(n, "on a side chain, which the sheet's reference link does not have")
    on_paths = {*link.through, *(n for a in link.aggressors for n in a.blocks), *(n for c in link.feeds.values() for n in c)}
    for n in link.blocks:
        if n not in on_paths:
            refuse(n, "on no path (a clock recovery routed to the sampler, say), which the sheet's reference link does not hold")
    for n, block in link.blocks.items():
        if _bent(block):
            refuse(n, "its transfer curve or 2D LUT is not linear, and the sheet's run is linear")
    declared = frozenset(r["element"] for r in (conf.placed.record if conf.placed is not None else ()))     # the profile's noise
    held = _placed(link.through, link, _THROUGH, refuse, "the through path", declared)
    at = {_THROUGH[k][0]: n for k, n in held.items()}
    if "CTLE" in at and par.ctle.include != 1:
        refuse(at["CTLE"], "a CTLE, and the sheet has none (INCLUDE_CTLE), so its run takes none")
    if "Rx FFE" in at and not truth(par.ffe.use):
        refuse(at["Rx FFE"], "an Rx FFE, and the sheet has none, so its run takes none")
    ctles = [n for n in link.through if isinstance(link.blocks[n], Ctle)]
    join = at.get("CTLE") or (ctles[0] if ctles else at.get("sampler"))      # a bypassed CTLE is refused for that, not for the join
    chain = _profile_chain(conf.profile)
    ranged = chain is not None and chain is not False and chain.full_scale_v is not None          # a chain with a VGA in it
    for n in link.through:
        if isinstance(link.blocks[n], Vga) and link.blocks[n].bypass and ranged:
            refuse(n, "bypassed, but the sheet's ADC chain takes its VGA whatever the link's bypass says")
    if "VGA" in at:
        vga = link.blocks[at["VGA"]]
        own = [what for what, has in (("a bandwidth", vga.bandwidth_hz is not None), ("declared noise", bool(vga.noise_declared)),
                                      ("a measured response", vga.sparams is not None), ("a gain from a gain control", vga.gain_input))
               if has]
        before = [a.join_before for a in link.aggressors if link.through.index(a.join_before) > link.through.index(at["VGA"])]
        if own:
            refuse(at["VGA"], f"a VGA with {' and '.join(own)}, which the sheet's ADC chain does not hold (a flat gain and nothing else)")
        elif chain is not False and (chain is None or chain.full_scale_v is None):
            refuse(at["VGA"], "a VGA, and the profile names no ADC chain with a full scale (adc_full_scale_v), so the "
                              "sheet's run has no VGA")
        elif before:
            refuse(at["VGA"], f"a VGA ahead of where the crosstalk joins ({before[0]}), and the sheet's VGA takes the crosstalk too")
    if "ADC" in at:
        adc = link.blocks[at["ADC"]]
        if adc.n_bits is not None and chain is not False and (chain is None or chain.full_scale_v is None):
            refuse(at["ADC"], f"an ADC of full scale {adc.full_scale_v:g} V, and the profile names no adc_full_scale_v, so the sheet's "
                              "run quantizes at the range of its rule (Annex 178A, clipped at P_qc), not at the block's")
    for a in link.aggressors:
        mine = _placed(a.blocks, link, _CROSSTALK, refuse, f"the crosstalk path {a.name!r}", declared)
        kinds = {_CROSSTALK[k][0] for k in mine}
        lacks = [what for what in ("transmitter", "channel") if what not in kinds]
        if lacks:
            refuse(a.name, f"a crosstalk path with no {' and no '.join(lacks)} of the sheet's reference link's (a PamTransmitter first, a "
                           "PackagedChannel last), by which the sheet's run reads its crosstalk")
        elif join is not None and a.join_before != join:
            refuse(a.name, f"a crosstalk path that joins before {a.join_before}, where the sheet's crosstalk does not: before {join}")
    order = {n: i for i, n in enumerate(dict.fromkeys((*(n for c in link.feeds.values() for n in c), *link.through,
                                                       *(x for a in link.aggressors for x in (*a.blocks, a.name)), *link.blocks)))}
    return tuple(sorted(out.items(), key=lambda kv: order.get(kv[0], len(order))))


def _refusal(conf: ConfiguredLink, left_out=(), lacks=()) -> str:
    """The message of a refusal (module notes, rows 6 to 8): what the sheet's run would leave out and what it would run that the link
    lacks, each ``(name, why)``, and the entries that take such a link."""
    from linkelf.engines.statistical.walk import walk_refusal

    walked = walk_refusal(conf)
    by = (f"A walk refuses this link too ({walked})" if walked else
          "A walk takes the link at the settings its blocks hold (StatisticalEngine().run(conf), which searches nothing)")
    said = []
    if left_out:
        said.append("would leave these out: " + "; ".join(f"{n}: {why}" for n, why in left_out))
    if lacks:
        said.append("would run these, which the link lacks: " + "; ".join(f"{n}: {why}" for n, why in lacks))
    what = "holds them" if left_out else "lacks them"
    return ("the sheet's run reads the blocks of the sheet's reference link and what the mapping table names, and " + ", and ".join(said)
            + f". {by}; a time-domain run takes every block (TimeDomainEngine), and there run_system takes a search (GridSearch, "
            f"BayesianSearch). No statistical search takes a sheet's link that {what}")


def _refuse_unread(conf: ConfiguredLink, par: Parameters, files: ChannelFiles | None = None, unread_files=()) -> None:
    """Raise ``NotImplementedError`` naming each of :func:`unread_blocks` and of :func:`missing_blocks`, and the entries that take such a
    link (module notes, rows 6 and 8); with ``unread_files``, also the channels whose files the run leaves out (:func:`_unread_files`,
    row 3)."""
    held, lacks = unread_blocks(conf, par), missing_blocks(conf, par, files=files)
    held = (*unread_files, *held)
    if held or lacks:
        raise NotImplementedError(_refusal(conf, held, lacks))


def _refuse_settings(conf: ConfiguredLink, par: Parameters) -> None:
    """Raise ``NotImplementedError`` naming each of :func:`unread_settings` (module notes, row 7)."""
    held = unread_settings(conf, par)
    if held:
        raise NotImplementedError(_refusal(conf, [(f"{s.block}.{s.setting}", s.why) for s in held]))


# ------------------------------------------------------------------ the settings of the reference link's own blocks

class UnreadSetting(NamedTuple):
    """A setting of a block the sheet's run reads that holds another value than the sheet's reference link's (:func:`unread_settings`).

    Attributes
    ----------
    block, setting : str
        The block's name and the setting's: a field of the block, or for a transmitter's parts ``levels``, ``ffe.<field>``, ``dac`` and
        ``dpd``, read as what they make (module notes, row 7).
    held, reference
        The block's value and the sheet's reference link's.
    read_by : {"walk", "time domain", "none"}
        Which entry takes the block's value: a walk (``StatisticalEngine().run(conf)``) and a time-domain run, a time-domain run only,
        or no run (a noise the block declares and its code does not draw, or a port where no network section ends: :data:`_NOT_READ`).
    """

    block: str
    setting: str
    held: object
    reference: object
    read_by: str

    @property
    def why(self) -> str:
        """The refusal's text for it."""
        takes = {"walk": "a walk reads the block's, as a time-domain run does",
                 "time domain": "a time-domain run reads the block's, and a walk does not",
                 "none": _NOT_READ.get(self.setting, _NOT_READ["noise"])}[self.read_by]
        return (f"{_shown(self.held)}, and the sheet's reference link {_shown(self.reference)}: no row of the mapping table reads it, so "
                f"the sheet's run takes the reference link's{_STANDS_FOR.get(self.setting.partition('.')[0], '')}, and {takes}")


#: what the sheet's run takes in a refused setting's place, which its message names: the reference link's value, and the sheet's own
#: parameter where one stands for it (module notes, row 7: not the same quantity)
_STANDS_FOR = {"jitter_rj_ui": " (the sheet's sigma_RJ)", "jitter_dd_ui": " (the sheet's A_DD)", "noise_rms_v": " (and its own SNR_TX)",
               "snr_tx_db": " (and its own SNR_TX)", "levels": " (equally spaced, with its own R_LM)",
               "thresholds_v": " (midway between the levels)", "discretization": " (the bilinear transform)",
               "edge": " (an ideal hold; its T_r is on the channel's Tx die)"}

#: the settings of each type that a search sets again and solves: never compared
_SEARCHES = {PamTransmitter: ("ffe_taps",), Ctle: ("index",), Sampler: ("phase_samples",), SymbolFFE: ("taps",),
             DecisionFeedback: ("levels_v", "taps"), SampleDelay: ("n",), PackagedChannel: ("package_case",)}

#: the fields of each type that are not compared one by one, with why (module notes, row 7); every other field of a held block is
#: compared with the sheet's reference link's
_NOT_COMPARED = {
    "*": {"name": "its name", "bypass": "row 6: a bypassed block counts for none, or is refused",
          "transfer_curve": "row 6: a curve that is not linear is refused, and a linear one is the identity"},
    PamTransmitter: {"precoder": "row 4: taken as off, with the walk's warning",
                     "ffe": "compared as the Tx FFE it holds (ffe.<field>)", "floating_banks": "compared as the Tx FFE's (ffe.floating_banks)",
                     "n_fixed": "compared as the Tx FFE's (ffe.n_fixed)", "levels": "compared as the level table it makes (levels)",
                     "dac": "compared as whether a DAC converts (dac)", "dpd": "compared as whether a memoryless DPD acts (dpd)"},
    Vga: {"gain_db": "the ADC chain's: given, configure holds it equal; solved, the run's (run_system warns)",
          "bandwidth_hz": "row 6: refused", "noise_declared": "row 6: refused", "gain_input": "row 6: refused", "sparams": "row 6: refused",
          "ports": "with sparams only, which row 6 refuses", "port_order": "with sparams only, which row 6 refuses",
          "ui0_sample": "with gain_input only, which row 6 refuses", "n_fft": "with declared noise only, which row 6 refuses"},
    AdcQuantizer: {"n_bits": "the N_qb row", "full_scale_v": "configure holds it equal to adc_full_scale_v; unused as a through",
                   "clip_backoff_db": "configure holds it equal to adc_clip_backoff_db; unused as a through"},
    RxPrecodingDecoder: {"enabled": "row 4: taken as off, with the walk's warning",
                         "n_levels": "row 4: the decoder is taken as off"},
    PackagedChannel: {"through": "row 3 (channel_differences)", "source": "row 3 (channel_differences)", "load": "row 3 (channel_differences)",
                 "rules": "row 3 (channel_differences), its truncation compared apart", "rx_filter": "row 3 (channel_differences)",
                 "crosstalk": "the data its crosstalk paths are built from: no run reads it, the paths are blocks of their own"},
}

#: a PackagedChannel's settings held by configure from a profile that names them (the section rows), and so not compared then
_SECTION_NAMES = {"truncation_threshold": ("section_truncation_threshold", "impulse response truncation threshold"),
                  "truncation_length_ui": ("section_truncation_length_ui",)}
#: a VGA's settings held by configure from a profile that names them, and so not compared then
_VGA_NAMES = {"gain_min_db": "vga_gain_min_db", "gain_max_db": "vga_gain_max_db", "gain_step_db": "vga_gain_step_db"}

#: what a walk reads of each type's compared settings, as well as a time-domain run (the others a time-domain run alone reads, but for
#: the noise of :data:`_UNDRAWN_NOISE`, which no run realizes); a setting's part (``edge.taps``) is read as its setting is
_WALK_READS = {
    PamTransmitter: ("timebase", "edge", "snr_tx_db", "snr_tx_reference", "noise_rms_v", "jitter_rj_ui", "jitter_dd_ui", "max_offset_ui",
                     "jitter_extra", "jitter_sources", "levels", "ffe.form", "ffe.table", "ffe.timebase", "ffe.segments", "ffe.normalize_peak",
                     "ffe.tap_skew_ui", "ffe.tap_jitter_rms_ui", "ffe.pole_hz", "ffe.circuit", "ffe.circuit_noise"),
    Ctle: ("main", "shelf", "shelf_index", "sparams", "ports", "port_order", "discretization", "circuit", "noise", "noise_v_per_rthz",
           "noise_input_v2_per_hz", "noise_output_v2_per_hz", "circuit_noise", "compression", "circuit_compression", "stated"),
    Vga: ("gain_min_db", "gain_max_db", "gain_step_db"),
    Sampler: ("jitter_rj_ui", "jitter_dd_ui", "jitter_extra", "jitter_sources"),
    SymbolFFE: ("cursor",),
    DecisionFeedback: ("thresholds_v",),
    PackagedChannel: ("timebase", "kind", "package_lengths_mm", "tx_ffe_presets", "f_baud_hz", "truncation_threshold", "truncation_length_ui",
                 "f_hz", "f_step_hz", "ports"),
}
#: a driver's FFE's settings no run reads: they size its circuit, stand beside it or are reported (the circuit itself is compared)
_IDLE_DRIVER = ("swing_v", "loading", "stated", "output_ohm")
#: what a walk reads of the through path's transmitter alone: a crosstalk path's noise and jitter are not on its pulse
_THROUGH_ONLY = {"snr_tx_db", "snr_tx_reference", "noise_rms_v", "jitter_rj_ui", "jitter_dd_ui", "jitter_extra", "jitter_sources"}
#: why no run reads a setting of :class:`UnreadSetting`'s ``read_by`` ``"none"``: a noise the block's code does not draw (the time-domain
#: engine says so), and a port, which a network section ending at the block reads, where on a sheet's link none ends (its channel is a
#: section of its own, closed by its die)
_NOT_READ = {"noise": "no run realizes it on this block (declare it: configure's noise, or a NoiseAdder)",
             "input_port": "no run reads it on this link (a network section ending at the block reads it, and the sheet's channel is a section "
                           "of its own, closed by its die)"}
#: the types whose ``noise`` field no run realizes (their code draws none; the time-domain engine says so)
_UNDRAWN_NOISE = (SymbolFFE, DecisionFeedback, SampleDelay, PackagedChannel)


def _equal(a, b) -> bool:
    """Whether two settings are one, to the bit: numbers and arrays by value and shape (a number is an array of one), tuples, dicts and
    dataclasses part by part, anything else by ``==``.

    Examples
    --------
    >>> _equal(0.0, 0), _equal(np.array([1.0, 2.0]), (1.0, 2.0)), _equal(1.0, 1.0 + 2 ** -52), _equal(None, 0.0)
    (True, True, False, False)
    """
    if a is b:
        return True
    if a is None or b is None:
        return False
    if isinstance(a, str) or isinstance(b, str):
        return isinstance(a, str) and isinstance(b, str) and a == b
    if dataclasses.is_dataclass(a) and not isinstance(a, type):
        return type(a) is type(b) and all(_equal(getattr(a, f.name), getattr(b, f.name)) for f in dataclasses.fields(a) if f.init)
    if isinstance(a, dict) or isinstance(b, dict):
        return isinstance(a, dict) and isinstance(b, dict) and a.keys() == b.keys() and all(_equal(a[k], b[k]) for k in a)
    if hasattr(a, "_fields") or hasattr(b, "_fields"):                                   # a NamedTuple: of its type, part by part
        return type(a) is type(b) and all(_equal(x, y) for x, y in zip(a, b))
    try:
        x, y = np.asarray(a), np.asarray(b)
    except ValueError:                                                                   # ragged
        x = y = None
    if x is not None and x.dtype.kind in "biufc" and y.dtype.kind in "biufc":
        x, y = np.atleast_1d(x), np.atleast_1d(y)
        return x.shape == y.shape and bool(np.array_equal(x, y, equal_nan=True))
    if isinstance(a, (list, tuple, np.ndarray)) and isinstance(b, (list, tuple, np.ndarray)):
        return len(a) == len(b) and all(_equal(p, q) for p, q in zip(a, b))
    return bool(a == b)


def _shown(value) -> str:
    """A setting as a message shows it: a number to the last digit that tells it, a short array, or what it is."""
    if value is None or isinstance(value, (bool, np.bool_, str)):
        return repr(value)
    if isinstance(value, (int, float, np.integer, np.floating)):
        return repr(float(value)) if isinstance(value, (float, np.floating)) else str(int(value))
    if isinstance(value, np.ndarray) and value.dtype.kind in "biuf":
        return np.array2string(value, threshold=8, separator=", ") if value.size else "[]"
    if dataclasses.is_dataclass(value) and not isinstance(value, type):
        return f"a {type(value).__name__}"
    text = repr(value)
    return text if len(text) <= 80 else f"a {type(value).__name__} ({text[:60]}...)"


def _placed_fields(conf: ConfiguredLink) -> dict:
    """``{block: fields}`` that configure's noise placement set from the profile's declared noise: a transmitter's per-UI
    noise, a clock's jitter, as the placement records them (:attr:`~linkelf.blocks.noise.PlacedNoise.fields`). The sheet's
    run takes its own noise there and says so when the profile's noise set is ``"physical"``, as for a placed noise adder (row 6), so
    they are not compared."""
    placed = {} if conf.placed is None else conf.placed.fields
    return {block: set(fields) for block, fields in placed.items()}


def _named(profile, names) -> bool:
    """Whether a profile names any of ``names``, in any case."""
    have = {k.lower() for k in (profile.parameters if profile is not None else ())}
    return any(n.lower() in have for n in names)


def _inert(block) -> set:
    """The fields of a block that change nothing at its other settings, as each block's notes say: a transmitter's jitter model with
    no jitter (no offset is drawn, and the hold's delay ``max_offset_ui`` sets is a shift in time the sheet's run does not read) and its SNR's reference with no SNR given; a sampler's reach with no
    jitter and no timing input (it then reaches nowhere); a CTLE's first sample of UI 0 with no setting input, and its loading, its noise's
    source and its curve's declaration, which only attaching a circuit and its figures read; a DFE's delay of the
    known symbols when it feeds back its decisions; an ADC's mode as a through; and a channel's largest grid step, which only a
    section with no measured block takes (a sheet's channel holds its file), and its rate of the presets with none."""
    if isinstance(block, PamTransmitter):
        out = set() if block.has_jitter else {"jitter_mode", "jitter_point", "max_offset_ui"}
        return out | ({"snr_tx_reference"} if block.snr_tx_db is None or block.noise_rms_v is not None else set())
    if isinstance(block, Sampler):
        return set() if block.has_jitter or block.timing_input else {"max_offset_ui"}
    if isinstance(block, Ctle):
        return {"loading", "noise_source", "curve_outside_circuit"} | (set() if block.setting_input else {"ui0_sample"})
    if isinstance(block, DecisionFeedback):
        return {"known_delay_ui"} if block.feedback == "decisions" else set()
    if isinstance(block, AdcQuantizer):
        return {"mode"} if block.n_bits is None else set()
    if isinstance(block, PackagedChannel):
        return {"f_step_hz"} | ({"f_baud_hz"} if block.tx_ffe_presets is None else set())
    return set()


def _of_type(table: dict, block, default=()):
    """A table's entry for a block's type, or for the nearest of its bases that has one (an analog DFE is read as the DFE it is); ``default`` where none has."""
    return next((table[c] for c in type(block).__mro__ if c in table), default)


def _own_default(f: dataclasses.Field):
    """A field's default, for a setting the reference's type does not have (a subclass's own)."""
    return f.default_factory() if f.default_factory is not dataclasses.MISSING else f.default


def _skipped(block) -> set:
    """The fields of a block's type that are not compared one by one (:data:`_NOT_COMPARED`, :data:`_SEARCHES`)."""
    return set(_NOT_COMPARED["*"]) | set(_of_type(_SEARCHES, block)) | set(_of_type(_NOT_COMPARED, block))


def _views(block) -> dict:
    """What a block's parts make, read in place of the fields that build them: a transmitter's Tx FFE, level table, DAC and memoryless
    DPD. Empty for any other block."""
    if not isinstance(block, PamTransmitter):
        return {}
    ffe = block.tx_ffe
    idle = () if not isinstance(ffe, DriverFfe) else _IDLE_DRIVER if ffe.circuit is not None else (*_IDLE_DRIVER, "circuit_noise")
    out = {f"ffe.{f.name}": getattr(ffe, f.name) for f in dataclasses.fields(ffe) if f.init and f.name not in ("name", "taps", *idle)}
    return out | {"levels": np.asarray(block.level_table, dtype=float), "dac": bool(block.dac_on), "dpd": bool(block.dpd_on)}


def _channel_reference(par: Parameters, kind: str) -> dict:
    """What a :class:`~linkelf.blocks.channel.PackagedChannel` of the sheet's reference link holds beside what :func:`channel_differences`
    compares: as :func:`~linkelf.system.reference.packaged_channel` builds it, a section's defaults for the rest."""
    from linkelf.system.reference import _channel_settings, _sheet_timebase, sheet_rules

    defaults = {f.name: f.default for f in dataclasses.fields(PackagedChannel) if f.name in ("f_hz", "f_step_hz", "block_len", "noise", "latency_samples")}
    return {**defaults, **_channel_settings(par, sheet_rules(par)), "timebase": _sheet_timebase(par), "kind": kind, "ports": 2}


def _differences(name: str, block, want, conf: ConfiguredLink, skip: set = frozenset(), *, crosstalk: bool = False) -> list:
    """Each compared setting of ``block`` that differs from ``want`` (a block of the reference link, or the ``{field: value}`` it would
    hold), as :class:`UnreadSetting`; ``crosstalk``: a crosstalk path's transmitter, whose noise and jitter a walk does not read."""
    placed = _placed_fields(conf).get(name, set())
    left = _skipped(block) | _inert(block) | placed | set(skip)
    if isinstance(want, dict):
        pairs = [(k, getattr(block, k), v) for k, v in want.items() if k not in left]
    else:
        pairs = [(f.name, getattr(block, f.name), getattr(want, f.name) if hasattr(want, f.name) else _own_default(f))
                 for f in dataclasses.fields(block) if f.init and f.name not in left]       # a subclass's own: against its default
        mine, theirs = _views(block), _views(want)
        own = {f"ffe.{f.name}": _own_default(f) for f in dataclasses.fields(block.tx_ffe) if f.init} if mine else {}      # a driver's FFE's own fields
        pairs += [(k, v, theirs[k] if k in theirs else own[k]) for k, v in mine.items()]
    reads = set(_of_type(_WALK_READS, block)) - (_THROUGH_ONLY if crosstalk else set())
    out = []
    for setting, held, ref in _parts(pairs):
        if not _equal(held, ref):
            walked = setting in reads or setting.partition(".")[0] in reads                  # a part of a setting a walk reads
            if setting == "jitter_extra":                       # a walk takes a clock's tones, and says it leaves out the other levels
                walked = walked and all(isinstance(lv, PeriodicJitter) for lv in held)
            unread = (setting == "noise" and isinstance(block, _UNDRAWN_NOISE)) or setting == "input_port"
            by = "none" if unread else "walk" if walked else "time domain"
            out.append(UnreadSetting(name, setting, held, ref, by))
    return out


def _parts(pairs) -> list:
    """``(setting, held, reference)`` with a NamedTuple of one type on both sides (a CTLE's stage, a transmitter's edge) as its parts,
    ``setting.<part>``, so that a message names the part that differs."""
    out = []
    for setting, held, ref in pairs:
        if hasattr(held, "_fields") and type(held) is type(ref):
            out += [(f"{setting}.{k}", getattr(held, k), getattr(ref, k)) for k in held._fields]
        else:
            out.append((setting, held, ref))
    return out


def _held_places(conf: ConfiguredLink) -> tuple:
    """The blocks the sheet's run reads, by place: ``({place: name}, [(path, {place: name}), ...])`` for the through path and each
    crosstalk path, as row 6 places them (a block it refuses is in none)."""
    link = conf.link
    declared = frozenset(r["element"] for r in (conf.placed.record if conf.placed is not None else ()))

    def ignore(name, why):
        return None

    through = {_THROUGH[k][0]: n for k, n in _placed(link.through, link, _THROUGH, ignore, "the through path", declared).items()}
    paths = [(a, {_CROSSTALK[k][0]: n for k, n in _placed(a.blocks, link, _CROSSTALK, ignore, "", declared).items()}) for a in link.aggressors]
    return through, paths


def unread_settings(conf: ConfiguredLink, par: Parameters | None = None) -> tuple:
    """The settings of a sheet's link that :func:`lower` would leave out: each compared setting of a block the sheet's run reads that holds
    another value than the sheet's reference link's (module notes, row 7).

    The reference is :func:`~linkelf.system.reference.reference_link`'s block at the same place, built from the parameters the run takes
    (``par``), so a value a row of the mapping table reads from the link is the link's there, and equal. A search's own settings are not
    compared, nor what configure's noise placement set, nor a field that changes nothing at the block's other
    settings; a VGA and an ADC, which the reference link leaves out, are compared with the sheet's ADC chain's.

    Parameters
    ----------
    conf : ConfiguredLink
        Configured with a profile that holds a whole sheet.
    par : Parameters, optional
        The parameters the sheet's run takes, with the link's values the rows read (as :func:`lower` makes them). Default: made here.

    Returns
    -------
    tuple of UnreadSetting
        In the order of the paths, then of each block's fields. Empty on a sheet's own link at any settings a search chose
        (:func:`~linkelf.system.reference.to_time_domain_settings`).

    Raises
    ------
    ValueError
        With no ``par``: a channel that is not the sheet's.

    Examples
    --------
    >>> from linkelf.blocks import DecisionFeedback, Link, PamTransmitter, Sampler
    >>> from linkelf.core.types import TimeBase
    >>> from linkelf.system import configure
    >>> par = Parameters()
    >>> par.signal.samples_per_ui, par.signal.ui_s, par.signal.n_levels, par.ctle.include, par.ffe.use = 8, 1e-10, 2, 0, False
    >>> par.tx.a_v = par.tx.a_fe = par.tx.a_ne = np.array([1.0])
    >>> par.package.worst_case_port_z = 0
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> link = Link.chain(PamTransmitter("tx", tb, n_levels=2, jitter_mode="pulse", jitter_point="symbol", jitter_rj_ui=0.01),
    ...                   Sampler("sampler", tb, phase_samples=4),
    ...                   DecisionFeedback("dfe", np.array([-1.0, 1.0]), tb))
    >>> [(s.block, s.setting, s.held, s.reference, s.read_by) for s in unread_settings(configure(link), par)]
    [('tx', 'jitter_rj_ui', 0.01, 0.0, 'walk')]
    """
    from linkelf.system.reference import _crosstalk_lead, _reference_blocks, _sheet_timebase

    par = _run_parameters(conf) if par is None else par
    row = _context(conf, par).row
    ref = _reference_blocks(par, row, ctle_parts=True)
    tb = _sheet_timebase(par)
    link = conf.link
    through, paths = _held_places(conf)
    chain = _profile_chain(conf.profile)
    out = []
    for place, name in through.items():
        block = link.blocks[name]
        if place == "channel":
            out += _differences(name, block, _channel_reference(par, "thru"), conf, _section_named(conf))
        elif place == "VGA":
            out += _differences(name, block, _chain_vga(block, chain, tb), conf, {k for k, n in _VGA_NAMES.items() if _named(conf.profile, (n,))})
        elif place == "ADC":
            out += _differences(name, block, AdcQuantizer(block.name, tb, block.n_bits, block.full_scale_v, block.clip_backoff_db), conf)
        elif place == "precoding decoder":
            out += _differences(name, block, RxPrecodingDecoder(block.name, tb, int(par.signal.n_levels)), conf)
        elif place == "CTLE" and ref["CTLE"] is not None:            # a shelf of its own (CL120d): its index is the search's
            want = {**_defaults(Ctle), **ref["CTLE"], "timebase": tb}
            out += _differences(name, block, want, conf, {"shelf_index"} if ref["CTLE"]["shelf_index"] is not None else set())
        elif place == "transmitter":           # one that states no jitter leaves the sheet's to the sheet's run
            out += _differences(name, block, ref[place], conf, _JITTER_FIGURES if _states_no_jitter(block) else set())
        elif ref.get(place) is not None:
            out += _differences(name, block, ref[place], conf)
    for i, (path, held) in enumerate(paths, start=1):
        lead = dict(zip(("transmitter", "delay"), _crosstalk_lead(par, row, i, path.kind)))
        for place, name in held.items():
            block = link.blocks[name]
            if place == "channel":
                out += _differences(name, block, _channel_reference(par, path.kind), conf, _section_named(conf))
            else:
                out += _differences(name, block, lead[place], conf, crosstalk=True)
    return tuple(out)


#: a transmitter's random and dual-Dirac jitter, which a sheet's reference link holds as its sigma_RJ and A_DD
_JITTER_FIGURES = frozenset({"jitter_rj_ui", "jitter_dd_ui"})


def _states_no_jitter(block) -> bool:
    """Whether a through transmitter states no random or dual-Dirac jitter. The sheet's run takes the sheet's sigma_RJ
    and A_DD through the annex's term whatever the link holds, and a link that states none is taken as leaving them to it, as before
    the reference link held them; its own runs say they reach no block (JitterNotTakenWarning). One that states other figures than the
    sheet's is refused: the sheet's run would not take them."""
    return not float(block.jitter_rj_ui) and not float(block.jitter_dd_ui)


def _defaults(kind) -> dict:
    """The init fields of a block type that have defaults, at them."""
    out = {}
    for f in dataclasses.fields(kind):
        if f.init and f.default is not dataclasses.MISSING:
            out[f.name] = f.default
        elif f.init and f.default_factory is not dataclasses.MISSING:
            out[f.name] = f.default_factory()
    return out


def _section_named(conf: ConfiguredLink) -> set:
    """A PackagedChannel's truncation settings that the profile names, which configure holds."""
    return {k for k, names in _SECTION_NAMES.items() if _named(conf.profile, names)}


def _chain_vga(block, chain, timebase):
    """The VGA the sheet's ADC chain stands for (row 6): a flat gain with the chain's limits, on the sheet's grid. Its gain is the
    block's: the chain's (configure holds a given one; a solved one is the run's)."""
    limits = (-np.inf, np.inf, 0.0) if not chain else (chain.min_db, chain.max_db, chain.step_db)
    return Vga(block.name, timebase, block.gain_db, *limits)


def _run_parameters(conf: ConfiguredLink, table: BindingTable = SHEET_BINDINGS) -> Parameters:
    """The parameters a sheet's run takes from a configured link: the sheet's, with what follows from them and what the rows read."""
    return _settle(CP.derive_parameters(lowered_parameters(conf, table=table)), conf, table)


# ------------------------------------------------------------------ what the sheet's run runs and the link lacks

def _signal_free(par: Parameters, files: ChannelFiles) -> bool:
    """Whether the sheet's run is of return loss alone, with no signal path: ``ERL_ONLY``, or a two-port file among the channels it opens
    (a reflection, as the run takes it), unless its input is in the time domain."""
    s2p = any(str(f).lower().endswith(".s2p") for f in (files.thru, *files.fext, *files.next) if f)
    return bool(truth(par.report.erl_only)) or (s2p and not truth(par.file.td_input))


def missing_blocks(conf: ConfiguredLink, par: Parameters | None = None, *, files: ChannelFiles | None = None) -> tuple:
    """What the sheet's run runs that the link lacks, each with why (module notes, row 8): the blocks the sheet's reference link
    (:func:`~linkelf.system.reference.reference_link`) holds that the link's through path does not, by type.

    The reference link always holds a transmitter and a sampler. On a sheet whose run has a signal path it also holds a CTLE when the
    sheet has one (INCLUDE_CTLE), an Rx FFE when it has one, and a DFE, and on a link with a channel one crosstalk path per crosstalk
    file the run opens. A run of return loss alone (``ERL_ONLY``, or a two-port file: a return-loss sheet's link is a transmitter and a
    sampler) runs none of those. A link with no :class:`~linkelf.blocks.channel.PackagedChannel` takes its channel and its crosstalk from the
    files given to :func:`lower`, so no crosstalk path is asked of it.

    Parameters
    ----------
    conf : ConfiguredLink
    par : Parameters, optional
        The sheet's (:func:`lowered_parameters`). Default: read here.
    files : ChannelFiles, optional
        The files the run opens. Default: the link's (:func:`channel_files`).

    Returns
    -------
    tuple of (str, str)
        ``(what, why)``; empty on a sheet's own link.

    Examples
    --------
    >>> from linkelf.blocks import Link, PamTransmitter, Sampler
    >>> from linkelf.core.types import TimeBase
    >>> from linkelf.profiles.design import design_profile
    >>> from linkelf.system import configure
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> conf = configure(Link.chain(PamTransmitter("tx", tb, n_levels=2), Sampler("smp", tb, phase_samples=4)))
    >>> par = Parameters()
    >>> par.ctle.include, par.ffe.use, par.report.erl_only, par.file.td_input = 1, False, 0, False
    >>> for what, why in missing_blocks(conf, par, files=ChannelFiles("thru.s4p")):
    ...     print(what, "|", why)
    CTLE | the sheet has one (INCLUDE_CTLE 1), so its run runs one, and the through path holds none
    DFE | the sheet's run slices with its DFE (N_b taps, none or more), and the through path holds none
    >>> missing_blocks(conf, par, files=ChannelFiles("thru.s2p"))         # return loss alone
    ()
    """
    link = conf.link
    par = lowered_parameters(conf) if par is None else par
    files = channel_files(conf) if files is None else files
    on = [link.blocks[n] for n in link.through]

    def lacks(kind) -> bool:
        return not any(isinstance(b, kind) for b in on)

    out = [(what, "every sheet's reference link holds one, and the through path holds none") for what, kind in
           (("transmitter", PamTransmitter), ("sampler", Sampler)) if lacks(kind)]
    if _signal_free(par, files):
        return tuple(out)
    if par.ctle.include == 1 and lacks(Ctle):
        out.append(("CTLE", "the sheet has one (INCLUDE_CTLE 1), so its run runs one, and the through path holds none"))
    if truth(par.ffe.use) and lacks(SymbolFFE):
        out.append(("Rx FFE", "the sheet has one, so its run runs one, and the through path holds none"))
    if lacks(DecisionFeedback):
        out.append(("DFE", "the sheet's run slices with its DFE (N_b taps, none or more), and the through path holds none"))
    if not lacks(PackagedChannel):
        for kind, given in (("fext", files.fext), ("next", files.next)):
            have = sum(1 for a in link.aggressors if a.kind == kind and isinstance(link.blocks[a.blocks[-1]], PackagedChannel))
            if have < len(given):
                out.append((f"{kind} crosstalk", f"the run opens {len(given)} {kind} file{'s' if len(given) != 1 else ''} and the link holds "
                                                 f"{have} {kind} path{'s' if have != 1 else ''} with a PackagedChannel"))
    return tuple(out)


def _adc_chain(profile, quirk_set, par):
    """The run's :class:`~linkelf.core.signal.ams.adc.AdcChain`, and whether its clipping model was turned off: the reference
    code's switches force it off."""
    from linkelf.engines.statistical.setup import SetupError

    try:
        chain = adc_chain_from_profile(profile)
    except ProfileConflict as e:
        raise SetupError(str(e)) from e
    forced = chain is not None and chain.clipping != "off" and quirk_set == ComQuirks.com_4p17p0()
    if forced:
        chain = chain._replace(clipping="off") if chain.full_scale_v is not None else None
    if chain is not None and par.rx.n_qb == 0:
        raise SetupError(f"the profile {profile.name!r} sets the ADC's range or clipping, but the run has no ADC (N_qb = 0)")
    return chain, forced


def lower(conf: ConfiguredLink, *, table: BindingTable = SHEET_BINDINGS, files: ChannelFiles | None = None, noise_file: str | Path | None = None,
          base_dir: str | Path | None = None, config_file: str = "", command: dict | None = None, mmse_tap_limits: str = "sequential",
          _quirks=None, workers: int | None = None, annex: str | None = None, text_switches=None):
    """The statistical engine's input from a configured link.

    Parameters
    ----------
    conf : ConfiguredLink
        Configured with a profile that holds a whole sheet (:func:`~linkelf.system.reference.reference_link` builds such a link).
    table : BindingTable, default SHEET_BINDINGS
    files : ChannelFiles, optional
        Default: the files of the link's channel (:func:`channel_files`). For a link with no channel: what the run should open. For
        a link with a channel they are compared with its channels' files (module notes, row 3), relative to ``base_dir``.
    noise_file : str or Path, optional
        The noise path of a sheet that calibrates a receiver, which a link does not hold as crosstalk.
    base_dir : str or Path, optional
        Default: the current directory; files named by a full path do not need it.
    config_file : str
        What the results call the config (the report's ``config_file`` and the end of the provenance's ``profiles``). Empty, the
        default: the sheet the profile was read from, as its entries' sources name it (its file name, or the label it was read with).
    command : dict, optional
        As for :func:`lowered_parameters`.
    mmse_tap_limits, workers, annex, text_switches
        As for :func:`~linkelf.engines.statistical.setup.sheet_setup`.

    Returns
    -------
    linkelf.engines.statistical.setup.SheetSetup

    Raises
    ------
    NotImplementedError
        A stage only a time-domain run takes (a sinusoidal interferer), with the walk's message; a block the sheet's run would leave
        out (:func:`unread_blocks`: what no row reads and the sheet's reference link does not hold, decided by type and place, see the
        module notes, row 6), a channel whose file the ``files`` given leave out (row 3), or a block it would run that the link
        lacks (:func:`missing_blocks`, row 8), naming each; then a setting of
        a block it reads that holds another value than the sheet's reference link's (:func:`unread_settings`, row 7), naming the block,
        the setting, both values and whether a walk reads it; each with whether a walk takes the link.
    ValueError
        No whole sheet, a tap no row names, or a channel that is not the sheet's.
    linkelf.engines.statistical.setup.SetupError
        As for :func:`~linkelf.engines.statistical.setup.sheet_setup`, a limit that excludes a value, a modulation that is not the sheet's,
        or an annex that contradicts the profile's.
    """
    from linkelf._reference import as_com_quirks
    from linkelf.engines.statistical.setup import SheetSetup, SetupError
    from linkelf.engines.statistical.walk import precoding_stages, refuse_time_domain_stages

    refuse_time_domain_stages(conf.link)                                 # what a walk refuses, with its message
    try:
        par = lowered_parameters(conf, table=table, command=command)
    except ProfileConflict as e:
        raise SetupError(str(e)) from e
    given = () if files is None else _unread_files(conf, files, base_dir)     # the files given against the link's channels
    files = channel_files(conf) if files is None else files
    _refuse_unread(conf, par, files, given)           # the blocks it would leave out and those it runs and the link lacks
    if "modulation" in conf.profile.parameters and conf.profile.value("modulation") != modulation_name(par.signal.n_levels):
        raise SetupError(f"the profile {conf.profile.name!r} is {conf.profile.value('modulation')}, the sheet {modulation_name(par.signal.n_levels)}")
    n_fext, n_next = len(files.fext), len(files.next)
    calibrating = noise_file is not None
    if calibrating and par.calibration.rx == 1:
        n_fext += 1
    par.file.n_next, par.file.n_fext = float(n_next), float(n_fext)
    par.file.n_files = float(n_fext + n_next + 1 + (1 if calibrating and par.calibration.psd == 1 else 0))
    par.display.save_keyword_file = 0
    par = _settle(CP.derive_parameters(par), conf, table)
    _refuse_settings(conf, par)                       # the settings of its blocks it would leave out
    if conf.space is not None and conf.space.scenarios:                # a scenario the space does not list is not run
        rows = [int(next(v for k, v in s.settings.items() if k.endswith(".package_case"))) + 1 for s in conf.space.scenarios]
        if rows != [int(k) for k in np.ravel(par.package.case_select)]:
            par.package.case_select = np.array(rows, dtype=float)
    listed: Sequence = [str(f) for f in (files.thru, *files.fext, *files.next, *((noise_file,) if calibrating else ()))]
    quirk_set = as_com_quirks(_quirks)
    chain, forced = _adc_chain(conf.profile, quirk_set, par)
    try:
        methods = profile_methods(conf.profile)
    except ProfileConflict as e:
        raise SetupError(str(e)) from e
    named = config_file or _sheet_named(conf.profile)                    # what the results call the sheet
    return SheetSetup(par, named, listed, n_fext, n_next, Path.cwd() if base_dir is None else Path(base_dir), {}, mmse_tap_limits, quirk_set,
                    workers, annex, methods, conf.record, chain, forced, text_switches=text_switches,
                    precoded=precoding_stages(conf.link))                    # taken as off, with the walk's warning
