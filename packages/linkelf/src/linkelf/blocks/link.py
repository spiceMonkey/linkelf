"""The link: which blocks a system has and how they connect.

A link is a small graph:

- **blocks**, each with a unique name;
- the **through path**: the ordered block names from transmitter to receiver;
- **aggressor paths** (crosstalk): each aggressor's own blocks (its transmitter and its
  crosstalk channel), summed into the through path at the input of a named block; everything
  from that block on is shared with the victim;
- **adapters**: the adaptation algorithms that set its blocks (:mod:`linkelf.engines.adapters`). They are not
  blocks and sit on no path, and a name is unique among blocks and adapters together;
- **setting routes** (closed-loop mode only): which block or adapter sends :class:`SettingUpdate` values to
  which block, with a declared latency;
- **feeds**: side chains into a block's named second input, ``{"mzm.carrier": ("laser", "coupler")}``: an
  external modulator's carrier comes from a laser and a coupler. A side chain starts with a source, a block that takes no
  input, and its blocks are on no other path. :meth:`add_feed` adds one, and ``Link.chain(..., feeds=...)`` builds a link
  with them. A side chain may instead carry an aggressor's own symbols (``add_feed(..., symbols_of=...)``): it
  starts with a block that takes symbols, a transmitter, and the time-domain engine gives it the symbols that aggressor's path
  sends, so a block on the victim's light driven by a neighbour's data (a transmit bus's other modulator rings) is driven by
  the same data as that neighbour's own path.

**Domains.** Every block says what it takes and gives, V, A or an optical field (``input_domain`` and ``output_domain``
of :class:`~linkelf.blocks.base.Block`). A link checks every connection when it is built, the through path, each
aggressor's join and each side chain into its input, and refuses a mismatch with a :class:`LinkError` that names both
blocks: a fiber after a TIA, a voltage into a TIA, a laser on an electrical input. A run of network blocks counts as one
section, from its source's unit to its load's. A block whose second input nothing feeds, a modulator with no carrier, is
refused by :meth:`check`, so a link can be built first and fed after.

Noise needs nothing extra here: a block that realizes noise declares it, and the rest are declarations a
run places (:func:`~linkelf.blocks.noise.place_noise`).

**The engines.** Both engines take a link, configured by :func:`~linkelf.system.config.configure` and run by
:func:`~linkelf.system.run.run_system` (or the engine's own ``run``), at the settings its blocks hold unless an optimizer is
given:

- the **time-domain engine** runs the blocks' process views in signal order, chunk by chunk, and counts errors
  (:class:`~linkelf.engines.timedomain.engine.TimeDomainEngine`);
- the **statistical engine** walks the blocks' stages to a COM figure through the pulse, which describes a link while every
  curve of it is linear (:func:`~linkelf.engines.statistical.walk.walk`). A link with any other curve, an optical link's square
  law or a driver's compression, is refused with its curved blocks named, and so is a block that only the time
  domain can run: the time-domain engine runs both;
- a **sheet's link**, the one :func:`~linkelf.system.reference.reference_link` builds from a COM config sheet and its channel
  files, is lowered by the statistical engine's run to the sheet's setup (:func:`~linkelf.system.lower.lower`), whose search
  of the reference receiver's settings is the sheet's.

:meth:`Link.check` lists, for either engine, what a link lacks to run there.

**Network sections.** S-parameter blocks have no transfer function of their own. Adjacent
blocks with a two-port view form one section on their path, with a termination at each end; a block
without that view ends the section. The source is a :class:`~linkelf.blocks.network.TxPort` at the head of
the run, or the ``output_port`` of the block before it. The load is an
:class:`~linkelf.blocks.network.RxPort` at the end of the run, or the ``input_port`` of the block after it.
With neither, that end is matched to the reference, and a source is Thevenin and a load senses voltage.
:meth:`Link.network_spans` finds the sections, each path by itself, so an aggressor path has its own, and
:meth:`Link.with_sections` puts one :class:`~linkelf.blocks.network.NetworkSection` in place of each. Both engines do that
at the start of a run, with the truncation of the run's profile (:func:`~linkelf.profiles.design.section_rules`, a design profile keeps the slow tail to 1e-5 of the peak, at most 4096 UI); called with no ``rules``, ``with_sections``
truncates as with no profile, at 1e-3, so its sections can differ from a run's (and a link that holds sections runs with
them), and ``with_sections(rules=section_rules(profile))`` gives the run's. A section is cascaded in both modes when a block in it has ``ports=4``, and ``with_sections(ports=2)`` takes
the differential part of the same blocks.

**A link is data.** Its structure can change, so it is edited and read, not fixed in code: :meth:`Link.with_settings`
changes knobs, :meth:`Link.insert`, :meth:`Link.remove` and :meth:`Link.replace` change the blocks, each giving a new
link, and :meth:`Link.to_spec` and :meth:`Link.from_spec` turn it into plain JSON and back. A link keeps what was done
to its structure in ``edits``, a bypass included, and a run says so, since it is then no longer the link a profile
describes and makes no compliance claim. A bypassed block stays in the link, so the noise streams of the others stay as
they are; removing one moves them.

A link is the structure; a profile holds the values (data rate, modulation, limits), and
:func:`~linkelf.system.config.configure` puts them on the blocks; :func:`~linkelf.system.run.run_system` runs the result on an
engine, at those settings unless it is given an optimizer; the stimulus (pattern, length, seed) is a run input.
"""

from __future__ import annotations

import dataclasses
import math
import warnings
from dataclasses import dataclass, field
from typing import Literal, Mapping

import numpy as np

from linkelf.blocks.analog import TxFrontEndDoubleCountWarning
from linkelf.blocks.base import NETWORK_VIEWS, Block
from linkelf.blocks.network import FrontEndBeyondDataWarning, NetworkSection
from linkelf.blocks.optical.detection import FrontEndDoubleCountWarning
from linkelf.blocks.spec import decode, encode
from linkelf.warn import LinkElfWarning

__all__ = ["AggressorPath", "SettingRoute", "NetworkSpan", "Link", "LinkError"]


class LinkError(ValueError):
    """A link that cannot be run as asked; the message lists every problem found."""


@dataclass(frozen=True)
class AggressorPath:
    """A crosstalk path of a link: an aggressor's own blocks, summed into the through path at the input of a block.

    Built by :meth:`Link.add_aggressor`. Everything from ``join_before`` on is shared with the victim, so the path holds only
    what is the aggressor's: usually its transmitter and its crosstalk channel.

    Attributes
    ----------
    name : str
        The path's name, unique on the link; :meth:`Link.insert` and the other editing methods take it as ``path``.
    blocks : tuple of str
        The aggressor's own blocks, in signal order, each on no other path.
    join_before : str
        The through-path block at whose input the path is summed in.
    kind : {"fext", "next"}, default "fext"
        Far-end or near-end crosstalk. The statistical engine sums each kind's interference by itself before it adds the two,
        and a sheet's link takes the path's channel file, amplitude and timing by it.
    """

    name: str
    blocks: tuple[str, ...]
    join_before: str
    kind: Literal["fext", "next"] = "fext"


@dataclass(frozen=True)
class SettingRoute:
    """Where a block's or an adapter's setting updates go, in a closed-loop time-domain run.

    Built by :meth:`Link.add_route`. A statistical run refuses a link with routes: it takes settings from profiles or solves
    them (:meth:`Link.check`).

    Attributes
    ----------
    source : str
        The block or adapter that sends the update, such as a receiver's training logic.
    target : str
        The block that applies it, such as a transmitter's FFE.
    setting : str
        What is sent, the name the source gives it, such as ``"tx_taps"``; an adapter's ``sets`` maps it to the target's knob
        (:meth:`Link.adapter_sets`).
    latency_ui : float or None, default None
        The declared latency, in UI, positive; None: added up from the blocks on the route (:meth:`Link.route_latency_ui`).
    """

    source: str
    target: str
    setting: str
    latency_ui: float | None = None


@dataclass(frozen=True)
class NetworkSpan:
    """Where a network section sits on a path."""

    path: str                           # "through", or the aggressor's name
    names: tuple[str, ...]              # its adjacent blocks in signal order, port blocks included
    source: object = None               # the TxPort that drives it; None: matched, Thevenin
    load: object = None                 # the RxPort that closes it; None: matched, voltage sensed

    @property
    def section_name(self) -> str:
        """The name of the section: the block's own for one block, ``"first..last"`` for several."""
        return self.names[0] if len(self.names) == 1 else f"{self.names[0]}..{self.names[-1]}"


def _views(el) -> frozenset:
    return getattr(el, "views", frozenset())


#: a circuit TIA's Norton source at least this many times its R_F, and its load at most 1 / this of the source
_CIRCUIT_SOURCE_MIN_R_F = 100.0


def _circuit_tia_problems(link: "Link") -> list[str]:
    """Why a TIA built from its circuit cannot end the network section it ends.

    The circuit's Z_T and its noise gains hold for a high-impedance current source at its summing node with every capacitance in its
    C_T (:class:`~linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia`). A section before it is that source only when it has no
    pieces, its source is a Norton :class:`~linkelf.blocks.network.TxPort` with no capacitance, not read from a file, and of at
    least 100 R_F, and its load (the TIA's ``input_port`` or an RxPort before it) has no capacitance, no file and at most 1 % of the
    source's resistance, so the source keeps at most 1 % of the current. Anything else changes the source admittance the circuit's
    transfer and noise depend on, which the circuit does not take: the form. A circuit TIA after a block that
    gives a current (a photodiode) ends no section and is not checked."""
    out = []
    for path in (link.through, *(a.blocks for a in link.aggressors)):
        names = tuple(path)
        for span in link._spans_of("", names):
            stop = names.index(span.names[-1]) + 1
            el = link.blocks.get(names[stop]) if stop < len(names) else None
            circuit = getattr(el, "circuit", None)
            if circuit is None:
                continue
            if getattr(el, "pin_form", False):
                # referred to its pin: any section, ended at its own port, whose impedance is the circuit's Z_in
                if span.load is not el.input_port:
                    out.append(f"{el.name!r} is built from its circuit referred to its pin, so the section {span.section_name!r} must end "
                               f"at its own port, the circuit's Z_in; the RxPort block {span.load.name!r} before it would end it instead: "
                               "take that block out")
                continue
            why = []
            src, load = span.source, span.load
            r_s = None                                          # the Norton source's resistance, where it has one
            if src is None or getattr(src, "kind", "") != "norton":
                why.append("its source is not a Norton TxPort (a current source)")
            elif getattr(src, "path", None) is not None:
                why.append(f"its source {src.name!r} is read from a file")
            else:
                r_s = float(getattr(src, "r_ohm", None) or 0.0)
                if float(getattr(src, "c_f", 0.0) or 0.0) > 0:
                    why.append(f"its source {src.name!r} carries {src.c_f * 1e15:g} fF")
                if not r_s >= _CIRCUIT_SOURCE_MIN_R_F * circuit.r_f_ohm:
                    why.append(f"its source {src.name!r} is {r_s:g} ohm, below {_CIRCUIT_SOURCE_MIN_R_F:g} R_F = "
                               f"{_CIRCUIT_SOURCE_MIN_R_F * circuit.r_f_ohm:g} ohm, so it takes a share of the current")
            pieces = [m for m in span.names if "two_port" in _views(link.blocks[m]) and getattr(link.blocks[m], "side", "") == ""]
            if pieces:
                why.append(f"{', '.join(repr(m) for m in pieces)} lie between the source and the TIA")
            if load is not None and getattr(load, "path", None) is not None:
                why.append(f"its load {load.name!r} is read from a file")
            elif load is not None:
                if float(getattr(load, "c_f", 0.0) or 0.0) > 0:
                    why.append(f"its load {load.name!r} carries {load.c_f * 1e15:g} fF")
                r_l = float(getattr(load, "r_ohm", None) or 0.0)
                if r_s is not None and r_l > r_s / _CIRCUIT_SOURCE_MIN_R_F:
                    why.append(f"its load {load.name!r} is {r_l:g} ohm, above 1 % of its source's {r_s:g} ohm, so the source "
                               "takes a share of the current")
            if why:
                out.append(f"{el.name!r} is built from its circuit, whose transfer and noise hold for a high-impedance current source "
                           f"at its summing node with every capacitance in its C_T, and the section {span.section_name!r} it ends is "
                           f"not that: {'; '.join(why)}. Give it a Norton TxPort of at least {_CIRCUIT_SOURCE_MIN_R_F:g} R_F with no "
                           "capacitance, no pieces, and a load with no capacitance and at most 1 % of the source's resistance (the "
                           "photodiode's and the input's capacitance in the circuit's c_pd_f and c_in_f), or a behavioural TIA; or "
                           "refer the circuit to its pin, Tia.from_shunt_feedback(..., port=...) with no photodiode capacitance in it, "
                           "which takes any section")
    return out


#: how far a stated loading may differ from the next block's input capacitance before the link says so
LOADING_MISMATCH_RTOL = 1e-9


def _resolved_loadings(link: "Link") -> tuple[dict, list]:
    """Each block's loading taken from the next block's input on the through path, from the last block back:
    a block with a ``loading`` field still None is given the next block's ``input_load_f``, the capacitance its circuit
    presents (the topology contract's member); a stated loading that differs from it is kept and said, ``(block's name, text)``.
    Only where the next block has a circuit offering a capacitance above 0. A loading is filled only on a block of its system level
    (no circuit yet), for :meth:`with_circuit <linkelf.blocks.analog.Ctle.with_circuit>` to derive from; a block with a circuit keeps
    it (one given by its values holds its own C_L; one derived holds the loading it was derived for, compared here)."""
    out, said = {}, []
    names = link.through
    for k in range(len(names) - 2, -1, -1):
        here = out.get(names[k], link.blocks[names[k]])
        nxt = out.get(names[k + 1], link.blocks[names[k + 1]])
        make = getattr(here, "_loading_for", None)
        c_next = getattr(nxt, "input_load_f", None)
        if make is None or c_next is None or not c_next > 0:
            continue
        if here.loading is None:
            if getattr(here, "circuit", None) is None:      # a circuit given by its values holds its own C_L: left as it is
                out[here.name] = dataclasses.replace(here, loading=make(c_next))
        else:
            stated = float(here._loading_capacitance())
            if abs(stated - c_next) > LOADING_MISMATCH_RTOL * c_next:
                said.append((here.name, f"{here.name}: its stated loading, {stated:.6g} F, is not what {nxt.name}'s input presents, "
                                        f"{c_next:.6g} F (its input_load_f); the stated value is kept"))
    return out, said


def _pin_sources(link: "Link") -> tuple[dict, list]:
    """Each TIA referred to its pin at the end of a network section, given what its pin sees looking back: the
    section's pieces closed by its source, for its noise; and ``(TIA's name, text)`` for each whose source side is read from files
    whose data end below its front end's -3 dB point or resonance (:class:`~linkelf.blocks.network.FrontEndBeyondDataWarning`).
    Empty where there is none, which is every link without a pin-form TIA."""
    if not any(getattr(b, "pin_form", False) for b in link.blocks.values()):
        return {}, []
    from linkelf.blocks.network import _SourceSide

    out, said = {}, []
    for path in (link.through, *(a.blocks for a in link.aggressors)):
        names = tuple(path)
        for span in link._spans_of("", names):
            stop = names.index(span.names[-1]) + 1
            el = link.blocks.get(names[stop]) if stop < len(names) else None
            if not getattr(el, "pin_form", False) or span.load is not el.input_port:
                continue
            pieces = tuple(link.blocks[m] for m in span.names if "two_port" in _views(link.blocks[m]))
            z0 = float(getattr(span.source, "z0_ohm", None) or getattr(el.input_port, "z0_ohm", 50.0))
            side = _SourceSide(pieces, span.source, z0, span.section_name, 0.5 / el.timebase.dt_s)
            out[el.name] = el.at_source(side)
            text = _front_end_beyond_data(el, side, span.source)
            if text is not None:
                said.append((el.name, text))
    return out, said


def _front_end_beyond_data(tia, side, source) -> str | None:
    """:class:`~linkelf.blocks.network.FrontEndBeyondDataWarning`'s text for a pin-form TIA whose source side is read from files
    whose data end below its front end's -3 dB point or its resonance, else None. The front end
    is the photocurrent's response to the TIA's output, the section's transfer to the TIA's pin times its transimpedance, read on
    the files' data alone (no extension): its -3 dB point is beyond them where it has not fallen 3 dB from its lowest point by the
    last, its resonance where it is still rising there."""
    grid = side._measured()
    if grid is None or grid.size < 2:
        return None
    from linkelf.blocks.network import network_section

    f = np.asarray(grid, dtype=float)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        h = np.abs(network_section(side.pieces, source, tia.input_port, f).h * tia.z_t_sampled(f))
    if not (np.isfinite(h).all() and h[0] > 0):
        return None
    reasons = []
    if not (h < h[0] / math.sqrt(2.0)).any():
        reasons.append(f"its -3 dB point (the response {20 * math.log10(h[-1] / h[0]):+.2f} dB at the data's end)")
    if h[-1] > h[-2]:
        reasons.append("its resonance (the response still rising at the data's end)")
    if not reasons:
        return None
    return (f"{tia.name}: its source side's file data end at {f[-1] / 1e9:g} GHz, below its front end's "
            f"{' and '.join(reasons)}: beyond them the response and the TIA's noise rest on the files' extension by the section's "
            "rules, not on data; give files whose data reach past both")


def _front_end_double_counts(link: "Link") -> list[tuple]:
    """``(photodiode, text)`` for each place a photodiode's or a TIA's front end is given twice (the
    pairings are :class:`~linkelf.blocks.optical.FrontEndDoubleCountWarning`'s)."""
    from linkelf.blocks.optical.detection import Photodetector

    out = []
    for path in (link.through, *(a.blocks for a in link.aggressors)):
        names = tuple(path)
        spans = {s.names[0]: s for s in link._spans_of("", names)}
        for i, n in enumerate(names):
            pd = link.blocks.get(n)
            if not isinstance(pd, Photodetector) or pd.bypass:
                continue
            nxt = names[i + 1] if i + 1 < len(names) else None
            span = spans.get(nxt)
            if span is None and isinstance(link.blocks.get(nxt), NetworkSection):
                continue                                 # its section is built: it was checked as its pieces

            def say(text, pd=pd):
                out.append((pd, text))

            src = span.source if span is not None else None
            after = None
            if span is not None:
                stop = names.index(span.names[-1]) + 1
                after = link.blocks.get(names[stop]) if stop < len(names) else None
            elif nxt is not None:
                after = link.blocks.get(nxt)
            port_c = float(getattr(src, "c_f", 0.0) or 0.0) if src is not None and getattr(src, "path", None) is None else None
            if pd.c_pd_f is None:
                if pd.bandwidth_hz is not None and pd.transit_time_s is None and src is not None and (port_c is None or port_c > 0):
                    held = "a file" if port_c is None else f"{port_c * 1e15:g} fF"
                    say(f"{pd.name}: its bandwidth_hz is the lumped form, RC and transit time as one, and the section after it has "
                               f"its source {src.name!r} holding {held}: the diode's RC is counted twice. Give the photodiode its circuit "
                               "(c_pd_f, r_sh_ohm, and bandwidth_hz as its total into 50 ohm) and its port from "
                               "output_circuit(), or a port with no capacitance")
            else:
                if src is None or getattr(src, "kind", "") != "norton":
                    if pd.c_pd_f > 0:
                        say(f"{pd.name}: it holds its circuit (c_pd_f {pd.c_pd_f * 1e15:g} fF) but no Norton port after it carries "
                                   "it, so C_PD is left out: put its output_circuit() right after it")
                elif port_c is None or not (np.isclose(port_c, pd.c_pd_f, rtol=1e-12, atol=0.0)
                                            and np.isclose(float(src.r_ohm), float(pd.r_sh_ohm), rtol=1e-12, atol=0.0)):
                    say(f"{pd.name}: its circuit (c_pd_f {pd.c_pd_f * 1e15:g} fF, r_sh_ohm {pd.r_sh_ohm:g}) is not its port "
                               f"{src.name!r}'s ({'a file' if port_c is None else f'{port_c * 1e15:g} fF, {float(src.r_ohm):g} ohm'}): "
                               "C_PD may be counted twice or not at all; build the port with output_circuit()")
            circuit = getattr(after, "circuit", None)
            lumped = pd.c_pd_f is None and pd.transit_time_s is None and pd.bandwidth_hz is not None    # RC and transit as one
            if circuit is not None and circuit.c_pd_f > 0 and lumped:
                say(f"{after.name}: its circuit holds a photodiode's capacitance (c_pd_f {circuit.c_pd_f * 1e15:g} fF) and {pd.name} is "
                    "in its lumped form (bandwidth_hz, RC and transit time as one), whose pole holds the diode's RC too: C_pd in two "
                    "places. Give the photodiode its transit term alone (transit_time_s), or its circuit (c_pd_f, r_sh_ohm) with the "
                    "TIA referred to its pin")
            quoted = getattr(after, "quoted_source", None)
            if quoted is not None and circuit is None and lumped and span is None:
                say(f"{after.name}: its figures were quoted with a source ({quoted.c_pd_f * 1e15:g} fF at its pin) and already hold its "
                    f"capacitance, and {pd.name} is in its lumped form (bandwidth_hz, RC and transit time as one), whose pole holds the "
                    "diode's RC too: the source's capacitance is counted twice. Give the photodiode its transit term alone "
                    "(transit_time_s), or give the TIA from its circuit referred to its pin")
            if circuit is not None and circuit.c_pd_f > 0 and ((pd.c_pd_f or 0.0) > 0 or (port_c or 0.0) > 0):
                say(f"{after.name}: its circuit holds a photodiode's capacitance (c_pd_f {circuit.c_pd_f * 1e15:g} fF) and {pd.name} "
                           "holds its own: C_pd in two places. Refer the TIA to its pin (port=..., no c_pd_f) and keep C_PD on the "
                           "photodiode's port")
            if quoted is not None and circuit is None:
                modelled = (port_c or 0.0) > 0 or (pd.c_pd_f or 0.0) > 0 or (span is not None and any(
                    "two_port" in _views(link.blocks[m]) for m in span.names))
                if modelled:
                    c_link = pd.c_pd_f if pd.c_pd_f is not None else port_c
                    differs = c_link is not None and not np.isclose(c_link, quoted.c_pd_f, rtol=1e-6, atol=0.0)
                    say(f"{after.name}: its figures were quoted with a source ({quoted.c_pd_f * 1e15:g} fF at its pin"
                               f"{f', {quoted.l_bond_h * 1e9:g} nH of bond' if quoted.l_bond_h else ''}) and already hold it, and the "
                               "link models a source before it too, so that source is counted twice"
                               + (f"; the link's ({c_link * 1e15:g} fF) differs from the quoted one, so the figures do not transfer"
                                  if differs else "")
                               + ": give the TIA from its circuit referred to its pin, or leave the source out of the link")
    return out


def _after_summed_powers(blocks: list, feeds: str | None = None) -> list[str]:
    """Why light that is a power with no phase, a multimode or an imaging fiber's sum of its shares or a light-emitting diode's, cannot go into a block that
    acts on the field: one line for each such block of a path, and for a side chain that ``feeds`` a block's input with it. A block whose output is such light says so in
    ``sums_powers``. An imaging fiber, and a multimode one told the light's width, take a light-emitting diode's light, and no other."""
    from linkelf.blocks.optical.fiber import ImagingFiber, MultimodeFiber
    from linkelf.blocks.optical.micro_led import MicroLed
    from linkelf.blocks.optical.passive import Coupler, OpticalAttenuator

    def what(el) -> tuple:
        """Who hands on such light, what it is, and it for short."""
        if isinstance(el, MultimodeFiber):
            return f"the multimode fiber {el.name!r}", "the sum of its colours' and mode groups' powers" if el.light_width_m > 0 else "the sum of its mode groups' powers", "its output is a sum of powers"
        if isinstance(el, ImagingFiber):
            return f"the imaging fiber {el.name!r}", "the sum of its colours' and angles' powers", "its output is a sum of powers"
        return f"the light-emitting diode {el.name!r}", "a power", "its light is a power"

    out, summed, lit = [], None, False
    for el in blocks:
        takes_field, gives_field = el.input_domain == "field", el.output_domain == "field"
        spread = isinstance(el, (MultimodeFiber, ImagingFiber))
        wide = isinstance(el, ImagingFiber) or isinstance(el, MultimodeFiber) and el.light_width_m > 0               # for a diode's light
        plain = (el.bypass or isinstance(el, OpticalAttenuator) or isinstance(el, Coupler) and el.jones is None and el.polarization_loss_db == 0
                 or spread and not el.sums_powers or wide and isinstance(summed, MicroLed))
        if summed is not None and takes_field and gives_field and not plain:
            who, gives, _ = what(summed)
            out.append(f"{el.name!r} acts on the light's field, and {who} before it hands on {gives}, which has no phase: only a photodetector, an attenuator or a coupler of plain loss can follow it"
                       + (" (give the first the whole length)" if spread and type(el) is type(summed) else ""))
        elif wide and lit and summed is None and el.sums_powers:
            out.append(f"{what(el)[0]} spreads the power of a light-emitting diode's light, tens of nanometres wide in very many modes, and the light before it is a field: "
                       + ("a laser's light has light_width_m 0" if isinstance(el, MultimodeFiber) else "give a laser's light a SingleModeFiber or a MultimodeFiber"))
        lit = gives_field and (lit or not takes_field)
        if getattr(el, "sums_powers", False):
            summed = el
        elif not gives_field:
            summed = None                                                # detected: a current from here on
    if summed is not None and feeds is not None:
        who, _, short = what(summed)
        out.append(f"{who} feeds {feeds!r}, which acts on the light's field: {short} and has no phase")
    return out


def _tx_front_end_double_counts(link: "Link") -> list[tuple]:
    """``(block's name, text)`` for each place a transmitter's front end is given twice (the pairings are
    :class:`~linkelf.blocks.analog.TxFrontEndDoubleCountWarning`'s): a transmitter's noise per symbol beside the noise of the driver
    right after it, its own output stage; the transmitter's own edge beside a port's edge on its lane, or right before a driver's
    response; a driver's response quoted into one load and driving another; quoted with its C_out beside a capacitance on its output
    port or on the first shunt element of the piece after it (a package's die pad, a shunt capacitance)."""
    from linkelf.blocks.analog import TxDriver
    from linkelf.blocks.network import TxPort
    from linkelf.blocks.transmitter import PamTransmitter

    def edged(tx) -> bool:
        return isinstance(tx, PamTransmitter) and not tx.bypass and tx.edge is not None and tx.edge.kind != "none"

    def ports(b) -> list:
        """The Thevenin sources a block of the lane holds: itself, a section's source, its output port."""
        if b is None or getattr(b, "bypass", False):
            return []
        return [x for x in (b, getattr(b, "source", None), getattr(b, "output_port", None)) if isinstance(x, TxPort)]

    out = []
    for path in (link.through, *(a.blocks for a in link.aggressors)):
        blocks = [link.blocks.get(n) for n in tuple(path)]
        for tx in (b for b in blocks if isinstance(b, PamTransmitter) and not b.bypass):
            if tx.tx_noise_rms_v > 0 and tx._driver_noise > 0:
                given = "noise_rms_v" if tx.noise_rms_v is not None else "snr_tx_db"
                out.append((tx.name, f"{tx.name}: its noise per symbol ({given}, {tx.tx_noise_rms_v * 1e3:.4g} mV RMS) and the noise of its "
                                     f"driver's FFE's circuit ({tx.tx_ffe.name}, {np.sqrt(tx._driver_noise) * 1e9:.4g} nV/rtHz) are both drawn and added: if "
                                     "the first is the transmitter's total, it holds the driver's already, so that is counted twice: keep "
                                     "one (circuit_noise=False, under train E's rule)"))
        for tx, drv in zip(blocks, blocks[1:]):
            if not (isinstance(tx, PamTransmitter) and isinstance(drv, TxDriver)) or tx.bypass or drv.bypass:
                continue
            forms = drv._noise_forms()
            if tx.tx_noise_rms_v > 0 and forms:
                given = "noise_rms_v" if tx.noise_rms_v is not None else "snr_tx_db"
                out.append((drv.name, f"{tx.name}: its noise per symbol ({given}, {tx.tx_noise_rms_v * 1e3:.4g} mV RMS) and the noise of "
                                      f"{drv.name}, the driver right after it ({', '.join(forms)}), are its output stage's noise at two "
                                      "levels, and both are drawn and added, so the same noise may be counted twice: keep one ("
                                      "under the rule)"))
            if tx._driver_noise > 0 and forms:
                out.append((drv.name, f"{tx.name}: the noise of its driver's FFE's circuit ({tx.tx_ffe.name}) and the noise of {drv.name}, the "
                                      f"driver right after it ({', '.join(forms)}), are one output stage's given twice, and both are drawn and "
                                      "added: keep one (under train E's rule)"))
            if edged(tx) and drv.sparams is None:
                out.append((drv.name, f"{tx.name}: its own edge (PamTransmitter.edge, {tx.edge.kind}) and the response of {drv.name}, "
                                      f"the driver right after it ({drv.response}, {drv.bandwidth_hz / 1e9:.4g} GHz), both act on its "
                                      "waveform: if the driver is the transmitter's own output stage (a DSP's driver), its response "
                                      "already holds that stage's edge, so the edge is counted twice: keep one"))
            pole = getattr(tx.tx_ffe, "pole_in_run_hz", None)
            if pole is not None and drv.sparams is None:
                out.append((drv.name, f"{tx.name}: the output node's pole of its driver's FFE {tx.tx_ffe.name} (DriverFfe's pole, "
                                      f"{pole / 1e9:.4g} GHz) and the response of {drv.name}, the driver right after it ({drv.response}, "
                                      f"{drv.bandwidth_hz / 1e9:.4g} GHz), both act on its waveform: if the driver is that output stage, "
                                      "its response already holds the node's pole, so the pole is counted twice: keep one ("
                                      "under train E's rule)"))
        for tx, nxt in zip(blocks, blocks[1:] + [None]):
            f = getattr(tx, "tx_ffe", None) if isinstance(tx, PamTransmitter) and not tx.bypass else None
            load = getattr(f, "circuit", None) and not f.bypass and (f.loading if f.loading is not None else f.circuit.loading)
            if not load:
                continue
            for port in {id(x): x for x in ports(nxt)}.values():
                r = float(np.max(np.asarray(port.r_ohm, dtype=float)))
                if not math.isclose(r, load.r_t_ohm, rel_tol=1e-9):
                    out.append((port.name, f"{tx.name}: its driver's FFE {f.name} is built matched to {load.r_t_ohm:g} ohm a side (its loading), "
                                           f"and port {port.name}, its source in the link, is {r:g} ohm: its swing, pole, noise and power are "
                                           "taken at another line: give them one resistance"))
                if port.c_f and load.c_pad_f:
                    out.append((port.name, f"{tx.name}: its driver's FFE {f.name}'s output pole holds a pad of {load.c_pad_f * 1e15:.4g} fF (its "
                                           f"loading), and port {port.name} carries {port.c_f * 1e15:.4g} fF beside it, so the pad is counted "
                                           "twice: keep one (under train E's rule)"))
            shunt = _first_shunt(nxt)
            if shunt is not None and load.c_pad_f:
                out.append((shunt[0], f"{tx.name}: its driver's FFE {f.name}'s output pole holds a pad of {load.c_pad_f * 1e15:.4g} fF (its "
                                      f"loading), and {shunt[0]}, the first shunt element after it, carries {shunt[1] * 1e15:.4g} fF beside "
                                      "it, so the pad is counted twice: keep one (under train E's rule)"))
        seen = set()
        for tx in (b for b in blocks if edged(b)):
            for port in (x for b in blocks for x in ports(b)):
                if port.edge is not None and (tx.name, port.name) not in seen:
                    seen.add((tx.name, port.name))
                    out.append((port.name, f"{tx.name}: its own edge (PamTransmitter.edge, {tx.edge.kind}) and the edge of port "
                                           f"{port.name} (TxPort.edge, T_r {port.edge.t_r_ns * 1e3:.4g} ps) both act on its waveform, so "
                                           "the edge is counted twice: keep one, the transmitter's own on PamTransmitter.edge (a port's "
                                           "edge is a sheet's reference link's, whose transmitter holds none)"))
        for drv, nxt in zip(blocks, blocks[1:] + [None]):
            q = getattr(drv, "quoted_load", None) if isinstance(drv, TxDriver) and not drv.bypass else None
            if q is None:
                continue
            driven = list({id(x): x for x in ([drv.output_port] if isinstance(drv.output_port, TxPort) else []) + ports(nxt)}.values())
            for port in driven:
                r = float(np.max(np.asarray(port.r_ohm, dtype=float)))
                if not math.isclose(r, q.r_ohm, rel_tol=1e-9):
                    out.append((port.name, f"{drv.name}: its response was quoted into {q.r_ohm:g} ohm per leg (quoted_load), and port "
                                           f"{port.name} is {r:g} ohm: the response's poles, set by its output against the quote's load, "
                                           f"are taken at another load: quote it into {r:g} ohm, or give the port the quote's"))
            if not q.holds_c_out:
                continue
            for port in driven:
                if port.c_f:
                    out.append((port.name, f"{drv.name}: its response was quoted into {q.r_ohm:g} ohm with its own C_out on its pad "
                                           f"(quoted_load), and port {port.name} carries {port.c_f * 1e15:.4g} fF beside it, so C_out is "
                                           "counted twice: keep the port's capacitance at 0, or quote the response without C_out "
                                           "(QuotedLoad(holds_c_out=False)) (the twin of the "
                                           "quoted source)"))
            shunt = _first_shunt(nxt)
            if shunt is not None:
                where, c = shunt
                out.append((where, f"{drv.name}: its response was quoted into {q.r_ohm:g} ohm with its own C_out on its pad (quoted_load), "
                                   f"and {where}, the first shunt element after it, carries {c * 1e15:.4g} fF beside it, so C_out is "
                                   "counted twice: leave that capacitance out (the pad is inside the quote), or quote the response "
                                   "without C_out (QuotedLoad(holds_c_out=False))"))
    return out


def _first_shunt(block) -> tuple | None:
    """``(name, capacitance)`` of the first shunt element of the piece after a driver, where the link holds it as a number: a
    package's die pad (its ball where it is turned round) or a shunt capacitance, or the first piece of a section; None where a series
    element comes first, the piece is a file, or its capacitance is 0."""
    from linkelf.blocks.network import PackageNetwork, ShuntAdmittance

    if block is None or getattr(block, "bypass", False):
        return None
    if isinstance(block, NetworkSection):
        return _first_shunt(block.blocks[0]) if len(block.blocks) else None
    if getattr(block, "sparams", None) is not None:
        return None
    if isinstance(block, PackageNetwork):
        c = block.c_ball_f if block.flip else block.c_pad_f
    elif isinstance(block, ShuntAdmittance):
        c = block.c_f
    else:
        return None
    c = float(np.max(np.abs(np.asarray(c, dtype=float))))
    return (block.name, c) if c > 0 else None


@dataclass
class Link:
    """A link: its blocks, by name, and how they connect (the module notes say what each part is).

    A link is built with :meth:`chain`, which takes the through path's blocks in signal order and, as ``feeds``, the side chains
    into blocks' second inputs (an external modulator's carrier). :meth:`add_aggressor` adds a crosstalk path, :meth:`add_feed`
    a side chain, :meth:`add_adapter` an adaptation algorithm and :meth:`add_route` where an update goes; these change the link
    in place and give it back. Building it checks every connection's domain and every block's transfer curve, and a mismatch
    is a :class:`LinkError` naming both blocks; :meth:`check` lists what an engine needs besides.

    A TIA built from its circuit holds for a high-impedance current source at its summing node with every capacitance in its C_T:
    building the link refuses a section it ends that is not that source (pieces, a source that is not a Norton port
    of at least 100 R_F with no capacitance and no file, a load with a capacitance, a file or more than 1 % of the source's
    resistance).

    A link is data. :meth:`with_settings` changes knobs and :meth:`insert`, :meth:`remove` and :meth:`replace` change the blocks,
    each giving a new link with the edit in ``edits``; :meth:`to_spec` and :meth:`from_spec` turn it into plain JSON and back.
    A link holds no values of a standard: :func:`~linkelf.system.config.configure` puts a profile's on its blocks.

    Attributes
    ----------
    blocks : dict of str to Block
        Every block, by its name, unique: those of the through path, of the aggressor paths and of the side chains.
    through : tuple of str
        The through path's block names, from transmitter to receiver.
    aggressors : list of AggressorPath
        The crosstalk paths (:meth:`add_aggressor`); empty: no crosstalk.
    routes : list of SettingRoute
        Where setting updates go, in a closed-loop time-domain run (:meth:`add_route`); empty: none.
    edits : tuple of str
        What was done to the structure, oldest first: a bypass, an insertion, a removal, a swap. A run of a link with any makes no
        compliance claim, and says so.
    adapters : dict of str to adapter
        The adaptation algorithms that set the blocks (:mod:`linkelf.engines.adapters`), by name; on no path.
        Empty: none.
    feeds : dict of str to tuple of str
        Side chains into a block's second input: ``"block.input"`` to the chain's block names, a source first.
        Empty: none.
    feed_symbols : dict of str to str
        The side chains that carry an aggressor's own symbols (:meth:`add_feed`'s ``symbols_of``): ``"block.input"``
        to the aggressor's name; such a chain starts with a block that takes symbols. Empty: none.

    Raises
    ------
    LinkError
        A link that cannot be built, with every reason: blocks whose domains or curves do not meet; a TIA built from its circuit
        (:meth:`Tia.from_shunt_feedback <linkelf.blocks.analog.Tia.from_shunt_feedback>`) at the end of a network section that is not
        a high-impedance current source at its summing node: a section with pieces, a source that is not a Norton TxPort of at least
        100 R_F with no capacitance and no file, or a load with a capacitance, a file or more than 1 % of the source's resistance;
        a TIA built from its circuit referred to its pin whose section ends at an RxPort block before it (its own
        port, the circuit's Z_in, must end it).

    Warns
    -----
    FrontEndDoubleCountWarning
        A photodiode's or a TIA's front end given twice (:class:`~linkelf.blocks.optical.FrontEndDoubleCountWarning`), once per photodiode and text however often the link is built
        again on the way to a run (a replace, its sections, its placed noise); a link built anew says it again.
    LinkElfWarning
        A block's stated loading (a CTLE's ``loading``) that is not the capacitance the next block's circuit presents at its input;
        the stated value is kept. A loading not stated, on a CTLE with no circuit yet, is taken from it.
    FrontEndBeyondDataWarning
        A TIA referred to its pin whose source side is read from files whose data end below its front end's -3 dB point or
        resonance (:class:`~linkelf.blocks.network.FrontEndBeyondDataWarning`), once per TIA and
        text in the same way.
    TxFrontEndDoubleCountWarning
        A transmitter's front end given twice (:class:`~linkelf.blocks.analog.TxFrontEndDoubleCountWarning`):
        a :class:`~linkelf.blocks.transmitter.PamTransmitter`'s noise per symbol beside the noise of a
        :class:`~linkelf.blocks.analog.TxDriver` right after it, its output stage; the transmitter's own edge beside a port's edge on
        its lane (a tolerance builder's test link given a transmitter with an edge among them), or right before a
        driver's response; a driver's response quoted into one load and driving another, or quoted with its C_out beside a
        capacitance on its output port or on the first shunt element after it (a package's die pad, a shunt capacitance). Once per
        block and text in the same way.

    Notes
    -----
    A TIA built from its circuit referred to its pin at the end of a network section is given what its pin sees, the section's
    pieces closed by its source (:meth:`Tia.at_source <linkelf.blocks.analog.Tia.at_source>`), for its noise.

    Examples
    --------
    >>> from linkelf.blocks import FIRBlock
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=4)
    >>> link = Link.chain(FIRBlock("tx", [1.0], tb), FIRBlock("channel", [0.8, 0.2], tb), FIRBlock("rx", [1.0], tb))
    >>> link = link.add_aggressor("fext1", [FIRBlock("tx_agg", [1.0], tb), FIRBlock("xt", [0.05], tb)], join_before="rx")
    >>> link.through, [(a.name, a.blocks, a.join_before) for a in link.aggressors]
    (('tx', 'channel', 'rx'), [('fext1', ('tx_agg', 'xt'), 'rx')])
    >>> again = Link.from_spec(link.to_spec())
    >>> again.to_spec() == link.to_spec(), again.with_settings({"rx.bypass": True}).edits
    (True, ('bypass rx',))
    """

    blocks: dict[str, Block]
    through: tuple[str, ...]
    aggressors: list[AggressorPath] = field(default_factory=list)
    routes: list[SettingRoute] = field(default_factory=list)
    edits: tuple[str, ...] = ()
    adapters: dict = field(default_factory=dict)
    feeds: dict = field(default_factory=dict)
    feed_symbols: dict = field(default_factory=dict)
    #: what this link has said of its front end, ``(photodiode's name, text)``: shared with the links made from it (a replace, its
    #: sections, its placed noise), so a link built again on the way to a run says each once, and a link built anew says it again
    #: (per link, not global)
    _said: set = field(default_factory=set, repr=False, compare=False)

    def __post_init__(self):
        self.feeds = {k: tuple(v) for k, v in self.feeds.items()}
        self.feed_symbols = {str(k): str(v) for k, v in self.feed_symbols.items()}
        problems = self._domain_problems() + self._curve_problems() + _circuit_tia_problems(self)
        if problems:
            raise LinkError("link cannot be built:\n  - " + "\n  - ".join(problems))
        attached, beyond = _pin_sources(self)          # what a pin-form TIA's pin sees, for its noise
        if attached:
            self.blocks = {n: attached.get(n, b) for n, b in self.blocks.items()}
        loaded, mismatched = _resolved_loadings(self)  # each block's loading from the next block's input
        if loaded:
            self.blocks = {n: loaded.get(n, b) for n, b in self.blocks.items()}
        for name, text in mismatched:
            if (name, text) not in self._said:
                self._said.add((name, text))
                warnings.warn(text, LinkElfWarning, stacklevel=3)
        for name, text in beyond:
            if (name, text) not in self._said:
                self._said.add((name, text))
                warnings.warn(text, FrontEndBeyondDataWarning, stacklevel=3)
        for pd, text in _front_end_double_counts(self):
            if (pd.name, text) not in self._said:
                self._said.add((pd.name, text))
                warnings.warn(text, FrontEndDoubleCountWarning, stacklevel=3)
        for name, text in _tx_front_end_double_counts(self):
            if (name, text) not in self._said:
                self._said.add((name, text))
                warnings.warn(text, TxFrontEndDoubleCountWarning, stacklevel=3)

    @classmethod
    def chain(cls, *blocks: Block, feeds: Mapping[str, list[Block]] | None = None) -> "Link":
        """A link whose through path is the given blocks, in order.

        Parameters
        ----------
        *blocks : Block
        feeds : mapping, optional
            Side chains, ``{"block.input": [source, ...]}``, as :meth:`add_feed` takes them.

        Raises
        ------
        LinkError
            Two blocks have one name, or a connection joins two domains (see the module notes).

        Examples
        --------
        >>> from linkelf.blocks import CwLaser, Coupler, MachZehnder, Photodetector, PamTransmitter, Tia
        >>> from linkelf.core.types import TimeBase
        >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
        >>> link = Link.chain(PamTransmitter("tx", tb), MachZehnder("mzm", tb, v_pi_v=2.0), Photodetector("pd", tb),
        ...                   Tia("tia", tb, 1e3, 40e9), feeds={"mzm.carrier": [CwLaser("laser", tb), Coupler("cpl", loss_db=1.5)]})
        >>> link.feeds
        {'mzm.carrier': ('laser', 'cpl')}
        >>> Link.chain(PamTransmitter("tx", tb), Tia("tia", tb, 1e3, 40e9))
        Traceback (most recent call last):
        linkelf.blocks.link.LinkError: link cannot be built:
          - 'tx' gives V and 'tia' takes A
        """
        named = {}
        side = {k: list(v) for k, v in (feeds or {}).items()}
        for el in (*blocks, *(b for chain in side.values() for b in chain)):
            if el.name in named:
                raise LinkError(f"duplicate block name {el.name!r}")
            named[el.name] = el
        return cls(blocks=named, through=tuple(el.name for el in blocks),
                   feeds={k: tuple(b.name for b in v) for k, v in side.items()})

    def add_feed(self, input: str, blocks: list[Block], *, symbols_of: str | None = None) -> "Link":
        """Feed a block's named second input from a side chain: ``blocks`` in signal order, a source first, or a block that takes
        symbols first when the chain carries an aggressor's symbols.

        Parameters
        ----------
        input : str
            ``"block.input"``, an input the block lists in its ``side_inputs``, such as ``"mzm.carrier"``.
        blocks : list of Block
            The side chain, a source first (a block that takes no input, such as a laser), on no other path.
        symbols_of : str, optional, keyword only
            The name of an aggressor path of this link, added before: the chain starts with a block that takes
            symbols, a transmitter, and the time-domain engine gives it the symbols that aggressor's path sends, UI for UI (the
            same draw, not a copy of its statistics), so a block on the victim's light driven by a neighbour's data is driven by
            that neighbour's own data. A block in the chain may have a side chain of its own (a ring's carrier). Default None: a
            source first, as before.

        Returns
        -------
        Link
            This link, fed. The time-domain engine runs the side chain first in each chunk, over the samples the block's input
            chunk holds, and gives its output to the block as a :class:`~linkelf.core.types.SettingUpdate` named ``input``.

        Raises
        ------
        LinkError
            A name is taken, the input is fed already or is not the block's, a connection joins two domains, ``symbols_of``
            names no aggressor of the link, or the chain does not start as it must (a source; with ``symbols_of``, a block that
            takes symbols); the link does not change.

        Examples
        --------
        >>> from linkelf.blocks import CwLaser, MicroRing, PamTransmitter, Photodetector, Tia, FIRBlock
        >>> from linkelf.core.types import TimeBase
        >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)

        A transmit bus's neighbour ring on the victim's light, driven by the neighbour's own data:

        >>> ring = lambda name: MicroRing(name, tb, radius_m=5e-6, power_coupling=0.05, round_trip_loss_db=0.3, detuning_hz=-25e9,
        ...                               resonance_shift_hz_per_v=-4e9)
        >>> link = Link.chain(PamTransmitter("tx", tb), ring("ring"), Photodetector("pd", tb), Tia("tia", tb, 1e3, 40e9))
        >>> link = link.add_aggressor("a1", [PamTransmitter("a1_tx", tb), FIRBlock("a1_xt", [0.0], tb)], join_before="ring")
        >>> link = link.add_feed("ring.carrier", [PamTransmitter("a1_bus_tx", tb), ring("a1_bus_ring")], symbols_of="a1")
        >>> link = link.add_feed("a1_bus_ring.carrier", [CwLaser("laser", tb)])
        >>> link.feed_symbols, link.check("time_domain")
        ({'ring.carrier': 'a1'}, None)
        >>> link.add_feed("tx.carrier", [PamTransmitter("x", tb)], symbols_of="a9")
        Traceback (most recent call last):
        linkelf.blocks.link.LinkError: side chain 'tx.carrier' carries the symbols of 'a9', which is no aggressor of the link; it has ['a1']
        """
        if symbols_of is not None and symbols_of not in {a.name for a in self.aggressors}:
            raise LinkError(f"side chain {input!r} carries the symbols of {symbols_of!r}, which is no aggressor of the link; it has "
                            f"{[a.name for a in self.aggressors]}")
        named = dict(self.blocks)
        for el in blocks:
            if el.name in named:
                raise LinkError(f"duplicate block name {el.name!r}")
            named[el.name] = el
        if input in self.feeds:
            raise LinkError(f"{input!r} is fed already")
        symbols = {**self.feed_symbols, input: str(symbols_of)} if symbols_of is not None else dict(self.feed_symbols)
        fed = dataclasses.replace(self, blocks=named, aggressors=list(self.aggressors), routes=list(self.routes),
                                  feeds={**self.feeds, input: tuple(el.name for el in blocks)}, feed_symbols=symbols)
        self.blocks, self.feeds, self.feed_symbols = fed.blocks, fed.feeds, fed.feed_symbols
        return self

    def add_aggressor(self, name: str, blocks: list[Block], join_before: str,
                      kind: Literal["fext", "next"] = "fext") -> "Link":
        """Add a crosstalk path to this link: ``blocks`` in signal order, summed in at the input of ``join_before``.

        Raises
        ------
        LinkError
            A name is taken, or the path joins two domains; the link does not change.
        """
        named = dict(self.blocks)
        for el in blocks:
            if el.name in named:
                raise LinkError(f"duplicate block name {el.name!r}")
            named[el.name] = el
        path = AggressorPath(name, tuple(e.name for e in blocks), join_before, kind)
        dataclasses.replace(self, blocks=named, aggressors=[*self.aggressors, path], routes=list(self.routes))    # checks
        self.blocks.update((el.name, el) for el in blocks)
        self.aggressors.append(path)
        return self

    def add_adapter(self, adapter) -> "Link":
        """Add an adaptation algorithm to this link. :meth:`add_route` says what it drives.

        Raises
        ------
        LinkError
            Its name is that of a block or of another adapter.
        """
        if adapter.name in self.blocks or adapter.name in self.adapters:
            raise LinkError(f"duplicate block name {adapter.name!r}")
        self.adapters[adapter.name] = adapter
        return self

    def loop(self, name: str):
        """The adapter of this name, or else the block."""
        return self.adapters[name] if name in self.adapters else self.blocks[name]

    def adapter_sets(self, name: str) -> tuple[str, ...]:
        """The knobs an adapter changes, as addresses ``"block.knob"``, through the routes it has.

        Examples
        --------
        >>> from linkelf.blocks import FIRBlock, Link
        >>> from linkelf.core.types import TimeBase
        >>> from linkelf.engines.adapters import GainControl
        >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=4)
        >>> link = Link.chain(FIRBlock("tx", [1.0], tb)).add_adapter(GainControl("agc", tb)).add_route("agc", "tx", "gain", 8)
        >>> link.adapter_sets("agc")
        ('tx.gain_db',)
        """
        adapter = self.adapters[name]
        return tuple(f"{r.target}.{adapter.sets[r.setting]}" for r in self.routes if r.source == name)

    def add_route(self, source: str, target: str, setting: str, latency_ui: float | None = None) -> "Link":
        """Route ``source``'s updates to ``target``. Without ``latency_ui``, the blocks on the route give it
        (:meth:`route_latency_ui`)."""
        self.routes.append(SettingRoute(source, target, setting, latency_ui))
        return self

    # editing: each gives a new link
    def _edited(self, edit: str, **changes) -> "Link":
        fresh = {"blocks": dict(self.blocks), "adapters": dict(self.adapters), "aggressors": list(self.aggressors),
                 "routes": list(self.routes), "feeds": dict(self.feeds), "feed_symbols": dict(self.feed_symbols)}
        return dataclasses.replace(self, **{**fresh, **changes}, edits=(*self.edits, edit))

    def with_settings(self, settings: Mapping[str, object]) -> "Link":
        """The link with these knobs changed; the blocks, their order and their names stay.

        Parameters
        ----------
        settings : mapping
            Keys ``"block.knob"``, as in :meth:`Block.with_settings <linkelf.blocks.base.Block.with_settings>`.

        Returns
        -------
        Link
            A new link. A block that a key turns to ``bypass`` is recorded in ``edits``.

        Raises
        ------
        LinkError
            A key names no block.
        ValueError
            The block has no such knob.

        Examples
        --------
        >>> from linkelf.blocks import FIRBlock, Link
        >>> from linkelf.core.types import TimeBase
        >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=4)
        >>> a = Link.chain(FIRBlock("tx", [1.0], tb), FIRBlock("rx", [1.0], tb))
        >>> b = a.with_settings({"rx.taps": [0.5], "tx.bypass": True})
        >>> b.blocks["rx"].taps.tolist(), a.blocks["rx"].taps.tolist(), b.edits
        ([0.5], [1.0], ('bypass tx',))
        """
        grouped: dict[str, dict] = {}
        for key, value in settings.items():
            name, _, knob = key.rpartition(".")
            if name not in self.blocks and name not in self.adapters:
                raise LinkError(f"{key!r} names no block of the link; keys are 'block.knob'")
            grouped.setdefault(name, {})[knob] = value
        blocks, adapters = dict(self.blocks), dict(self.adapters)
        for name, changes in grouped.items():
            home = adapters if name in adapters else blocks
            home[name] = home[name].with_settings(**changes)
        edits = tuple(f"bypass {n}" for n, c in grouped.items() if c.get("bypass"))
        return dataclasses.replace(self, blocks=blocks, adapters=adapters, aggressors=list(self.aggressors), routes=list(self.routes),
                                   edits=(*self.edits, *edits))

    def _path(self, path: str) -> tuple[str, ...]:
        if path == "through":
            return self.through
        for a in self.aggressors:
            if a.name == path:
                return a.blocks
        if path in self.feeds:
            return self.feeds[path]
        raise LinkError(f"no path {path!r}; the link has {['through', *[a.name for a in self.aggressors], *self.feeds]}")

    def _with_path(self, path: str, names: tuple[str, ...]) -> dict:
        if path == "through":
            return {"through": names}
        if path in self.feeds:
            return {"feeds": {**self.feeds, path: names}}
        return {"aggressors": [dataclasses.replace(a, blocks=names) if a.name == path else a for a in self.aggressors]}

    def insert(self, block: Block, *, after: str | None = None, before: str | None = None,
               path: str = "through") -> "Link":
        """A new link with ``block`` on a path, next to a named block.

        Parameters
        ----------
        block : Block
        after, before : str
            The block it follows or precedes, one of them.
        path : str, default "through"
            ``"through"``, an aggressor's name, or a fed input's (``"mzm.carrier"``), for its side chain.

        Returns
        -------
        Link
            A new link, with the insertion in ``edits``.

        Raises
        ------
        LinkError
            ``after`` and ``before`` are not one of them, the name is taken, or the path has no such block.
        """
        if (after is None) == (before is None):
            raise LinkError("give after= or before=, one of them")
        if block.name in self.blocks:
            raise LinkError(f"duplicate block name {block.name!r}")
        names = self._path(path)
        anchor = before if after is None else after
        if anchor not in names:
            raise LinkError(f"{anchor!r} is not on the path {path!r}")
        at = names.index(anchor) + (0 if after is None else 1)
        return self._edited(f"insert {block.name} {'before' if after is None else 'after'} {anchor}",
                            blocks={**self.blocks, block.name: block},
                            **self._with_path(path, (*names[:at], block.name, *names[at:])))

    def remove(self, name: str) -> "Link":
        """A new link without a block, and without the routes it sends.

        Parameters
        ----------
        name : str

        Returns
        -------
        Link
            A new link, with the removal in ``edits``. The noise streams of the other blocks can move: use the block's
            ``bypass`` to keep them.

        Raises
        ------
        LinkError
            The link has no such block, a path or route depends on it, or a path would be left empty.
        """
        if name in self.adapters:
            return self._edited(f"remove {name}", adapters={n: a for n, a in self.adapters.items() if n != name},
                                routes=[r for r in self.routes if r.source != name])
        if name not in self.blocks:
            raise LinkError(f"the link has no block {name!r}")
        problems = [f"aggressor {a.name!r} joins before it" for a in self.aggressors if a.join_before == name]
        problems += [f"route {r.setting!r} from {r.source!r} reaches it" for r in self.routes if r.target == name]
        problems += [f"the side chain {k!r} feeds it" for k in self.feeds if k.rpartition(".")[0] == name]
        if self.through == (name,):
            problems.append("the through path would be empty")
        problems += [f"aggressor {a.name!r} would be empty" for a in self.aggressors if a.blocks == (name,)]
        problems += [f"the side chain {k!r} would be empty" for k, v in self.feeds.items() if v == (name,)]
        if problems:
            raise LinkError(f"{name!r} cannot go:\n  - " + "\n  - ".join(problems))
        blocks = {n: el for n, el in self.blocks.items() if n != name}
        keep = lambda names: tuple(n for n in names if n != name)      # noqa: E731
        return self._edited(f"remove {name}", blocks=blocks, through=keep(self.through),
                            aggressors=[dataclasses.replace(a, blocks=keep(a.blocks)) for a in self.aggressors],
                            routes=[r for r in self.routes if r.source != name], feeds={k: keep(v) for k, v in self.feeds.items()})

    def replace(self, name: str, block: Block) -> "Link":
        """A new link with ``block`` in the place of the block ``name``, on its paths and routes; an adapter takes an adapter's.

        Parameters
        ----------
        name : str
        block : Block
            It may have another name, which the paths and routes then take.

        Returns
        -------
        Link
            A new link, with the swap in ``edits``.

        Raises
        ------
        LinkError
            The link has no such block, or the new name is taken.
        """
        if name not in self.blocks and name not in self.adapters:
            raise LinkError(f"the link has no block {name!r}")
        if block.name != name and (block.name in self.blocks or block.name in self.adapters):
            raise LinkError(f"duplicate block name {block.name!r}")
        new = lambda n: block.name if n == name else n                # noqa: E731
        if name in self.adapters:
            return self._edited(f"replace {name} with {block.name} ({type(block).__name__})",
                                adapters={new(n): block if n == name else a for n, a in self.adapters.items()},
                                routes=[dataclasses.replace(r, source=new(r.source)) for r in self.routes])
        def fed(key):
            block_name, _, inp = key.rpartition(".")
            return f"{new(block_name)}.{inp}"

        return self._edited(f"replace {name} with {block.name} ({type(block).__name__})",
                            blocks={new(n): block if n == name else el for n, el in self.blocks.items()},
                            through=tuple(new(n) for n in self.through),
                            aggressors=[dataclasses.replace(a, blocks=tuple(new(n) for n in a.blocks),
                                                            join_before=new(a.join_before)) for a in self.aggressors],
                            routes=[dataclasses.replace(r, source=new(r.source), target=new(r.target))
                                    for r in self.routes],
                            feeds={fed(k): tuple(new(n) for n in v) for k, v in self.feeds.items()},
                            feed_symbols={fed(k): v for k, v in self.feed_symbols.items()})

    def to_spec(self) -> dict:
        """The link as plain JSON (:mod:`linkelf.blocks.spec`): ``json.dumps`` takes it as it is.

        Raises
        ------
        TypeError
            A block holds something with no plain form, such as a function.
        """
        spec = {"version": 1, "blocks": [encode(el) for el in self.blocks.values()], "through": list(self.through),
                "aggressors": [{"name": a.name, "blocks": list(a.blocks), "join_before": a.join_before, "kind": a.kind}
                               for a in self.aggressors],
                "routes": [dataclasses.asdict(r) for r in self.routes], "edits": list(self.edits),
                "adapters": [encode(a) for a in self.adapters.values()]}
        if self.feeds:
            spec["feeds"] = [{"input": k, "blocks": list(v), **({"symbols_of": self.feed_symbols[k]} if k in self.feed_symbols else {})}
                             for k, v in self.feeds.items()]
        return spec

    @classmethod
    def from_spec(cls, spec: Mapping) -> "Link":
        """The link :meth:`to_spec` wrote. Its blocks are built again, and a block that reads a file reads it again.

        Raises
        ------
        ValueError
            The spec's version is not known, or it names a type that does not exist.
        """
        if spec.get("version") != 1:
            raise ValueError(f"link spec version {spec.get('version')!r}; this reads version 1")
        blocks = {el.name: el for el in (decode(b) for b in spec["blocks"])}
        return cls(blocks, tuple(spec["through"]),
                   [AggressorPath(a["name"], tuple(a["blocks"]), a["join_before"], a["kind"]) for a in spec["aggressors"]],
                   [SettingRoute(**r) for r in spec["routes"]], tuple(spec["edits"]),
                   {a.name: a for a in (decode(x) for x in spec.get("adapters", ()))},
                   {f["input"]: tuple(f["blocks"]) for f in spec.get("feeds", ())},
                   {f["input"]: f["symbols_of"] for f in spec.get("feeds", ()) if "symbols_of" in f})

    # latency
    def route_latency_ui(self, route: SettingRoute) -> int:
        """A loop's latency added up from its route, in whole UI.

        The loop's own ``latency_ui``, plus what the blocks declare on the way: ``latency_samples`` of each
        block on the through path from the route's target to the block the loop observes (``observe``, by default the
        last), and of the loop, rounded up to whole UI.

        Parameters
        ----------
        route : SettingRoute

        Returns
        -------
        int
            With no block declaring a delay, the loop's ``latency_ui``.

        Raises
        ------
        LinkError
            The route's ends are not on the through path.
        """
        loop = self.loop(route.source)
        observed = getattr(loop, "observe", None) or self.through[-1]
        if route.target not in self.through or observed not in self.through:
            raise LinkError(f"route {route.setting!r}: {route.target!r} and {observed!r} must be on the through path to add "
                            "up its latency; give latency_ui")
        ends = sorted((self.through.index(route.target), self.through.index(observed)))
        declared = sum(self.blocks[n].latency_samples for n in self.through[ends[0]:ends[1] + 1]) + loop.latency_samples
        m = next(el.timebase.samples_per_ui for el in self.blocks.values() if getattr(el, "timebase", None) is not None)
        return int(loop.latency_ui) + math.ceil(declared / m)

    def with_route_latencies(self) -> "Link":
        """The link with every route given without a latency filled in, and its loop told. A link with none is
        returned as it is."""
        if all(r.latency_ui is not None for r in self.routes):
            return self
        blocks, adapters, routes = dict(self.blocks), dict(self.adapters), []
        for r in self.routes:
            if r.latency_ui is None:
                ui = self.route_latency_ui(r)
                home = adapters if r.source in adapters else blocks
                home[r.source] = home[r.source].with_settings(latency_ui=ui)
                r = dataclasses.replace(r, latency_ui=ui)
            routes.append(r)
        return dataclasses.replace(self, blocks=blocks, adapters=adapters, aggressors=list(self.aggressors), routes=routes)

    def _spans_of(self, path: str, names: tuple[str, ...]) -> list[NetworkSpan]:
        """The runs of adjacent network blocks on one path. A load closes its run, so what follows it is a new one."""
        spans, start = [], None

        def close(stop):
            nonlocal start
            if start is not None:
                members = names[start:stop]
                first, last = self.blocks[members[0]], self.blocks[members[-1]]
                before = self.blocks.get(names[start - 1]) if start else None
                after = self.blocks.get(names[stop]) if stop < len(names) else None
                source = first if getattr(first, "side", "") == "source" else getattr(before, "output_port", None)
                load = last if getattr(last, "side", "") == "load" else getattr(after, "input_port", None)
                spans.append(NetworkSpan(path, tuple(members), source, load))
            start = None

        for i, n in enumerate(names):
            el = self.blocks.get(n)
            if _views(el) & NETWORK_VIEWS:
                start = i if start is None else start
                if getattr(el, "side", "") == "load":
                    close(i + 1)
            else:
                close(i)
        close(len(names))
        return spans

    def network_spans(self) -> list[NetworkSpan]:
        """Where the link's network sections are: the through path's, then each aggressor path's."""
        paths = [("through", self.through)] + [(a.name, a.blocks) for a in self.aggressors]
        return [s for path, names in paths for s in self._spans_of(path, tuple(names))]

    def section_ends(self) -> list:
        """What must not move between finding a link's sections and building them: their blocks and terminations.

        The terminations are compared as objects, so this holds within one process."""
        return [(s.names, id(s.source), id(s.load)) for s in self.network_spans()]

    def check_section_ends(self, ends: list) -> None:
        """Raise :class:`LinkError` if the sections have moved since :meth:`section_ends` gave ``ends``."""
        if self.section_ends() != ends:
            raise LinkError("noise was placed inside a network section, or between it and the block that declares "
                            "its port: a section is one transfer function, so declare the noise on the far side of "
                            "that block")

    def _span_problems(self, spans: list[NetworkSpan], ports: int | None = None) -> list[str]:
        """Why these sections cannot be built with this ``ports``, every reason."""
        problems: list[str] = []
        inside: dict[str, NetworkSpan] = {}
        for s in spans:
            blocks = [self.blocks[n] for n in s.names if "two_port" in _views(self.blocks[n])]
            if ports == 4 or (ports is None and any(getattr(b, "ports", 2) == 4 for b in blocks)):
                for b in blocks:
                    if "four_port" not in _views(b):
                        problems.append(f"{b.name!r} has only its differential part, in the 4-port section "
                                        f"{s.section_name!r}: build it with ports=4, or give the sections ports=2")
                for end in (s.source, s.load):
                    if end is not None and not end.has_modes:
                        problems.append(end.four_port_problem(s.section_name) if hasattr(end, "four_port_problem") else
                                        f"{end.name!r} is a .s1p file, with no common mode, at the end of the 4-port "
                                        f"section {s.section_name!r}: give a .s2p of the pair, or R and C")
            for n in s.names:
                if n in inside:
                    problems.append(f"{n!r} is on two paths: each path has its own section, with its own copy of the "
                                    "block under another name")
                inside[n] = s
                el = self.blocks[n]
                if getattr(el, "side", "") == "source" and n != s.names[0]:
                    problems.append(f"source termination {n!r} is inside the section {s.section_name!r}: it belongs "
                                    "at its head")
                if getattr(el, "input_port", None) is not None or getattr(el, "output_port", None) is not None:
                    problems.append(f"{n!r} declares a port but is in the section {s.section_name!r}: its own "
                                    "S-parameters say what it looks like from outside")
                if getattr(el, "noise", ()):
                    problems.append(f"{n!r} declares noise, which a network section does not realize")
                if getattr(el, "setting_input", False) or getattr(el, "gain_input", False):
                    problems.append(f"{n!r} takes a live setting, but it is in the section {s.section_name!r}: the "
                                    "section would have to cascade again during the run, which is not supported; "
                                    "hold the setting (Off or Fixed), or take sparams off the block")
            path = self.through if s.path == "through" else next(a.blocks for a in self.aggressors if a.name == s.path)
            at, stop = path.index(s.names[0]), path.index(s.names[-1]) + 1
            first, last = self.blocks[s.names[0]], self.blocks[s.names[-1]]
            if at and getattr(first, "side", "") == "source" and \
                    getattr(self.blocks.get(path[at - 1]), "output_port", None) is not None:
                problems.append(f"{path[at - 1]!r} declares an output port and {s.names[0]!r} is one: keep one")
            if stop < len(path) and getattr(last, "side", "") == "load" and \
                    getattr(self.blocks.get(path[stop]), "input_port", None) is not None:
                problems.append(f"{path[stop]!r} declares an input port and {s.names[-1]!r} is one: keep one")
        for a in self.aggressors:
            s = inside.get(a.join_before)
            if s is not None and a.join_before != s.names[0]:
                problems.append(f"aggressor {a.name!r} joins before {a.join_before!r}, inside the section "
                                f"{s.section_name!r}: a section is one transfer function, so give the aggressor's "
                                "path its own copy of the blocks and join after the section")
        for r in self.routes:
            for end in (r.source, r.target):
                if end in inside:
                    problems.append(f"route {r.setting!r} reaches {end!r}, inside the section "
                                    f"{inside[end].section_name!r}: a live setting there would need the section "
                                    "cascaded again during the run, which is not supported; hold the setting (Off "
                                    "or Fixed), or take sparams off the block")
        return problems

    def _units(self, path: str, names: tuple[str, ...]) -> list[tuple[str, str | None, str | None]]:
        """The steps of a path by domain, (name, takes, gives): a block, or a run of network blocks as one section, from its
        source's unit to its load's (V for a matched end). None: a block that takes nothing, or an end two blocks declare."""
        spans = {s.names[0]: s for s in self._spans_of(path, names)}
        inside = {n for s in spans.values() for n in s.names}
        units = []
        for i, n in enumerate(names):
            el = self.blocks.get(n)
            if n in spans:
                s = spans[n]
                at, stop = i, i + len(s.names)
                before = self.blocks.get(names[at - 1]) if at else None
                after = self.blocks.get(names[stop]) if stop < len(names) else None
                first, last = self.blocks[s.names[0]], self.blocks[s.names[-1]]
                torn_in = getattr(first, "side", "") == "source" and getattr(before, "output_port", None) is not None
                torn_out = getattr(last, "side", "") == "load" and getattr(after, "input_port", None) is not None
                takes = None if torn_in else (s.source.input_unit if s.source is not None else "V")
                gives = None if torn_out else (s.load.output_unit if s.load is not None else "V")
                units.append((s.section_name, takes, gives))
            elif el is not None and n not in inside:
                units.append((n, el.input_domain, el.output_domain))
        return units

    def _curve_problems(self) -> list[str]:
        """Blocks given a curve they cannot hold: a block with no curve to replace, or one whose stages list none
        (a measured block, which joins a network section)."""
        out = []
        for el in self.blocks.values():
            curve = getattr(el, "transfer_curve", None)
            if curve is None:
                continue
            problem = el.curve_problem()
            if not problem and not any(s is curve for s in el.stages()):
                problem = f"{el.name}: its stages list no curve (a block measured by its S-parameters joins a section), so it cannot hold one"
            if problem:
                out.append(problem)
        return out

    def _domain_problems(self) -> list[str]:
        """Connections that join two domains, and side chains that are not built as one: what a link refuses when it is built."""
        problems: list[str] = []

        def joined(units, takes_last=None, into=""):
            for (a, _, gives), (b, takes, _) in zip(units, units[1:]):
                if gives is not None and takes is None and b in self.blocks and self.blocks[b].input_domain is None:
                    problems.append(f"{b!r} is a source and takes no input, so it cannot follow {a!r}: a laser feeds a block's second "
                                    "input from a side chain (Link.add_feed)")
                elif gives is not None and takes is not None and gives != takes:
                    problems.append(f"{a!r} gives {gives} and {b!r} takes {takes}")
            if takes_last is not None and units and units[-1][2] is not None and units[-1][2] != takes_last:
                problems.append(f"{units[-1][0]!r} gives {units[-1][2]} and {into} takes {takes_last}")

        for path in (self.through, *(a.blocks for a in self.aggressors)):
            for x, y in zip(path, path[1:]):
                first, second = self.blocks.get(x), self.blocks.get(y)
                if getattr(first, "output_port", None) is not None and getattr(second, "input_port", None) is not None:
                    problems.append(f"{x!r} declares an output port and {y!r} an input port, with no network block between them, so "
                                    f"neither would be used: put the TxPort in the link as a block between them, in place of {x!r}'s "
                                    "output_port (a section of no two-ports)")
        through = self._units("through", self.through)
        joined(through)
        if through and through[0][1] is None:
            problems.append(f"{through[0][0]!r} is a source and takes no input, so it cannot start the through path, which takes "
                            "the symbols: a laser feeds a block's second input from a side chain (Link.add_feed)")
        heads = {n.partition("..")[0]: takes for n, takes, _ in through}            # a section by its first block
        for a in self.aggressors:
            units = self._units(a.name, a.blocks)
            joined(units, heads.get(a.join_before), f"{a.join_before!r}, where aggressor {a.name!r} joins,")
            if units and units[0][1] is None:
                problems.append(f"{units[0][0]!r} is a source and takes no input, so it cannot start aggressor {a.name!r}")
            if units and units[-1][2] == "field":
                problems.append(f"aggressor {a.name!r} carries an optical field: optical crosstalk is not modelled yet")
        on_paths = {n: "the through path" for n in self.through} | {n: f"aggressor {a.name!r}" for a in self.aggressors for n in a.blocks}
        problems += [f"{key!r} carries the symbols of {name!r} but is no side chain of the link" for key, name in self.feed_symbols.items()
                     if key not in self.feeds]
        for key, names in self.feeds.items():
            target, _, inp = key.rpartition(".")
            el = self.blocks.get(target)
            if el is None:
                problems.append(f"side chain {key!r} feeds no block of the link; keys are 'block.input'")
                continue
            if inp not in el.side_inputs:
                problems.append(f"{target!r} has no second input {inp!r}" + (f"; it has {sorted(el.side_inputs)}" if el.side_inputs else ""))
                continue
            if not names:
                problems.append(f"side chain {key!r} is empty")
                continue
            for n in names:
                if n not in self.blocks:
                    problems.append(f"side chain {key!r} names unknown block {n!r}")
                elif n in on_paths:
                    problems.append(f"{n!r} is in side chain {key!r} and on {on_paths[n]}: a block is on one path")
                on_paths.setdefault(n, f"side chain {key!r}")
            units = [(n, self.blocks[n].input_domain, self.blocks[n].output_domain) for n in names if n in self.blocks]
            if key in self.feed_symbols:                               # an aggressor's symbols first
                if units and units[0][1] is None:
                    problems.append(f"side chain {key!r} carries the symbols of {self.feed_symbols[key]!r} and starts with "
                                    f"{units[0][0]!r}, a source: a chain that carries symbols starts with a block that takes them")
            elif units and units[0][1] is not None:
                problems.append(f"side chain {key!r} starts with {units[0][0]!r}, which takes {units[0][1]}: a side chain starts "
                                "with a source, such as a laser")
            joined(units, el.side_inputs[inp], f"{target!r} on its input {inp!r}")
        fed = dict.fromkeys((self.through, *(a.blocks for a in self.aggressors)), None) | {names: key for key, names in self.feeds.items()}
        for names, key in fed.items():
            problems += _after_summed_powers([self.blocks[n] for n in names if n in self.blocks], key)
        return problems

    def _unfed(self) -> list[str]:
        """Blocks on the link's paths whose second input nothing feeds."""
        used = [*self.through, *(n for a in self.aggressors for n in a.blocks), *(n for v in self.feeds.values() for n in v)]
        return [f"{n!r} takes its {inp} from a side chain, and none feeds it: Link.add_feed({f'{n}.{inp}'!r}, [source, ...])"
                for n in dict.fromkeys(used) if n in self.blocks for inp in self.blocks[n].side_inputs if f"{n}.{inp}" not in self.feeds]

    def _kind_problems(self) -> list[str]:
        """Blocks that cannot follow each other, and bypassed blocks that cannot be a through."""
        problems: list[str] = []
        paths = [self.through, *[(*a.blocks, a.join_before) for a in self.aggressors], *self.feeds.values()]
        for names in paths:
            for a, b in zip(names, names[1:]):
                first, second = self.blocks.get(a), self.blocks.get(b)
                if first is not None and second is not None and first.output_kind not in second.input_kinds:
                    problems.append(f"{a!r} gives {first.output_kind} and {b!r} takes "
                                    f"{' or '.join(sorted(second.input_kinds))}")
        for n, el in self.blocks.items():
            if el.bypass and el.no_through():
                problems.append(f"{n!r} is bypassed, but {el.no_through()}")
        return problems

    def with_sections(self, timebase=None, **options) -> "Link":
        """The link with one :class:`~linkelf.blocks.network.NetworkSection` for each run of network blocks.

        Parameters
        ----------
        timebase : TimeBase, optional
            Default: the first block's that has one.
        **options
            Passed to each section (``rules``, ``f_step_hz``, ``block_len``, ``ports``). ``rules`` holds the truncation,
            a threshold and a length limit in UI; by default the threshold of
            :class:`~linkelf.core.signal.analog.network.ResponseRules` and no limit, as with no profile. A run of either
            engine builds its sections with the profile's (:func:`linkelf.profiles.design.section_rules`; a design's keeps
            the tail to 1e-5 of the peak, at most 4096 UI), so sections built here with no ``rules`` can differ from a run's,
            and a link that holds them runs with them: ``rules=section_rules(profile)``, or a configured link's
            ``conf.engine.section_rules``, gives the run's.

        Returns
        -------
        Link
            A new link, or this one when it has no network blocks. Each section is cascaded here from the blocks'
            present settings, so calling this again after changing a setting cascades again.

        Raises
        ------
        LinkError
            The sections cannot be built; the message lists every reason.
        """
        spans = self.network_spans()
        if not spans:
            return self
        problems = self._span_problems(spans, options.get("ports"))
        if problems:
            raise LinkError("network sections cannot be built:\n  - " + "\n  - ".join(problems))
        if timebase is None:
            timebase = next((el.timebase for el in self.blocks.values() if getattr(el, "timebase", None) is not None),
                            None)
        if timebase is None:
            raise LinkError("network sections need a timebase: no block has one, so give it")
        heads = {s.names[0]: s for s in spans}
        inside = {n for s in spans for n in s.names}
        blocks = {}
        for n, el in self.blocks.items():
            if n in heads:
                s = heads[n]
                members = [self.blocks[m] for m in s.names if "two_port" in _views(self.blocks[m])]
                blocks[s.section_name] = NetworkSection(s.section_name, members, timebase, s.source, s.load, **options)
            elif n not in inside:
                blocks[n] = el

        def collapsed(names):
            return tuple(heads[n].section_name if n in heads else n for n in names if n in heads or n not in inside)

        aggressors = [AggressorPath(a.name, collapsed(a.blocks),
                                    heads[a.join_before].section_name if a.join_before in heads else a.join_before, a.kind)
                      for a in self.aggressors]
        return Link(blocks, collapsed(self.through), aggressors, list(self.routes), self.edits, dict(self.adapters), dict(self.feeds),
                    dict(self.feed_symbols), _said=self._said)

    def check(self, engine: Literal["statistical", "time_domain"],
              mode: Literal["open_loop", "closed_loop"] | None = None) -> None:
        """Raise :class:`LinkError` listing every reason this link cannot run as asked."""
        problems: list[str] = []
        names = set(self.blocks)
        problems += [f"adapter {n!r} has the name of a block" for n in sorted(names & set(self.adapters))]
        if not self.through:
            problems.append("the through path is empty")
        for n in self.through:
            if n not in names:
                problems.append(f"through path names unknown block {n!r}")
        for a in self.aggressors:
            if a.join_before not in self.through:
                problems.append(f"aggressor {a.name!r} joins before {a.join_before!r}, "
                                "which is not on the through path")
            for n in a.blocks:
                if n not in names:
                    problems.append(f"aggressor {a.name!r} names unknown block {n!r}")

        used = list(self.through) + [n for a in self.aggressors for n in a.blocks] + [n for v in self.feeds.values() for n in v]
        view = "linear" if engine == "statistical" else "process"
        for n in used:
            el = self.blocks.get(n)
            if el is not None and view not in el.views and not el.views & NETWORK_VIEWS:
                problems.append(f"{n!r} has no {view} view, which the {engine.replace('_', '-')} "
                                "engine needs")
        problems += self._span_problems(self.network_spans())
        problems += self._kind_problems()
        problems += self._domain_problems() + self._unfed()

        if engine == "time_domain":
            bases = {repr(el.timebase) for el in (*self.blocks.values(), *self.adapters.values()) if hasattr(el, "timebase")}
            if len(bases) > 1:
                problems.append(f"blocks use different time grids: {sorted(bases)}")
            if self.routes and mode != "closed_loop":
                problems.append("setting routes between blocks need closed-loop mode")
        elif self.routes:
            problems.append("setting routes are time-domain only; the statistical engine takes "
                            "settings from profiles or solves them")
        for r in self.routes:
            for end in (r.source, r.target):
                if end not in names and end not in self.adapters:
                    problems.append(f"route {r.setting!r} names unknown block {end!r}")
            if r.latency_ui is not None and not r.latency_ui > 0:
                problems.append(f"route {r.setting!r} needs a positive declared latency")

        seen: dict[str, str] = {}
        for n, el in self.blocks.items():
            for src in getattr(el, "_noise", None) or getattr(el, "noise", ()) or ():        # worked out by the block, or given to it
                if src.source_id in seen:
                    problems.append(f"noise source {src.source_id!r} declared by both "
                                    f"{seen[src.source_id]!r} and {n!r}")
                seen[src.source_id] = n

        if problems:
            raise LinkError("link cannot run:\n  - " + "\n  - ".join(problems))
