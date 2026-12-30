"""S-parameter blocks: what a link's passive structure is made of, and how it joins a section.

Reflections belong to a network, not to a block, so these blocks have no transfer function of their own. Each
offers a two-port view (:class:`~linkelf.blocks.base.TwoPort`), or a one-port view at the end of a network
(:class:`~linkelf.blocks.base.OnePort`). With ``ports=4`` a block also offers a four-port view
(:class:`~linkelf.blocks.base.FourPort`).

- :class:`S2pNetwork`, :class:`S4pNetwork`: S-parameters already in memory;
- :class:`TouchstoneNetwork`: a measured file, through :func:`~linkelf.io.touchstone.mixed_mode`;
- :class:`PackageNetwork`, :class:`BoardNetwork`: :func:`~linkelf.core.signal.analog.channel.package_chain_s2p` and
  :func:`~linkelf.core.signal.analog.channel.board_s2p`, with their parameters as block settings;
- :class:`ConnectorNetwork`: a connector, a series inductance then a shunt capacitance;
- :class:`RlgcLine`: a short line from its per-length RLGC law, exact at every frequency
  (:func:`~linkelf.core.signal.analog.sparams.rlgc_line_s2p`), an interposer's redistribution line, say;
- :class:`SeriesImpedance`, :class:`ShuntAdmittance`: a passive part with any Z(f) or Y(f), and the helpers
  :func:`series_r`, :func:`series_l`, :func:`series_c`, :func:`shunt_r`, :func:`shunt_l`, :func:`shunt_c`, :func:`ac_cap`;
- :class:`TxPort`, :class:`RxPort`: a Tx output and a receiver input, each from R and C or a file.

:func:`network_section` turns such blocks and their terminations into one transfer function, and
:class:`NetworkSection` is the same as a block, with the linear and process views. A link finds its sections
by itself: adjacent blocks with a two-port view form one, and a block without one ends it
(:meth:`Link.with_sections <linkelf.blocks.link.Link.with_sections>`). A block that can be built from a
measurement takes ``sparams=`` (:class:`SparamsOption`) and then joins the section like any other two-port.

**A piece from data**. A piece of a link with a role, a package, a board trace, a connector or a lumped
part, is either its parametric model or its S-parameters from data, given as ``sparams=``: one keyword for one meaning, as an
active block takes it. ``sparams`` is a path, a :class:`TouchstoneFile` entry (a path with its port order, how a ``.s2p`` reads,
its upper frequency and its direction) or a mapping of its fields, a network block already in memory, or a list of these, cascaded
in signal order inside the piece. The piece's own options hold for either model: ``z0_ohm`` is the reference every file is
renormalized to, ``ports=4`` asks for both modes (which a differential ``.s2p`` does not have), and ``flip`` turns the whole piece
round, its parts in reverse order and each turned, while an entry's ``reverse`` turns that file only. Its parametric model or its
data, never both and never neither; from data, it has no knobs but ``bypass``, and a search or a setting of a parametric knob is
refused. :func:`touchstone_checks` says what the data hold against what a run needs (a file's span, lowest frequency, reference,
port order, phase step and passivity, and each section's cascade's passivity), and a run's provenance names each piece with the
model it took; nothing is repaired, and causality is not checked. Not here: crosstalk through a piece's larger file, de-embedding
and a rational fit of the data.

**What a "port" counts here.** A two-port block has one differential port on each side, which is physically four
pins: the name counts differential ports. Its view is one pair per side in differential mode only: the reference
is 2 ``z0_ohm``, an impedance is differential, a current is the loop current of the pair, and ``r_ohm`` and
``c_f`` of a port are per leg, as 802.3's R_d and C_d. A port's ``.s1p`` says by its reference which it holds: one leg's
reflection in ``z0_ohm``, the pair's port in 2 ``z0_ohm`` (:class:`TxPort`).

``ports=4`` keeps those same four pins and holds both of their modes. The differential mode stays as it was, the
common mode is in a reference of ``z0_ohm`` / 2 (:class:`~linkelf.core.signal.analog.sparams.MixedS4p`), and a section cascades
the matrix form, so conversion in one block can pass through or reflect off the next. ``ports=2`` is the default
and is the differential part alone. A section's ``ports=2`` takes that part of every block, whatever the block
holds, which is the SDD-only cascade.

**Passive parts as data.** A link can be written out and read back (:meth:`Link.to_spec
<linkelf.blocks.link.Link.to_spec>`), and a Python function has no plain form there, so Z(f) and Y(f) are held as data, in
one of two forms:

- three numbers, R, L and C: in series for :class:`SeriesImpedance`, in parallel for :class:`ShuntAdmittance`. They are
  the block's own fields and not a record inside one field, because a knob is a field of its block and a search moves one
  number at a time (``cap.c_f``), and because this is how the rest of this module holds values;
- a table, a :class:`~linkelf.core.types.Response` of kind ``"frequency"`` in ohm or siemens. That type is already data a
  spec can write, and it reaches any Z(f). A table has a range, so it is not a computed network: it gives its grid as
  ``measured_f_hz``, like a measurement, and a section is never extended past it. The numbers take any grid, and for them
  ``measured_f_hz`` is None.

There is no field for a function, so a block cannot hold what a spec could not write.

Z and Y are what the differential mode sees, in the reference 2 ``z0_ohm``, as everywhere in the two-port view. A
series R of 10 ohm stands for 5 ohm on each leg. ``per_leg=True`` says the numbers are those of one part on each leg, as
a data sheet gives them. The differential mode then sees 2 Z of a series part and Y / 2 of a shunt part. Both legs are
equal, so nothing converts, and the common mode of ``ports=4`` is:

- a series part: the two legs in parallel, Z / 4 of what the differential mode sees, in a reference of ``z0_ohm`` / 2. Its
  S-parameters equal the differential ones;
- a shunt part with ``per_leg=True``, from each leg to ground: the two in parallel, 4 Y of what the differential mode sees,
  and again the same S-parameters;
- a shunt part with ``per_leg=False``, one part between the legs: the common mode does not see it, so it is a through.

**Out of scope.** Coupled lanes: networks of 8 ports and more, with crosstalk flowing through the same network as
the signal. An aggressor is a path of its own, with its own blocks. A larger file can only give one lane, with the
other ports terminated in the reference. The shape can grow into that: the blocks of
:class:`~linkelf.core.signal.analog.sparams.MixedS4p` become larger and the star product does not change.
"""

from __future__ import annotations

import dataclasses
import math
import os
import warnings
from collections.abc import Mapping
from dataclasses import dataclass, field
from numbers import Real
from pathlib import Path
from typing import NamedTuple

import numpy as np

from linkelf.core.signal.analog.channel import (board_s2p, package_chain_s2p, reverse_mixed, reverse_s2p,
                                                termination_reflection, voltage_transfer, voltage_transfer_mixed)
from linkelf.core.signal.analog.circuit_contract import Figure
from linkelf.core.signal.analog.tia_circuit import NortonSource
from linkelf.core.signal.analog.esd_circuit import ESD_TOPOLOGIES
from linkelf.core.signal.analog.esd_contract import UNIFORM_GROUP_DELAY, EsdFigures, EsdLoading, EsdResponse
from linkelf.core.signal.analog.filters import gaussian_response
from linkelf.core.signal.analog.network import (ResponseRules, cascade_abcd, cascade_mixed_network, cascade_network, norton_at_port,
                                                s2p_to_abcd,
                                                impedance_of_mixed_reflection, impedance_of_reflection,
                                                impulse_of_response, interp_measured, move_response,
                                                parallel_rlc_admittance, rc_impedance, response_too_short, section_grid,
                                                series_rlc_impedance)
from linkelf.core.signal.analog.sparams import (LF_REPAIR_POINTS, MixedS4p, S2p, decoupled_mixed, interp_magnitude, mixed_s4p,
                                                mode_matrix, rlgc_line_s2p, series_impedance_s2p, shunt_admittance_s2p, taper_and_pad,
                                                through_mixed, through_s2p)
from linkelf.core.operators.transforms import WRAP_TAPER_FRACTION
from linkelf.core.analysis.tdr import one_port_renormalized
from linkelf.core.types import Chunk, Response, SettingUpdate, TimeBase
from linkelf.blocks.base import Block, Knob, LinearView, ProcessResult
from linkelf.blocks.linear import AcCoupling, ConvolutionFIR
from linkelf.blocks.stages import Filter
from linkelf.io.com_channels import read_channel_sparameters
from linkelf.warn import _warn_outside, LinkElfWarning, TableRangeWarning
from linkelf.io.touchstone import (limit_frequency_range, mixed_mode, port_order_doubt, port_order_given, read_touchstone,
                                   renormalize, reorder_ports, resolve_port_order)

__all__ = ["Network", "S2pNetwork", "S4pNetwork", "TouchstoneNetwork", "PackageNetwork", "BoardNetwork", "NetworkGroup",
           "SeriesImpedance", "ShuntAdmittance", "series_r", "series_l", "series_c", "shunt_r", "shunt_l", "shunt_c", "ac_cap",
           "GaussianEdge", "TxPort", "RxPort", "SparamsOption", "SectionTruncation",
           "ModeTransfers", "NetworkResponse", "network_section", "NetworkSection", "ConnectorNetwork", "TouchstoneFile",
           "touchstone_checks", "FrontEndBeyondDataWarning", "RlgcLine", "EsdNetwork", "network_norton"]


class FrontEndBeyondDataWarning(TableRangeWarning):
    """A TIA referred to its pin whose source side is read from files whose data end below its front end's -3 dB point or its
    resonance. Beyond the data each file is extended by the section's rules, so
    the front end's response and the TIA's noise there rest on the extension, not on a measurement: a bond read to 60 GHz on the
    100G pluggable, whose front end reaches 81 GHz, puts the TIA's noise density 93 % off at 70 GHz. A link warns when it is built,
    once per TIA and text; give files whose data reach past both."""


def _oriented(s, flip):
    return reverse_s2p(s) if flip else s


def _four_port_ready(block):
    """Check a block's ``ports``; with 4 it offers the four-port view beside the two-port one."""
    if block.ports not in (2, 4):
        raise ValueError(f"{block.name}: ports must be 2 or 4, not {block.ports!r}")
    if block.ports == 4:
        block.views = block.views | {"four_port"}


def _no_four_port(block):
    return ValueError(f"{block.name} has no four-port view: build it with ports=4")


class Network(Block):
    """The superclass of every block made of S-parameters: it holds ports, and it has no transfer function of its own.

    A subclass writes ``_two_port`` and, with both modes, ``_four_port``. :meth:`two_port` and :meth:`four_port` give
    those, or a through when the block is bypassed. Adjacent networks on a path cascade into one
    :class:`NetworkSection`, which is the block with a transfer function, and a network's one stage is
    a :class:`~linkelf.blocks.stages.Filter` holding the block, with no transfer curve: a curve would end the section.

    ``port_names`` names the ports in the order of the block's views. It is by name so that a block with more signal
    ports needs no new skeleton.
    """

    curve_slot = False                       # a section's blocks list no curve; a curve ends a section
    views = frozenset({"two_port"})
    port_names = ("in", "out")

    def stages(self) -> tuple:
        return (Filter("network", form=self),)

    def two_port(self, f_hz) -> S2p:
        """The S-parameters on ``f_hz``, port 1 towards the source; a bypassed block's are a through."""
        if self.bypass:
            return through_s2p(np.size(f_hz))
        return self._two_port(f_hz)

    def four_port(self, f_hz) -> MixedS4p:
        """Both modes on ``f_hz``, side 1 towards the source; a bypassed block's are a through."""
        if "four_port" not in self.views:
            raise _no_four_port(self)
        if self.bypass:
            return through_mixed(np.size(f_hz))
        return self._four_port(f_hz)

    def _two_port(self, f_hz) -> S2p:
        raise NotImplementedError(f"{self.name} has no two-port view")

    def _four_port(self, f_hz) -> MixedS4p:
        raise NotImplementedError(f"{self.name} has no four-port view")


@dataclass
class S2pNetwork(Network):
    """One differential port per side from S-parameters already in memory.

    Parameters
    ----------
    name : str
    f_hz : array_like
        The measured frequencies, increasing.
    s : S2p
        S-parameters on ``f_hz``, port 1 towards the source, in a reference of 2 ``z0_ohm``.
    z0_ohm : float, default 50
        Single-ended reference impedance.
    kappa1, kappa2 : float, default 1
        Scale factors of the reflections at ports 1 and 2 (802.3 kappa_1, kappa_2).
    flip : bool, default False
        Swap the ports.

    Notes
    -----
    ``two_port`` gives the data itself on its own grid, and otherwise interpolates inside the measured range
    (:func:`~linkelf.core.signal.analog.network.interp_measured`).

    Not modelled: the noise of a lossy network, passivity or causality repair of the data, crosstalk, mode
    conversion and common mode (:class:`S4pNetwork` holds those two).

    Examples
    --------
    >>> f = np.array([0.0, 1e9, 2e9])
    >>> n = S2pNetwork("x", f, S2p(*(np.full(3, v, dtype=complex) for v in (0.1, 0.2, 0.3, 0.4))), flip=True)
    >>> complex(n.two_port(f).s21[0])
    (0.2+0j)
    """

    name: str
    f_hz: np.ndarray
    s: S2p
    z0_ohm: float = 50.0
    kappa1: float = 1.0
    kappa2: float = 1.0
    flip: bool = False
    noise: tuple = ()
    ac_coupled: object = None
    views = frozenset({"two_port"})
    noise_dependent = False
    KNOBS = (Knob("ac_coupled", "value"),)

    def __post_init__(self):
        self._refuse_noise()
        self.f_hz = np.asarray(self.f_hz, dtype=float)
        self.s = S2p(*(np.asarray(x) for x in self.s))

    @property
    def measured_f_hz(self) -> np.ndarray | None:
        return None if self.bypass else self.f_hz

    def _two_port(self, f_hz) -> S2p:
        f_hz = np.asarray(f_hz, dtype=float)
        s = self.s if np.array_equal(f_hz, self.f_hz) else S2p(*(interp_measured(x, self.f_hz, f_hz) for x in self.s))
        return _oriented(S2p(s.s11 * self.kappa1, s.s12, s.s21, s.s22 * self.kappa2), self.flip)


@dataclass
class S4pNetwork(Network):
    """All four pins of a pair per side, in both modes, from S-parameters already in memory.

    Parameters
    ----------
    name : str
    f_hz : array_like
        The measured frequencies, increasing.
    s : MixedS4p
        On ``f_hz``, side 1 towards the source; differential mode in a reference of 2 ``z0_ohm``, common mode in
        ``z0_ohm`` / 2.
    z0_ohm : float, default 50
        Single-ended reference impedance.
    kappa1, kappa2 : float, default 1
        Scale factors of the reflections at sides 1 and 2 (802.3 kappa_1, kappa_2). They scale SDD11 and SDD22
        only.
    flip : bool, default False
        Swap the sides.

    Notes
    -----
    Both views give the data itself on its own grid. Otherwise each term is interpolated by itself, inside the
    measured range (:func:`~linkelf.core.signal.analog.network.interp_measured`). A conversion term that goes through a null
    between two measured points is at its least accurate there.

    Not modelled: the noise of a lossy network, passivity or causality repair of the data, and crosstalk.

    Examples
    --------
    >>> from linkelf.core.signal.analog.sparams import through_mixed
    >>> n = S4pNetwork("x", np.array([0.0, 1e9]), through_mixed(2))
    >>> n.views == {"two_port", "four_port"}, float(n.four_port(n.f_hz).scc.s21[0]), float(n.two_port(n.f_hz).s21[0])
    (True, 1.0, 1.0)
    """

    name: str
    f_hz: np.ndarray
    s: MixedS4p
    z0_ohm: float = 50.0
    kappa1: float = 1.0
    kappa2: float = 1.0
    flip: bool = False
    noise: tuple = ()
    ac_coupled: object = None
    views = frozenset({"two_port", "four_port"})
    noise_dependent = False
    KNOBS = (Knob("ac_coupled", "value"),)
    ports: int = field(default=4, init=False)

    def __post_init__(self):
        self._refuse_noise()
        self.f_hz = np.asarray(self.f_hz, dtype=float)
        self.s = MixedS4p(*(np.asarray(x) for x in self.s))
        self._differential = S2pNetwork(self.name, self.f_hz, self.s.sdd, self.z0_ohm, self.kappa1, self.kappa2,
                                        self.flip)

    @property
    def measured_f_hz(self) -> np.ndarray | None:
        return None if self.bypass else self.f_hz

    def _two_port(self, f_hz) -> S2p:
        return self._differential.two_port(f_hz)

    def _four_port(self, f_hz) -> MixedS4p:
        f_hz = np.asarray(f_hz, dtype=float)
        s = self.s
        if not np.array_equal(f_hz, self.f_hz):
            s = MixedS4p(*(np.stack([np.stack([interp_measured(b[:, i, j], self.f_hz, f_hz) for j in (0, 1)], -1)
                                     for i in (0, 1)], -2) for b in s))
        s11, s22 = s.s11.copy(), s.s22.copy()
        s11[..., 0, 0] = s11[..., 0, 0] * self.kappa1
        s22[..., 0, 0] = s22[..., 0, 0] * self.kappa2
        s = s._replace(s11=s11, s22=s22)
        return reverse_mixed(s) if self.flip else s


#: the frames a port's reference warning skips, so that it names the line that built the port: the package's and those of
#: ``dataclasses.replace`` (prefixes of the files' paths; a prefix as long as the path itself does not match)
_SKIP_FRAMES = (os.path.join(str(Path(__file__).parents[1]), ""), os.path.splitext(dataclasses.__file__)[0])


def _reference_said(name: str, file: str, z_file_ohm: float, z0_ohm: float, reading: str, keyword: str = "s2p_as") -> str:
    """What a file in another reference than the one it is read in means: a file of one leg in ``z0_ohm`` read
    as a pair's differential mode in 2 ``z0_ohm`` halves every impedance it holds per leg, and the reverse doubles them. ``reading``:
    "differential" or "single_ended"; ``keyword``: the reading's keyword, ``s2p_as`` for a ``.s2p``, ``s1p_as`` for a port's ``.s1p``,
    whose reference says its reading when no keyword does."""
    z_ref = 2 * z0_ohm if reading == "differential" else z0_ohm
    said = f"{name}: {file} is in {z_file_ohm:g} ohm and is read as {reading}, so it is renormalized to {z_ref:g} ohm"
    one_port = keyword == "s1p_as"
    if reading == "differential" and np.isclose(z_file_ohm, z0_ohm):
        if one_port:
            said += (f". A .s1p in {z0_ohm:g} ohm is most often one leg's (single-ended) reflection: read as the pair's port, its "
                     "impedance acts at half its value (one leg's taken for the two in series). If it is one leg, give no s1p_as: a "
                     ".s1p in z0_ohm reads as one leg")
        else:
            said += (f". A file in {z0_ohm:g} ohm is most often one leg's (single-ended) data: read as a pair's differential mode, "
                     "every impedance it holds acts at half its value on each leg (an inductance at half, a capacitance at twice, a "
                     'line at half its impedance). If it is one leg, read it with s2p_as="single_ended" (a lumped part reads its file '
                     "so when per_leg=True)")
    elif reading == "single_ended" and np.isclose(z_file_ohm, 2 * z0_ohm):
        if one_port:
            said += (f". A .s1p in {2 * z0_ohm:g} ohm is most often the pair's port: read as one leg, its impedance acts at twice its "
                     "value. If it is the pair's, give no s1p_as: a .s1p in 2 z0_ohm reads as the pair's")
        else:
            said += (f". A file in {2 * z0_ohm:g} ohm is most often a pair's differential mode: read as one leg, every impedance it "
                     'holds acts at twice its value. If it is the pair\'s, read it with s2p_as="differential"')
    elif one_port and reading == "single_ended":
        said += (f": its reference is neither z0_ohm ({z0_ohm:g} ohm, one leg's) nor 2 z0_ohm ({2 * z0_ohm:g} ohm, the pair's), and "
                 'such a .s1p reads as one leg. If it is the pair\'s port, read it with s1p_as="differential", renormalized to '
                 f"{2 * z0_ohm:g} ohm")
    return said + ". If the file's header is wrong, this changes the data"


def _s1p_reading(z_file_ohm: float, z0_ohm: float, s1p_as: str | None) -> str:
    """How a port reads its ``.s1p``: as ``s1p_as`` says, else by the file's reference: the pair's port
    ("differential") in 2 ``z0_ohm``, one leg ("single_ended") in any other, ``z0_ohm`` the one it states for a leg."""
    if s1p_as is not None:
        return s1p_as
    return "differential" if np.isclose(z_file_ohm, 2 * z0_ohm) else "single_ended"


def _two_port_file(name, path, z0_ohm, f_max_hz, s2p_as, port_order) -> tuple[np.ndarray, S2p, np.ndarray]:
    """(f_hz, S, order used) of a ``.s2p`` file whose two ports are the two sides of the block."""
    if s2p_as not in ("differential", "single_ended"):
        raise ValueError(f'{name}: s2p_as must be "differential" or "single_ended", not {s2p_as!r}')
    t = read_touchstone(path)
    z_ref = 2 * z0_ohm if s2p_as == "differential" else z0_ohm
    s = t.s
    if t.z_ref_ohm != z_ref:
        warnings.warn(_reference_said(name, Path(path).name, t.z_ref_ohm, z0_ohm, s2p_as), LinkElfWarning, stacklevel=3)
        s = renormalize(s, t.z_ref_ohm, z_ref)
    order = np.array([0, 1])
    if port_order_given(port_order):
        order = resolve_port_order(port_order, 2, ("in", "out"), where=Path(path).name)
    s, f_hz, _ = limit_frequency_range(reorder_ports(s, order), t.f_hz, f_max_hz)
    return f_hz, S2p(s[:, 0, 0], s[:, 0, 1], s[:, 1, 0], s[:, 1, 1]), order


def _doubt_port_order(name, path, order, s, f_hz):
    """Warn when a given order disagrees with what detection finds in the data. The order stays the user's."""
    found = port_order_doubt(s, f_hz)
    if found is not None:
        warnings.warn(f"{name}: {Path(path).name} read in port_order {[int(p) for p in order]}, as in+ in- out+ out-, "
                      f"but its through paths look like {[int(p) for p in order[found]]}. Keeping the order given",
                      LinkElfWarning, stacklevel=3)


@dataclass
class TouchstoneNetwork(Network):
    """A measured block from a Touchstone file: one differential port per side, which is four pins.

    Parameters
    ----------
    name : str
    path : str or Path
        A ``.s4p`` file, read once by :func:`~linkelf.io.com_channels.read_channel_sparameters`, a larger ``.sNp``
        file with a ``port_order`` that picks one lane, or a ``.s2p`` file (see ``s2p_as``).
    z0_ohm : float, default 50
        Single-ended reference the file is renormalized to.
    f_max_hz : float, default inf
        Keep the data up to the first frequency at or above this.
    port_order : sequence of int or dict, optional
        Which port of the file is which pin, 0-based: a sequence (in+, in-, out+, out-), or named,
        ``{"in+": 0, "in-": 1, "out+": 2, "out-": 3}``. Give it: a Touchstone file does not say, and vendors differ.
        Four of the ports of a larger file pick one lane out of it, with its other ports terminated in the
        reference. With a ``.s2p``, (in, out) or ``{"in": 0, "out": 1}``.

        An inconsistent order is refused (:func:`~linkelf.io.touchstone.resolve_port_order`). A given order is
        checked against the through paths in the data, and a disagreement is a warning; the order stays as given
        (:func:`~linkelf.io.touchstone.port_order_doubt`). When not given, a 4-port's order is detected
        (:func:`~linkelf.io.touchstone.detect_port_order`) and a larger file is refused.
    port_delay_s : sequence of float, optional
        Per-port skew, in the new order, see :func:`~linkelf.io.touchstone.mixed_mode`. Not with a ``.s2p``, which
        has no pair to skew.
    mode : {"dd"}, default "dd"
        Which mixed-mode part the two-port view gives. Only SDD; the other parts are in ``ports=4``.
    kappa1, kappa2, flip
        See :class:`S2pNetwork` and, with ``ports=4``, :class:`S4pNetwork`.
    ports : {2, 4}, default 2
        2: the differential part alone. 4: adds the four-port view, every term of the file in both modes.
    s2p_as : {"differential", "single_ended"}, default "differential"
        What the two ports of a ``.s2p`` file are, which the file cannot say:

        - ``"differential"``: port 1 is the block's differential input and port 2 its differential output, so the
          file is SDD and its reference should be 2 ``z0_ohm``. There is no common mode in it, so ``ports=4`` is
          refused.
        - ``"single_ended"``: the file is one leg, between its two ends. The block is two such legs, equal and
          uncoupled, so SDD = SCC = the file, its reference should be ``z0_ohm``, and nothing converts.

        A file in another reference is renormalized to that one, with a warning, because a wrong header is a
        common way to get there. Either way a ``.s2p`` here has its two ports on opposite sides. One pair at one
        end of a section is a :class:`TxPort` or :class:`RxPort` with that file.
    noise : tuple, default ()
        The block's noise sources, of which a network section realizes none (the noise of a lossy network is not modelled): leave
        it empty.
    ac_coupled : AcCoupling, False or None, default None
        What is stated of a capacitor inside the data: its values (:class:`~linkelf.blocks.linear.AcCoupling`), off,
        or not stated, which behaves as off. Data that starts above the corner cannot show one, so nothing detects it. A knob, and a
        profile's parameter of that name.

    Attributes
    ----------
    data : S2pNetwork or S4pNetwork
        The file's data as the block read it, in the port order used and renormalized to the reference: the differential part, or
        with ``ports=4`` every term in both modes. Set when the block is built.
    port_order_used : tuple of int
        The order the block read the file in, 0-based.
    port_order_origin : {"given", "detected", "file"}
        Where it came from: ``port_order``, :func:`~linkelf.io.touchstone.detect_port_order`, or a ``.s2p`` taken as
        it stands.

    Warns
    -----
    LinkElfWarning
        A ``.s2p`` file whose reference is not the one ``s2p_as`` reads it in (2 ``z0_ohm`` differential, ``z0_ohm`` single
        ended): its data are renormalized to that one, which changes them if the file's header is wrong; a file in ``z0_ohm`` read
        as differential is most often one leg's, whose every impedance then acts at half its value per leg, and the warning says
        so and how to read it. A ``port_order``
        given for a ``.s4p`` or larger file that the through paths in the data disagree with
        (:func:`~linkelf.io.touchstone.port_order_doubt`): the order stays as given. With ``ports=4`` the block holds an
        :class:`S4pNetwork` of the file's data, which is built from them as read and warns of nothing itself.

    Notes
    -----
    Not modelled: crosstalk in one file (a file is one pair per side, and a crosstalk channel is a file of its own
    on the aggressor's path), the noise of a lossy network, and any passivity or causality repair of the data.

    Examples
    --------
    >>> import tempfile
    >>> p = Path(tempfile.mkdtemp()) / "thru.s4p"
    >>> row = "0 0 0 0 1 0 0 0  0 0 0 0 0 0 1 0  1 0 0 0 0 0 0 0  0 0 1 0 0 0 0 0"
    >>> _ = p.write_text("# GHz S RI R 50\\n1 " + row + "\\n2 " + row + "\\n3 " + row + "\\n")
    >>> n = TouchstoneNetwork("ch", p, port_order=(0, 1, 2, 3))
    >>> n.measured_f_hz.tolist(), abs(complex(n.two_port(n.measured_f_hz).s21[0]))
    ([1000000000.0, 2000000000.0, 3000000000.0], 1.0)
    """

    name: str
    path: str | Path
    z0_ohm: float = 50.0
    f_max_hz: float = np.inf
    port_order: object = None
    port_delay_s: object = None
    mode: str = "dd"
    kappa1: float = 1.0
    kappa2: float = 1.0
    flip: bool = False
    noise: tuple = ()
    ac_coupled: object = None
    views = frozenset({"two_port"})
    noise_dependent = False
    KNOBS = (Knob("ac_coupled", "value"),)
    data: S2pNetwork | S4pNetwork = field(init=False, repr=False)
    ports: int = field(default=2, kw_only=True)
    s2p_as: str = field(default="differential", kw_only=True)
    port_order_used: tuple = field(init=False)
    port_order_origin: str = field(init=False)

    def __post_init__(self):
        self._refuse_noise()
        if self.mode != "dd":
            raise NotImplementedError(f"{self.name}: only the differential part (mode 'dd'), not {self.mode!r}: "
                                      "the other parts need the n-port view, ports=4")
        _four_port_ready(self)
        suffix = Path(self.path).suffix.lower()
        if suffix == ".s1p":
            raise ValueError(f"{self.name}: a .s1p file is one port, the end of a section: give it to TxPort or RxPort")
        settings = (self.z0_ohm, self.kappa1, self.kappa2, self.flip)
        given = port_order_given(self.port_order)
        if suffix == ".s2p":
            if self.port_delay_s is not None:
                raise ValueError(f"{self.name}: port_delay_s skews the legs of a pair, and a .s2p has no pair")
            f_hz, s, order = _two_port_file(self.name, self.path, self.z0_ohm, self.f_max_hz, self.s2p_as,
                                            self.port_order)
            self.port_order_used, self.port_order_origin = tuple(order.tolist()), "given" if given else "file"
            if self.ports == 2:
                self.data = S2pNetwork(self.name, f_hz, s, *settings)
            elif self.s2p_as == "single_ended":
                self.data = S4pNetwork(self.name, f_hz, decoupled_mixed(s, s), *settings)
            else:
                raise ValueError(f'{self.name}: a .s2p read as differential has no common mode, so no ports=4: use '
                                 'ports=2, or s2p_as="single_ended" if the file is one of two equal legs')
            return
        c = read_channel_sparameters(self.path, self.z0_ohm, self.f_max_hz, self.port_order, self.port_delay_s)
        self.port_order_used, self.port_order_origin = tuple(c.port_order.tolist()), "given" if given else "detected"
        if given:
            _doubt_port_order(self.name, self.path, c.port_order, c.s, c.f_hz)
        if self.ports == 4:
            self.data = S4pNetwork(self.name, c.f_hz, mixed_s4p(c.mixed), *settings)
        else:
            sdd = c.mixed.sdd
            self.data = S2pNetwork(self.name, c.f_hz, S2p(sdd[:, 0, 0], sdd[:, 0, 1], sdd[:, 1, 0], sdd[:, 1, 1]),
                                   *settings)

    @property
    def measured_f_hz(self) -> np.ndarray | None:
        return None if self.bypass else self.data.f_hz

    def _two_port(self, f_hz) -> S2p:
        return self.data.two_port(f_hz)

    def _four_port(self, f_hz) -> MixedS4p:
        if self.ports != 4:
            raise _no_four_port(self)
        return self.data.four_port(f_hz)


def _is_default(value, default) -> bool:
    """Whether a piece's parametric value is its default (None for a required one), arrays and infinities included."""
    if value is None or default is None:
        return value is default
    try:
        return bool(np.array_equal(np.asarray(value, dtype=float), np.asarray(default, dtype=float)))
    except (TypeError, ValueError):
        return value == default


# What a piece of a link takes beside its parametric model: ``sparams=``, its S-parameters from data. One keyword
# for one meaning, as the active blocks take it (:class:`SparamsOption`): a path, a :class:`TouchstoneFile` entry or a mapping of its
# fields, a network block already in memory, or a list of those cascaded in signal order (a :class:`NetworkGroup` inside the piece).
# The piece's ``z0_ohm`` is the reference every file is renormalized to, its ``ports=4`` asks for both modes of every part, and its
# ``flip`` turns the whole piece round: the cascade reversed and each part turned. A piece from data has no knobs but ``bypass``. Its
# parametric model or its data, never both and never neither. The pieces share these functions (a piece holds its data's block in
# ``_data``, None for its parametric model), so that no public class gains a base or a method.

def _take_model(block, required: tuple, optional: dict) -> None:
    """Check a piece's model, either its parametric values or ``sparams``, and build its data's block once."""
    given = [n for n in required if getattr(block, n) is not None]
    given += [n for n, d in optional.items() if not _is_default(getattr(block, n), d)]
    if block.sparams is None:
        missing = [n for n in required if getattr(block, n) is None]
        if missing:
            raise ValueError(f"{block.name}: give its parametric model ({', '.join(missing)} missing) or sparams=, its "
                             "S-parameters from data")
        block._data = None
        return
    if given:
        raise ValueError(f"{block.name}: give its parametric model or sparams=, not both: {', '.join(given)} given with sparams")
    block._data = _piece_data(block.name, block.sparams, z0_ohm=block.z0_ohm, ports=block.ports, stacklevel=5)
    block.KNOBS = ()                                   # a piece from data has only bypass (Block.knobs reads the block's KNOBS)


def _data_grid(block) -> np.ndarray | None:
    """None for the parametric model, which takes any grid; with data, its grid (several parts: their overlap), past which there is
    no value. None when bypassed."""
    return None if block.bypass or block._data is None else block._data.measured_f_hz


def _measured_refusal(block, unknown) -> str | None:
    """Why a piece from data refuses a knob its class has (:meth:`Block.with_settings <linkelf.blocks.base.Block.with_settings>`
    asks): it is measured."""
    if block._data is None:
        return None
    return (f"{block.name} is measured (its S-parameters from data, sparams=), so it has no knob {list(unknown)}: a piece from data "
            "has only bypass; give its parametric model to set or search them")


def _data_two_port(block, f_hz) -> S2p:
    s = block._data.two_port(f_hz)
    return reverse_s2p(s) if getattr(block, "flip", False) else s


def _data_four_port(block, f_hz) -> MixedS4p:
    m = block._data.four_port(f_hz)
    return reverse_mixed(m) if getattr(block, "flip", False) else m


@dataclass
class PackageNetwork(Network):
    """A package: :func:`~linkelf.core.signal.analog.channel.package_chain_s2p`, with its parameters as block settings, or its
    S-parameters from data (``sparams=``).

    Parameters
    ----------
    name : str
    length_mm, z_pkg_ohm : float or array_like, optional
        Trace length and differential trace impedance, per segment, die side first. Required for the parametric model.
    gamma_coeffs_per_mm : array_like, optional
        ``[gamma_0, a_1, a_2]``, see :func:`~linkelf.core.signal.analog.sparams.line_propagation_per_mm`. Required for the
        parametric model.
    tau_ns_per_mm : float, optional
        Trace delay. Required for the parametric model.
    c_pad_f, c_ball_f, l_comp_h, c_bump_f : float or array_like, default 0
        Per segment: pad and ball shunt capacitance, series inductance and bump capacitance.
    z0_ohm : float, default 50
        Single-ended reference; with ``sparams``, the reference every file is renormalized to.
    flip : bool, default False
        False: the die is on port 1, as a Tx package in signal order. True: the die is on port 2, as an Rx
        package in signal order. With ``sparams``, the whole piece turned round: its parts in reverse order, each turned,
        so the file of a package given die first serves either side.
    noise : tuple, default ()
        The block's noise sources, of which a network section realizes none: leave it empty.
    ports : {2, 4}, default 2
        4: adds the four-port view, see the notes. With ``sparams``, both modes of every part, which a ``.s2p`` read as
        differential does not have.
    z_cm_ohm : float or array_like, optional
        Common-mode impedance of the trace, per segment, in the four-port view. It is the impedance of the two legs
        in parallel, Z_even / 2 of the pair. Default: ``z_pkg_ohm``, see the notes.
    sparams : path, TouchstoneFile, mapping, network block, or list of them, optional, keyword only
        In place of the parametric model: the package's S-parameters from data, a list cascaded in signal order with the
        die first (:class:`TouchstoneFile` says how each file is read; a block in memory, :class:`S2pNetwork`,
        :class:`S4pNetwork` or :class:`TouchstoneNetwork`, needs no file). The block then has no knobs but ``bypass``. A
        ``.s2p`` reads as the pair's differential mode in 2 ``z0_ohm`` unless its entry says ``s2p_as="single_ended"``; for two
        equal uncoupled legs the two are the same data in their own references, so a file of one leg in ``z0_ohm`` is given with
        ``s2p_as="single_ended"``, and one read otherwise warns that its impedances act at half per leg.

    Attributes
    ----------
    measured_f_hz : numpy.ndarray or None
        None for the parametric model; with ``sparams``, the data's grid.

    Raises
    ------
    ValueError
        Neither the parametric model (a required value missing) nor ``sparams``; both; an entry that is not one; a table of
        settings in ``sparams``; ``ports=4`` on data without both modes; and what :class:`TouchstoneNetwork` refuses of a file.
    FileNotFoundError
        A file of ``sparams`` that does not exist.

    Warns
    -----
    LinkElfWarning
        A file of ``sparams`` that is not passive, or whose step is too coarse for its delay (:func:`touchstone_checks`), and
        what :class:`TouchstoneNetwork` warns of.

    Notes
    -----
    The block holds what 802.3's package model holds, so the die's resistive termination is not in it: that is
    a :class:`TxPort` or :class:`RxPort`.

    The four-port view has no mode conversion, because the 93A model of a package has none, and its SDD is the
    two-port view. Its SCC is :func:`~linkelf.core.signal.analog.channel.package_chain_s2p` with ``common_mode=True``: the two
    legs in parallel, so the reference is ``z0_ohm`` / 2, a shunt capacitance doubles and a series inductance
    halves. Those two are right for any pair, and leave the S-parameters of the elements equal in both modes. Annex 93A says nothing here: it works on differential
    parameters only.

    The trace is an assumption. That function doubles Z_c into a formula whose reference is twice its argument, which
    makes the trace a line of impedance Z_c in the common-mode reference: a 95 ohm pair is a 95 ohm line in
    25 ohm, a reflection of 0.58 at each end. Two uncoupled legs would have Z_c / 4 and a reflection of -0.03, and a
    real coupled pair lies between, at Z_even / 2. ``z_cm_ohm`` gives the real value; the delay and the loss
    stay those of the differential mode either way.

    Not modelled: crosstalk in the package, and anything the 93A model leaves out.

    With ``sparams`` the package is its data: what a file holds is checked and said, never repaired (:func:`touchstone_checks`;
    its causality is not checked), and beyond its frequencies the section's rules extend the section's H(f).

    Examples
    --------
    >>> p = PackageNetwork("pkg", 12.0, 95.0, [0.0, 1e-3, 1e-4], 0.006, c_pad_f=120e-15, c_ball_f=80e-15)
    >>> s = p.two_port(np.array([0.0, 10e9]))
    >>> round(float(abs(s.s21[0])), 12), bool(abs(s.s21[1]) < 1)
    (1.0, True)
    >>> f = np.linspace(0.0, 20e9, 201)
    >>> data = PackageNetwork("pkg", sparams=S2pNetwork("pkg_data", f, p.two_port(f)))
    >>> bool(np.array_equal(data.two_port(f).s21, p.two_port(f).s21)), np.array_equal(data.measured_f_hz, f), sorted(data.knobs())
    (True, True, ['bypass'])
    """

    name: str
    length_mm: object = None
    z_pkg_ohm: object = None
    gamma_coeffs_per_mm: object = None
    tau_ns_per_mm: float | None = None
    c_pad_f: object = 0.0
    c_ball_f: object = 0.0
    l_comp_h: object = 0.0
    c_bump_f: object = 0.0
    z0_ohm: float = 50.0
    flip: bool = False
    noise: tuple = ()
    views = frozenset({"two_port"})
    noise_dependent = False
    KNOBS = (Knob("length_mm", "value", "mm"),)
    ports: int = field(default=2, kw_only=True)
    z_cm_ohm: object = field(default=None, kw_only=True)
    sparams: object = field(default=None, kw_only=True)
    _data = None                            # the parametric model; else its data's block, built once
    measured_f_hz = property(_data_grid, doc="None for the parametric model, which takes any grid; with ``sparams``, the data's grid "
                                             "(several parts: their overlap), past which there is no value. None when bypassed.")
    _no_knob_why = _measured_refusal

    def __post_init__(self):
        self._refuse_noise()
        _four_port_ready(self)
        _take_model(self, ("length_mm", "z_pkg_ohm", "gamma_coeffs_per_mm", "tau_ns_per_mm"),
                         {"c_pad_f": 0.0, "c_ball_f": 0.0, "l_comp_h": 0.0, "c_bump_f": 0.0, "z_cm_ohm": None})

    def _chain(self, f_hz, z_c, common_mode=False) -> S2p:
        s = package_chain_s2p(np.asarray(f_hz, dtype=float), self.length_mm, self.c_pad_f, self.c_ball_f, z_c,
                              self.z0_ohm, self.gamma_coeffs_per_mm, self.tau_ns_per_mm, self.l_comp_h, self.c_bump_f,
                              common_mode=common_mode)
        return _oriented(s, self.flip)

    def _two_port(self, f_hz) -> S2p:
        if self._data is not None:
            return _data_two_port(self, f_hz)
        return self._chain(f_hz, self.z_pkg_ohm)

    def _four_port(self, f_hz) -> MixedS4p:
        if self.ports != 4:
            raise _no_four_port(self)
        if self._data is not None:
            return _data_four_port(self, f_hz)
        z_c = self.z_pkg_ohm if self.z_cm_ohm is None else self.z_cm_ohm
        return decoupled_mixed(self.two_port(f_hz), self._chain(f_hz, z_c, common_mode=True))


@dataclass
class BoardNetwork(Network):
    """A board trace: :func:`~linkelf.core.signal.analog.channel.board_s2p`, with its parameters as block settings, or its
    S-parameters from data (``sparams=``).

    Parameters
    ----------
    name : str
    length_mm : float, optional
        Trace length; 0 leaves the line out. Required for the parametric model.
    z_c_ohm : float, optional
        Differential trace impedance. Required for the parametric model.
    gamma_coeffs_per_mm : array_like, optional
        ``[gamma_0, a_1, a_2]``, see :func:`~linkelf.core.signal.analog.sparams.line_propagation_per_mm`. Required for the
        parametric model.
    tau_ns_per_mm : float, optional
        Trace delay. Required for the parametric model.
    c_near_f, c_far_f : float, default 0
        Shunt capacitance at the line's two ends (802.3 C_0 at the device, C_1 at the connector).
    z0_ohm : float, default 50
        Single-ended reference; with ``sparams``, the reference every file is renormalized to.
    flip : bool, default False
        False: port 1 is the device side, as a Tx board in signal order. True: as an Rx board in signal order. With
        ``sparams``, the whole piece turned round: its parts in reverse order, each turned.
    noise : tuple, default ()
        The block's noise sources, of which a network section realizes none: leave it empty.
    ports : {2, 4}, default 2
        4: adds the four-port view, see the notes. With ``sparams``, both modes of every part.
    z_cm_ohm : float, optional
        Common-mode impedance of the trace in the four-port view, as in :class:`PackageNetwork`. Default:
        ``z_c_ohm``.
    sparams : path, TouchstoneFile, mapping, network block, or list of them, optional, keyword only
        In place of the parametric model: the trace's S-parameters from data, a list cascaded in signal order from the device
        side, as :class:`PackageNetwork` takes them. The block then has no knobs but ``bypass``.

    Attributes
    ----------
    measured_f_hz : numpy.ndarray or None
        None for the parametric model; with ``sparams``, the data's grid.

    Raises
    ------
    ValueError
        Neither the parametric model nor ``sparams``, or both, and what :class:`PackageNetwork` refuses of ``sparams``.
    FileNotFoundError
        A file of ``sparams`` that does not exist.

    Warns
    -----
    LinkElfWarning
        As :class:`PackageNetwork`.

    Notes
    -----
    The four-port view has no mode conversion, and its SDD is the two-port view. Annex 93A has no common-mode model
    of a board. Its SCC applies the package's rule to the same elements (:func:`~linkelf.core.signal.analog.channel.board_s2p` with
    ``common_mode=True``), with the same assumption about the trace, stated at :class:`PackageNetwork`.

    Not modelled: vias beyond the two capacitances, crosstalk between traces, skew between the legs, and the noise
    of a lossy trace.

    Examples
    --------
    >>> b = BoardNetwork("brd", 100.0, 100.0, [0.0, 0.0, 0.0], 0.006)
    >>> s = b.two_port(np.array([0.0, 5e9]))
    >>> [round(float(abs(x)), 12) for x in s.s21]
    [1.0, 1.0]
    >>> BoardNetwork("brd", 100.0, 100.0, [0.0, 0.0, 0.0], 0.006, sparams="trace.s4p")
    Traceback (most recent call last):
        ...
    ValueError: brd: give its parametric model or sparams=, not both: length_mm, z_c_ohm, gamma_coeffs_per_mm, tau_ns_per_mm given with sparams
    """

    name: str
    length_mm: float | None = None
    z_c_ohm: float | None = None
    gamma_coeffs_per_mm: object = None
    tau_ns_per_mm: float | None = None
    c_near_f: float = 0.0
    c_far_f: float = 0.0
    z0_ohm: float = 50.0
    flip: bool = False
    noise: tuple = ()
    views = frozenset({"two_port"})
    noise_dependent = False
    KNOBS = (Knob("length_mm", "value", "mm"),)
    ports: int = field(default=2, kw_only=True)
    z_cm_ohm: float | None = field(default=None, kw_only=True)
    sparams: object = field(default=None, kw_only=True)
    _data = None                            # the parametric model; else its data's block, built once
    measured_f_hz = property(_data_grid, doc="None for the parametric model, which takes any grid; with ``sparams``, the data's grid "
                                             "(several parts: their overlap), past which there is no value. None when bypassed.")
    _no_knob_why = _measured_refusal

    def __post_init__(self):
        self._refuse_noise()
        _four_port_ready(self)
        _take_model(self, ("length_mm", "z_c_ohm", "gamma_coeffs_per_mm", "tau_ns_per_mm"),
                         {"c_near_f": 0.0, "c_far_f": 0.0, "z_cm_ohm": None})

    def _trace(self, f_hz, z_c, common_mode=False) -> S2p:
        s = board_s2p(np.asarray(f_hz, dtype=float), self.length_mm, self.c_near_f, self.c_far_f, z_c, self.z0_ohm,
                      self.gamma_coeffs_per_mm, self.tau_ns_per_mm, common_mode=common_mode)
        return _oriented(s, self.flip)

    def _two_port(self, f_hz) -> S2p:
        if self._data is not None:
            return _data_two_port(self, f_hz)
        return self._trace(f_hz, self.z_c_ohm)

    def _four_port(self, f_hz) -> MixedS4p:
        if self.ports != 4:
            raise _no_four_port(self)
        if self._data is not None:
            return _data_four_port(self, f_hz)
        z_c = self.z_c_ohm if self.z_cm_ohm is None else self.z_cm_ohm
        return decoupled_mixed(self.two_port(f_hz), self._trace(f_hz, z_c, common_mode=True))


@dataclass
class RlgcLine(Network):
    """A short uniform line from its per-length RLGC law, exact at every frequency: an interposer's redistribution line, say, whose
    characteristic impedance rises towards DC (a thin line's RC regime), which a line of one impedance does not hold.

    The law (:func:`~linkelf.core.signal.analog.sparams.rlgc_line_s2p`): Z'(f) = R_dc sqrt(1 + j f / f_d) + j 2 pi f L and
    Y'(f) = 2 pi f C (tan_delta + j) per mm, causal, the line's ABCD matrix taken whole (distributed, never lumped).

    Parameters
    ----------
    name : str
    length_mm : float
        0 is a through.
    r_dc_ohm_per_mm, l_h_per_mm, c_f_per_mm : float
        Series resistance at DC, inductance at high frequency and shunt capacitance, per mm. See ``per_leg``.
    skin_corner_hz : float, optional
        f_d, where the skin effect starts; None: R_dc at every frequency.
    tan_delta : float, default 0
        The dielectric's loss tangent.
    z0_ohm : float, default 50
        Single-ended reference.
    per_leg : bool, default False
        False: the numbers are the differential mode's line. True: one line on each leg (a single-ended signal's, as the
        source gives it), the differential mode seeing twice its Z' and half its Y'.
    noise : tuple, default ()
        The block's noise sources, of which a network section realizes none: leave it empty.
    ports : {2, 4}, default 2
        4: adds the four-port view: the two legs uncoupled, so no conversion, the common mode the same S-parameters.

    Raises
    ------
    ValueError
        A length or a per-length value below 0, a skin corner not above 0.

    Notes
    -----
    Not modelled: the line's own thermal noise (through its loss), coupling to a neighbouring line, and anything past a uniform
    line (bends, vias, the bump's landing pads, which are parts of their own).

    Examples
    --------
    An interposer's line, 0.5 mm of the row the OCI-type link takes: its loss at 26.6 GHz in 50 ohm, and its DC,
    the line's resistance in series:

    >>> ln = RlgcLine("rdl", 0.5, 5.15, 0.324e-9, 137e-15, skin_corner_hz=4.91e9, tan_delta=0.002, per_leg=True)
    >>> s = ln.two_port(np.array([0.0, 26.5625e9]))
    >>> round(float(s.s21[0].real), 6), round(float(20 * np.log10(abs(s.s21[1]))), 3)
    (0.974896, -0.399)
    """

    name: str
    length_mm: float
    r_dc_ohm_per_mm: float
    l_h_per_mm: float
    c_f_per_mm: float
    skin_corner_hz: float | None = None
    tan_delta: float = 0.0
    z0_ohm: float = 50.0
    per_leg: bool = False
    noise: tuple = ()
    views = frozenset({"two_port"})
    noise_dependent = False
    KNOBS = (Knob("length_mm", "value", "mm"),)
    ports: int = field(default=2, kw_only=True)

    def __post_init__(self):
        self._refuse_noise()
        _four_port_ready(self)
        rlgc_line_s2p(np.zeros(1), self.length_mm, self.r_dc_ohm_per_mm, self.l_h_per_mm, self.c_f_per_mm, self.z0_ohm,
                      skin_corner_hz=self.skin_corner_hz, tan_delta=self.tan_delta)

    @property
    def measured_f_hz(self) -> None:
        """None: the law takes any grid."""
        return None

    def _two_port(self, f_hz) -> S2p:
        z_ref = self.z0_ohm if self.per_leg else 2.0 * self.z0_ohm
        return rlgc_line_s2p(np.asarray(f_hz, dtype=float), self.length_mm, self.r_dc_ohm_per_mm, self.l_h_per_mm, self.c_f_per_mm,
                             z_ref, skin_corner_hz=self.skin_corner_hz, tan_delta=self.tan_delta)

    def _four_port(self, f_hz) -> MixedS4p:
        if self.ports != 4:
            raise _no_four_port(self)
        s = self._two_port(f_hz)
        return decoupled_mixed(s, s)


@dataclass
class NetworkGroup(Network):
    """Networks that cascade as one block, so that a section's fold takes them as a group.

    The star product is associative as mathematics and not bit for bit, so where one cascade must match another exactly, the
    grouping has to be the same (:func:`~linkelf.core.signal.analog.network.cascade_network`, Notes). A section folds its blocks from the
    left. A group holds a run of them, folded on its own, and the section sees one block.

    Parameters
    ----------
    name : str
    blocks : sequence of Network
        In signal order, on one reference.
    kappa1, kappa2 : float, default 1
        Scale factors of the reflections of the group at its ports 1 and 2 (802.3 kappa_1, kappa_2).
    noise : tuple, default ()
        The block's noise sources, of which a network section realizes none: leave it empty.
    ports : {2, 4}, default 2
        4: adds the four-port view, for which every member needs ``ports=4``.

    Attributes
    ----------
    z0_ohm : float
        The members' reference.
    measured_f_hz : numpy.ndarray or None
        :func:`~linkelf.core.signal.analog.network.section_grid` of the members' grids. None when no member is measured.

    Notes
    -----
    A group is one block to its section, so what is inside it has no name on the link and cannot join a path. To replace a
    member, build the group again.

    Examples
    --------
    >>> a, b = (BoardNetwork(n, 50.0, 100.0, [0.0, 1e-3, 1e-4], 0.006) for n in ("a", "b"))
    >>> f = np.array([1e9, 2e9])
    >>> g = NetworkGroup("ab", (a, b))
    >>> bool(np.array_equal(g.two_port(f).s21, cascade_network([a.two_port(f), b.two_port(f)]).s21)), g.z0_ohm
    (True, 50.0)
    """

    name: str
    blocks: tuple
    kappa1: float = 1.0
    kappa2: float = 1.0
    noise: tuple = ()
    views = frozenset({"two_port"})
    noise_dependent = False
    ports: int = field(default=2, kw_only=True)

    def __post_init__(self):
        self._refuse_noise()
        self.blocks = tuple(self.blocks)
        _four_port_ready(self)
        references = sorted({b.z0_ohm for b in self.blocks})
        if len(references) != 1:
            raise ValueError(f"{self.name}: a group needs one reference, not {[(b.name, b.z0_ohm) for b in self.blocks]}")
        if self.ports == 4 and any("four_port" not in b.views for b in self.blocks):
            raise ValueError(f"{self.name}: with ports=4 every member needs both modes")

    @property
    def z0_ohm(self) -> float:
        return self.blocks[0].z0_ohm

    @property
    def measured_f_hz(self) -> np.ndarray | None:
        grids = [b.measured_f_hz for b in self.blocks if b.measured_f_hz is not None]
        return section_grid(grids) if grids else None

    def _two_port(self, f_hz) -> S2p:
        f_hz = np.asarray(f_hz, dtype=float)
        s = cascade_network([b.two_port(f_hz) for b in self.blocks], f_hz.size)
        return S2p(s.s11 * self.kappa1, s.s12, s.s21, s.s22 * self.kappa2)

    def _four_port(self, f_hz) -> MixedS4p:
        if self.ports != 4:
            raise _no_four_port(self)
        if self.kappa1 != 1 or self.kappa2 != 1:
            raise NotImplementedError(f"{self.name}: kappa_1 and kappa_2 scale the differential reflections, and the four-port "
                                      "view has no rule for the other terms")
        f_hz = np.asarray(f_hz, dtype=float)
        return cascade_mixed_network([b.four_port(f_hz) for b in self.blocks], f_hz.size)


# ------------------------------------------------------------------ a piece of a link from data

#: how far the largest singular value of S may exceed 1 before a piece's file, or a section's cascade, is said not to be passive
#: (0.0087 dB); nothing repairs it
_PASSIVITY_TOLERANCE = 1e-3

#: the keys of a file entry given as a mapping: the fields of :class:`TouchstoneFile`
_FILE_KEYS = ("path", "port_order", "s2p_as", "f_max_hz", "reverse")

#: the largest phase a through path may turn between two points of a file, its median over the points, in radians, before the step
#: is said to be too coarse for its delay: a quarter turn, so a step of 1 / (4 x delay), the rule's 1 / (2 x delay) with a factor of
#: two of room, since a delay near that limit reads unreliably and one past it as a shorter or a negative one
_PHASE_STEP_RAD = np.pi / 2

#: how far below the through path's peak a point may be and still count in the phase-step check (a notch's phase is noise)
_PHASE_FLOOR = 1e-3

#: the median turn between points above which a through path's phase is said to rise, in radians: a delay between half a turn and
#: a turn per point reads as a rising phase, which a causal passive through path does not have at this rate
_PHASE_RISE_RAD = np.pi / 8


@dataclass(frozen=True)
class TouchstoneFile:
    """One Touchstone file standing for a piece of a link, or a part of one, and how to read it.

    A piece (:class:`PackageNetwork`, :class:`BoardNetwork`, :class:`ConnectorNetwork`, the lumped parts) takes one or more of
    these as ``sparams=``, cascaded in signal order. Each is read as :class:`TouchstoneNetwork` reads a file, with its checks and
    refusals, renormalized to the piece's reference (``z0_ohm``), with both modes when the piece has ``ports=4``.

    Parameters
    ----------
    path : str or Path
        A ``.s2p``, ``.s4p`` or larger ``.sNp`` file.
    port_order : sequence of int or dict, optional
        Which port of the file is which pin, 0-based, as :class:`TouchstoneNetwork` takes it: (in+, in-, out+, out-) or named,
        (in, out) for a ``.s2p``. Required for a file larger than four ports; a four-port's is detected from its through paths when
        not given, and a given one is checked against them.
    s2p_as : {"differential", "single_ended"}, optional
        What the two ports of a ``.s2p`` file are (:class:`TouchstoneNetwork`); not used for a larger file. Default: as the piece
        reads its own numbers: ``"single_ended"`` in a lumped part with ``per_leg=True``, whose number is one leg's,
        ``"differential"`` everywhere else (a pair's differential mode in 2 ``z0_ohm``, as :class:`TouchstoneNetwork` reads one).
    f_max_hz : float, default inf
        Keep the data up to the first frequency at or above this.
    reverse : bool, default False
        Read this file from its output side to its input side (:class:`TouchstoneNetwork`'s ``flip``), this file only; the
        piece's own ``flip`` turns the whole piece.

    Examples
    --------
    >>> TouchstoneFile.of({"path": "board.s4p", "port_order": [0, 2, 1, 3]}).port_order
    (0, 2, 1, 3)
    >>> TouchstoneFile.of("pkg.s2p").reverse, TouchstoneFile.of(TouchstoneFile("pkg.s2p", reverse=True)).reverse
    (False, True)
    """

    path: object
    port_order: object = None
    s2p_as: str | None = None
    f_max_hz: float = np.inf
    reverse: bool = False

    def __post_init__(self):
        if isinstance(self.port_order, list):
            object.__setattr__(self, "port_order", tuple(self.port_order))

    @classmethod
    def of(cls, entry) -> "TouchstoneFile":
        """An entry as a :class:`TouchstoneFile`: itself, a path, or a mapping of its fields (as a profile or a JSON value holds it).

        Raises
        ------
        ValueError
            A mapping with a key that is not a field, or with no ``path``; anything else that is not a path.
        """
        if isinstance(entry, cls):
            return entry
        if isinstance(entry, (str, Path)):
            return cls(entry)
        if isinstance(entry, Mapping):
            unknown = sorted(set(entry) - set(_FILE_KEYS))
            if unknown or "path" not in entry:
                raise ValueError(f"a Touchstone file entry takes {list(_FILE_KEYS)}, its path among them; not {unknown or 'no path'}")
            return cls(**dict(entry))
        raise ValueError(f"a Touchstone file entry is a path, a mapping of {list(_FILE_KEYS)} or a TouchstoneFile, not {entry!r}")


def _largest_singular_value(s: np.ndarray, f_hz) -> tuple[float, float]:
    """(the largest singular value of S over its frequencies, the frequency where it is)."""
    sigma = np.linalg.svd(np.asarray(s), compute_uv=False)[:, 0]
    k = int(np.argmax(sigma))
    return float(sigma[k]), float(np.asarray(f_hz)[k])


def _s_matrix(s: S2p) -> np.ndarray:
    return np.stack([np.stack([s.s11, s.s12], -1), np.stack([s.s21, s.s22], -1)], -2)


def _passivity_said(label: str, what: str, sigma: float, f_hz: float) -> str:
    return (f"{label}: {what} is not passive: the largest singular value of its S is {sigma:.6f} at {f_hz / 1e9:.4g} GHz, above 1 "
            f"by more than {_PASSIVITY_TOLERANCE:g}; nothing repairs it")


def _phase_step(s21: np.ndarray, f_hz: np.ndarray) -> tuple[float, float, float] | None:
    """(the delay the through path's phase reads, s; the widest step, Hz; the median turn between two points, rad) where the step is
    too coarse for the delay: a median turn above :data:`_PHASE_STEP_RAD` between points, or a phase that rises by a median turn
    above :data:`_PHASE_RISE_RAD` per point (a delay past half a turn per step reads as a negative one; the delay returned is then
    that negative reading); None where it is fine. The median, not the largest turn, so that a noisy point does not speak for the
    file. Points below :data:`_PHASE_FLOOR` of the peak are left out."""
    s21, f_hz = np.asarray(s21), np.asarray(f_hz, dtype=float)
    if f_hz.size < 3:
        return None
    peak = float(np.max(np.abs(s21)))
    if not peak > 0:                                            # no through path to read (a port order that misses it)
        return None
    keep = np.abs(s21) >= _PHASE_FLOOR * peak
    pair = keep[1:] & keep[:-1] & (np.diff(f_hz) > 0)
    if not np.any(pair):
        return None
    turn = np.angle(s21[1:][pair] / s21[:-1][pair])               # the wrapped turn between two points: -2 pi tau df for a delay
    df = np.diff(f_hz)[pair]
    delay = float(np.median(-turn / (2 * np.pi * df)))
    median = float(np.median(turn))
    if median > _PHASE_RISE_RAD:
        return min(delay, 0.0), float(np.max(df)), abs(median)
    if -median > _PHASE_STEP_RAD:
        return delay, float(np.max(df)), abs(median)
    return None


def _phase_said(label: str, what: str, found) -> str:
    delay, step, turn = found
    if delay <= 0:
        return (f"{label}: {what}'s through path turns by {turn:.3g} rad between points of up to {step / 1e6:.4g} MHz (the median) "
                f"and its phase rises with frequency: a delay longer than 1 / (2 x step) = {1e9 / (2 * step):.4g} ns reads as a shorter "
                "or negative one, so its step is too coarse for its delay (or the data are not causal); the phase between its points "
                "is wrong and nothing can tell")
    return (f"{label}: {what}'s through path turns by {turn:.3g} rad between points of up to {step / 1e6:.4g} MHz (the median), for "
            f"a delay of about {delay * 1e9:.4g} ns: the step should be below 1 / (2 x delay) = {1 / (2 * delay) / 1e6:.4g} MHz with "
            f"room (under a quarter turn per point, {1 / (4 * delay) / 1e6:.4g} MHz), or the phase between its points is wrong")


def _file_said(label: str, block) -> list[str]:
    """What a file block's data say against passivity and the phase step, as sentences (its warnings at build, its run's after)."""
    said = []
    path = Path(block.path)
    t = read_touchstone(path)
    sigma, f_at = _largest_singular_value(t.s, t.f_hz)
    if sigma > 1.0 + _PASSIVITY_TOLERANCE:
        said.append(_passivity_said(label, path.name, sigma, f_at))
    f = np.asarray(block.data.f_hz, dtype=float)
    found = _phase_step(block.data.two_port(f).s21, f)
    if found is not None:
        said.append(_phase_said(label, path.name, found))
    return said


def _piece_data(name: str, sparams, *, z0_ohm: float, ports: int, stacklevel: int = 5, s2p_as: str = "differential") -> Network:
    """A piece's ``sparams`` as one block: each entry read once (:func:`_measured_block`) into the piece's reference, several
    cascaded in order in a :class:`NetworkGroup`; each file's passivity and phase step said as Python warnings. ``s2p_as``: how a
    ``.s2p`` entry that does not say is read, as the piece reads its own numbers."""
    if isinstance(sparams, Mapping) and "path" not in sparams:
        raise ValueError(f"{name}: a piece from data has no settings, so sparams= takes no table of them: give a path, a file "
                         "entry, a network block, or a list of them in signal order")
    entries = list(sparams) if isinstance(sparams, (list, tuple)) else [sparams]
    if not entries:
        raise ValueError(f"{name}: sparams= is empty: give a path, a file entry, a network block, or a list of them")
    parts = [_measured_block(name if len(entries) == 1 else f"{name}[{k}]", e, ports, None, z0_ohm=z0_ohm, s2p_as=s2p_as)
             for k, e in enumerate(entries)]
    for b in parts:
        if isinstance(b, TouchstoneNetwork):
            for w in _file_said(b.name, b):
                warnings.warn(w, LinkElfWarning, stacklevel=stacklevel)           # at the caller that built the piece
    return parts[0] if len(parts) == 1 else NetworkGroup(name, tuple(parts), ports=ports)


def _touchstone_cascade(name: str, files, *, ports: int = 2, z0_ohm: float = 50.0) -> Network:
    """A piece with no role class (a photodiode's package, a cable, a fixture) from its files: one :class:`TouchstoneNetwork`, or a
    :class:`NetworkGroup` of them in order, read and checked as a piece's ``sparams`` are."""
    return _piece_data(name, files, z0_ohm=z0_ohm, ports=ports, stacklevel=3)


def _pieces(where) -> list:
    """The blocks of a link (in order, the through path first), a block or a sequence of blocks."""
    if hasattr(where, "blocks") and isinstance(getattr(where, "blocks"), Mapping):            # a Link
        return list(where.blocks.values())
    return list(where) if isinstance(where, (list, tuple)) else [where]


def _touchstone_blocks(where) -> list:
    """The :class:`TouchstoneNetwork` blocks of a link, a block or a sequence of blocks, with the name of the piece that holds
    each: a piece's data, a group's members and a section's included; not what a channel block holds inside itself."""
    out = []

    def walk(block, holder):
        if getattr(block, "bypass", False):                     # a bypassed block reads nothing into the run
            return
        if isinstance(block, TouchstoneNetwork):
            out.append((holder, block))
        elif _is_piece(block) and block._data is not None:
            walk(block._data, block.name)
        elif isinstance(block, NetworkGroup) or type(block) is NetworkSection:      # a channel block's files are its own
            for b in block.blocks:
                walk(b, holder if type(block) is NetworkSection else block.name)

    for b in _pieces(where):
        walk(b, b.name)
    return out


def _is_piece(block) -> bool:
    """Whether a block is a piece that takes ``sparams=`` beside its parametric model."""
    return isinstance(block, (PackageNetwork, BoardNetwork, ConnectorNetwork, _Lumped))


def _holds_data(block) -> bool:
    """Whether a block is, or holds, a passive piece's S-parameters from data."""
    if isinstance(block, (TouchstoneNetwork, S2pNetwork, S4pNetwork)):
        return True
    if _is_piece(block):
        return block._data is not None
    if isinstance(block, NetworkGroup):
        return any(_holds_data(b) for b in block.blocks)
    return False


def _data_sections(link, timebase: TimeBase | None) -> list:
    """``(name, members, source, load)`` of each network section of a link that holds a passive piece from data and no active
    block (an active block's gain is not a passivity question)."""
    if not (hasattr(link, "network_spans") and hasattr(link, "blocks")):
        return []
    out = []
    for s in link.network_spans():
        members = [link.blocks[m] for m in s.names if "two_port" in getattr(link.blocks[m], "views", frozenset())]
        if not any(_holds_data(b) for b in members) or any(isinstance(b, SparamsOption) for b in members):
            continue
        out.append((s.section_name, members, s.source, s.load))
    return out


def _section_sigma(members, source, load, timebase) -> tuple[float, float]:
    """The largest singular value of a section's cascaded S on its grid, and where it is: both modes where the section cascades
    them (a piece with ``ports=4`` and every block with a common mode), else the differential part."""
    nyquist = None if timebase is None else 0.5 / timebase.dt_s
    ports = 4 if any(getattr(b, "ports", 2) == 4 for b in members) and all("four_port" in b.views for b in members) else 2
    r = network_section(members, source, load, f_max_hz=nyquist, ports=ports)
    if ports == 4:
        m = r.mixed
        s = np.concatenate([np.concatenate([m.s11, m.s12], -1), np.concatenate([m.s21, m.s22], -1)], -2)
    else:
        s = _s_matrix(r.s)
    return _largest_singular_value(s, r.f_hz)


def touchstone_checks(where, timebase: TimeBase | None = None, *, rules: ResponseRules | None = None) -> tuple[str, ...]:
    """What the S-parameter data of a link hold against what a run needs, as a run's warnings.

    For each file a piece reads (a :class:`TouchstoneNetwork`, alone, in a group or in a piece's ``sparams``; not the files a
    channel block reads inside itself), one sentence per finding, naming the piece and the file:

    - its span against the run's: data that end below the run's Nyquist frequency, half its sample rate, leave the rest of the
      section's H(f) to the rules' extension above them, the section's other pieces included (a section works on the overlap of its
      measured grids), and a step above 10 MHz holds the section's impulse response to 1 / step before it wraps around;
    - its lowest frequency: data that start above DC leave H(0) to the rules' extension below them;
    - its reference: the header's, when the block renormalized it to its own;
    - its port order: detected from its through paths when not given, or given and doubted by them;
    - its phase step: the through path turning by more than a quarter turn between points (the median over its points), or a
      phase that rises with frequency, for its delay (unwrapping needs under half a turn per point, so a step of at most
      1 / (2 x delay); the check keeps a factor of two of room); a delay past 1 / step reads as a shorter one, which no check of
      the data alone can see;
    - its passivity: the largest singular value of its S above 1 by more than 1e-3 (0.0087 dB).

    And for each section of a link that holds a passive piece from data: the cascade's passivity, the largest singular value of the
    section's cascaded S on its grid, under the same tolerance (interpolation can push passive files slightly over).

    Nothing is repaired, and causality is not checked.

    Parameters
    ----------
    where : Link, Network or sequence of Network
    timebase : TimeBase, optional
        The run's grid; default the first block's of ``where`` that has one. With none, the span is not checked against a run.
    rules : ResponseRules, optional
        The extension the sentences name; default :class:`~linkelf.core.signal.analog.network.ResponseRules`'s, which a design's
        profile keeps (its ``section_rules`` change only the truncation).

    Returns
    -------
    tuple of str
        Empty for a link with no S-parameter data, or data with nothing to say.

    Examples
    --------
    >>> import tempfile
    >>> from linkelf.io.touchstone import write_touchstone
    >>> f = np.linspace(10e6, 100e9, 10000)
    >>> s = np.zeros((f.size, 2, 2), complex)
    >>> s[:, 1, 0] = s[:, 0, 1] = 1.002                                          # a gain: not passive
    >>> p = write_touchstone(Path(tempfile.mkdtemp()) / "x.s2p", s, f, 100.0)
    >>> with warnings.catch_warnings():
    ...     warnings.simplefilter("ignore")
    ...     block = ConnectorNetwork("conn", sparams=p)
    >>> said = touchstone_checks(block, TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16))
    >>> [s.split(":")[1].split(",")[0].strip() for s in said]
    ['x.s2p holds 0.01 to 100 GHz', 'x.s2p starts at 10 MHz', 'x.s2p is not passive']
    """
    rules = ResponseRules() if rules is None else rules
    found = _touchstone_blocks(where)
    if timebase is None:
        timebase = next((b.timebase for b in _pieces(where) if isinstance(getattr(b, "timebase", None), TimeBase)), None)
    said = []
    for holder, b in found:
        label = holder if holder == b.name else f"{holder} ({b.name})"
        path = Path(b.path)
        file = path.name
        f = np.asarray(b.data.f_hz, dtype=float)
        if timebase is not None:
            nyquist = 0.5 / timebase.dt_s
            step = float(np.max(np.diff(f))) if f.size > 1 else np.inf
            if f[-1] < nyquist * (1 - 1e-9):
                said.append(f"{label}: {file} holds {f[0] / 1e9:.4g} to {f[-1] / 1e9:.4g} GHz, below the run's {nyquist / 1e9:.4g} GHz (half "
                            f"its sample rate): above {f[-1] / 1e9:.4g} GHz its section's H(f) is the rules' extension (magnitude "
                            f"{rules.hf_mag!r}, phase {(rules.hf_phase if f[0] != 0 else rules.hf_phase_with_dc)!r}), not data, its other "
                            "pieces' included, since a section works on the overlap of its measured grids")
            if step > 10e6 * (1 + 1e-9):
                said.append(f"{label}: {file} is in steps of up to {step / 1e6:.4g} MHz: its section's impulse response holds "
                            f"{1e9 / step:.4g} ns before it wraps around")
        if f[0] > 0:
            repair = (f", its phase's lowest {LF_REPAIR_POINTS} points rebuilt from the low-frequency group delay"
                      if rules.lf_gd_repair else "")
            said.append(f"{label}: {file} starts at {f[0] / 1e6:.4g} MHz, not at DC: its section takes H(0) by the rules' extension "
                        f"below it (magnitude {rules.dc_mag!r}, phase {rules.dc_phase!r}{repair})")
        t = read_touchstone(path)
        n = t.s.shape[-1]
        two = n == 2
        own = (2 if b.s2p_as == "differential" else 1) * b.z0_ohm if two else b.z0_ohm
        if t.z_ref_ohm != own:
            said.append(f"{label}: {file} is in {t.z_ref_ohm:g} ohm and was renormalized to {own:g} ohm"
                        + (f" (read {'differential' if b.s2p_as == 'differential' else 'single ended'})" if two else " single ended"))
        if not two:
            order = [int(p) for p in b.port_order_used]
            if b.port_order_origin == "detected":
                said.append(f"{label}: {file} was given no port order; its through paths gave {order} (in+, in-, out+, out-): check it")
            else:
                s = renormalize(t.s, t.z_ref_ohm, b.z0_ohm) if t.z_ref_ohm != b.z0_ohm else t.s
                s, fl, _ = limit_frequency_range(reorder_ports(s, np.asarray(order)), t.f_hz, b.f_max_hz)
                doubt = port_order_doubt(s, fl)
                if doubt is not None:
                    said.append(f"{label}: {file} is read in port_order {order} (in+, in-, out+, out-), but its through paths look like "
                                f"{[order[int(k)] for k in doubt]}; the order given is kept")
        said += _file_said(label, b)
    for name, members, source, load in _data_sections(where, timebase):
        sigma, f_at = _section_sigma(members, source, load, timebase)
        if sigma > 1.0 + _PASSIVITY_TOLERANCE:
            said.append(_passivity_said(f"section {name}", "the cascade of its pieces", sigma, f_at))
    return tuple(said)


def _model_said(block) -> str:
    """How a piece is modelled, for a run's provenance: parametric, or its data's parts with their files' names, grids,
    references and port orders."""
    if _is_piece(block) and block._data is None:
        return "parametric"
    data = block._data if _is_piece(block) else block
    parts = data.blocks if isinstance(data, NetworkGroup) else (data,)
    said = []
    for b in parts:
        if isinstance(b, TouchstoneNetwork):
            f = np.asarray(b.data.f_hz, dtype=float)
            read = read_touchstone(b.path)
            ref = read.z_ref_ohm
            order = "" if b.port_order_used is None or len(b.port_order_used) <= 2 else (f", port order {[int(x) for x in b.port_order_used]} "
                                                           f"{'as the file holds it' if b.port_order_origin == 'file' else b.port_order_origin}")
            two = np.asarray(read.s).shape[-1] == 2
            how = ("differential" if b.s2p_as == "differential" else "single ended") if two else "single ended"
            into = (2 if two and b.s2p_as == "differential" else 1) * b.z0_ohm
            said.append(f"{Path(b.path).name} ({f[0] / 1e9:.4g} to {f[-1] / 1e9:.4g} GHz, {f.size} points, in {ref:g} ohm read {how} "
                        f"in {into:g}{order}{', reversed' if b.flip else ''})")
        else:
            f = b.measured_f_hz
            said.append(f"{b.name}, {type(b).__name__} in memory" + ("" if f is None else f" ({f[0] / 1e9:.4g} to {f[-1] / 1e9:.4g} GHz, "
                                                                                          f"{np.size(f)} points)"))
    turned = ", the piece turned round (flip)" if getattr(block, "flip", False) and _is_piece(block) else ""
    return "S-parameters from data: " + " then ".join(said) + turned


def _piece_methods(link, timebase: TimeBase | None = None) -> tuple:
    """A run's provenance of a link's pieces, as ``methods`` pairs: each network piece of the link with the model
    it took (:func:`_model_said`), then each section that holds data with the modes it was cascaded in and the piece that set
    them. Empty for a link with no piece from data, so a parametric link's provenance is as it was."""
    blocks = _pieces(link)
    if not any(_holds_data(b) for b in blocks):
        return ()
    out = [(f"model of {b.name}", _model_said(b)) for b in blocks
           if (_is_piece(b) or isinstance(b, (TouchstoneNetwork, NetworkGroup, S2pNetwork, S4pNetwork))) and not b.bypass]
    for name, members, _, _ in _data_sections(link, timebase):
        asked = [b.name for b in members if getattr(b, "ports", 2) == 4]
        lacking = [b.name for b in members if "four_port" not in b.views]
        if asked and not lacking:
            out.append((f"modes of section {name}", f"both modes, with conversion: {', '.join(asked)} asked for them (ports=4)"))
        elif asked:
            out.append((f"modes of section {name}", f"differential part only: {', '.join(lacking)} {'has' if len(lacking) == 1 else 'have'} "
                                                     "no common mode"))
        else:
            out.append((f"modes of section {name}", "differential part only: no piece asked for both modes (ports=4)"))
    return tuple(out)


def _scaled(x, k) -> np.ndarray:
    """``k`` times a complex array, by parts: a complex product would give an infinite value a NaN."""
    return k * x.real + 1j * (k * x.imag)


@dataclass
class _Lumped(Network):
    """What a series part and a shunt part share: numbers, a table or S-parameters from data, per pair or per leg, and the common
    mode."""

    name: str
    r_ohm: float
    l_h: float
    c_f: float
    table: Response | None = None
    z0_ohm: float = 50.0
    per_leg: bool = False
    ports: int = field(default=2, kw_only=True)
    sparams: object = field(default=None, kw_only=True)
    views = frozenset({"two_port"})
    KNOBS = (Knob("r_ohm", "value", "ohm"), Knob("l_h", "value", "H"), Knob("c_f", "value", "F"))
    _data = None                            # the numbers or the table; else the data's block, built once
    _no_knob_why = _measured_refusal

    def __post_init__(self):
        _four_port_ready(self)
        if self.sparams is not None:
            given = [n for n, v, d in zip(("r_ohm", "l_h", "c_f"), (self.r_ohm, self.l_h, self.c_f), self._no_numbers) if v != d]
            given += ["table"] * (self.table is not None)
            if given:
                raise ValueError(f"{self.name}: give its parametric model or sparams=, not both: {', '.join(given)} given with sparams")
            # a file reads as the part's number does: one leg's with per_leg, the pair's differential mode without
            self._data = _piece_data(self.name, self.sparams, z0_ohm=self.z0_ohm, ports=self.ports, stacklevel=4,
                                     s2p_as="single_ended" if self.per_leg else "differential")
            return
        if self.table is None:
            self._check_numbers()
            return
        if (self.r_ohm, self.l_h, self.c_f) != self._no_numbers:
            raise ValueError(f"{self.name}: give r_ohm, l_h and c_f, or a table, not both")
        if self.table.kind != "frequency" or self.table.unit != self._table_unit:
            raise ValueError(f'{self.name}: a table is a Response of kind "frequency" and unit "{self._table_unit}", not '
                             f'{self.table.kind!r} in {self.table.unit!r}')
        f_hz = np.asarray(self.table.f_hz, dtype=float)
        if f_hz.size < 2 or np.any(np.diff(f_hz) <= 0):
            raise ValueError(f"{self.name}: a table needs two or more increasing frequencies")

    @property
    def measured_f_hz(self) -> np.ndarray | None:
        """None for R, L and C, which take any grid; a table's grid, or the data's, past which there is no value."""
        if self.bypass:
            return None
        if self._data is not None:
            return self._data.measured_f_hz
        return None if self.table is None else np.asarray(self.table.f_hz, dtype=float)

    def knobs(self):
        """R, L and C and ``bypass``; a table or data holds no number to set, so only ``bypass``."""
        return {n: k for n, k in super().knobs().items() if (self.table is None and self._data is None) or n == "bypass"}

    def _tabled(self, f_hz) -> np.ndarray:
        values = np.asarray(self.table.values, dtype=complex)
        return values if np.array_equal(f_hz, self.table.f_hz) else interp_measured(values, self.table.f_hz, f_hz)


@dataclass
class SeriesImpedance(_Lumped):
    """A passive part in series with the pair, with any Z(f).

    Parameters
    ----------
    name : str
    r_ohm, l_h : float, default 0
        Resistance and inductance in series; 0 leaves them out. See ``per_leg``.
    c_f : float, default inf
        Capacitance in series; ``inf`` leaves it out, as a short.
    table : Response, optional
        Instead of the numbers: Z(f), a :class:`~linkelf.core.types.Response` of kind ``"frequency"``, unit ``"ohm"``. The
        block then has no knobs but ``bypass``, and ``measured_f_hz`` is the table's grid.
    z0_ohm : float, default 50
        Single-ended reference; with ``sparams``, the reference every file is renormalized to.
    per_leg : bool, default False
        False: Z is what the differential mode sees, half of it on each leg. True: Z is one part on each leg, so the
        differential mode sees 2 Z.
    ports : {2, 4}, default 2
        4: adds the four-port view.
    sparams : path, TouchstoneFile, mapping, network block, or list of them, optional, keyword only
        Instead of the numbers and the table: the part's S-parameters from data (a bond wire's, say), a list cascaded in signal
        order, as :class:`PackageNetwork` takes them. Read as given: the part has no ``flip``, so an entry's own
        ``reverse`` turns a file. The block then has no knobs but ``bypass``. Its numbers have defaults (a through), so the part
        refuses only numbers or a table given with ``sparams``. A ``.s2p`` file reads as the number does: with
        ``per_leg=True`` one leg's data in ``z0_ohm`` (``s2p_as="single_ended"``), else the pair's differential mode in 2 ``z0_ohm``;
        an entry's own ``s2p_as`` overrides it. The section's other pieces read the same way, so a bond on a single-ended signal (a
        photodiode's, a laser's) is ``per_leg=True`` whether it is a number or a file.

    Raises
    ------
    ValueError
        Numbers out of range, a table and numbers together, or ``sparams`` with numbers or a table, and what
        :class:`PackageNetwork` refuses of ``sparams``.
    FileNotFoundError
        A file of ``sparams`` that does not exist.

    Warns
    -----
    LinkElfWarning
        As :class:`PackageNetwork`, of a file of ``sparams``.

    Notes
    -----
    In the two-port view, with Z the differential impedance and the reference Z_d = 2 ``z0_ohm``,
    S11 = S22 = Z / (Z + 2 Z_d) and S12 = S21 = 2 Z_d / (Z + 2 Z_d) (:func:`~linkelf.core.signal.analog.sparams.series_impedance_s2p`).
    The part is symmetric, so it has no ``flip``.

    The four-port view has no conversion, since the two legs are equal, and its common mode is the same S-parameters:
    the two legs in parallel, Z / 4 in a reference of ``z0_ohm`` / 2. See the module notes.

    Not modelled: a difference between the legs and the conversion it causes, a common-mode choke, the noise of R, and
    anything of the part's layout. A capacitor's corner is far below a section's grid: see :func:`ac_cap`.

    Examples
    --------
    >>> s = SeriesImpedance("r", r_ohm=200.0).two_port(np.array([1e9]))
    >>> float(s.s11[0].real), float(s.s21[0].real)
    (0.5, 0.5)
    >>> SeriesImpedance("r", r_ohm=200.0).with_settings(r_ohm=0.0).two_port(np.array([1e9])).s21.tolist()
    [(1+0j)]
    """

    name: str
    r_ohm: float = 0.0
    l_h: float = 0.0
    c_f: float = np.inf
    _no_numbers = (0.0, 0.0, np.inf)
    _table_unit = "ohm"

    def _check_numbers(self):
        if not (0 <= self.r_ohm < np.inf and 0 <= self.l_h < np.inf and self.c_f > 0):
            raise ValueError(f"{self.name}: r_ohm and l_h must be finite and not negative, c_f above 0 (inf for none)")

    def impedance(self, f_hz) -> np.ndarray:
        """Z(f), what the differential mode sees, in ohm."""
        f_hz = np.asarray(f_hz, dtype=float)
        z = series_rlc_impedance(f_hz, self.r_ohm, self.l_h, self.c_f) if self.table is None else self._tabled(f_hz)
        return _scaled(z, 2.0) if self.per_leg else z

    def _two_port(self, f_hz) -> S2p:
        if self._data is not None:
            return self._data.two_port(f_hz)
        return series_impedance_s2p(self.impedance(f_hz), 2 * self.z0_ohm)

    def _four_port(self, f_hz) -> MixedS4p:
        if self._data is not None:
            return self._data.four_port(f_hz)
        s = self._two_port(f_hz)
        return decoupled_mixed(s, s)


@dataclass
class ShuntAdmittance(_Lumped):
    """A passive part across the pair or from each leg to ground, with any Y(f).

    Parameters
    ----------
    name : str
    r_ohm, l_h : float, default inf
        Resistance and inductance in parallel, above 0; ``inf`` leaves them out, as an open. See ``per_leg``.
    c_f : float, default 0
        Capacitance in parallel; 0 leaves it out.
    table : Response, optional
        Instead of the numbers: Y(f), a :class:`~linkelf.core.types.Response` of kind ``"frequency"``, unit ``"S"``. The
        block then has no knobs but ``bypass``, and ``measured_f_hz`` is the table's grid.
    z0_ohm : float, default 50
        Single-ended reference; with ``sparams``, the reference every file is renormalized to.
    per_leg : bool, default False
        False: Y is one part between the two legs, which is what the differential mode sees. True: Y is one part from
        each leg to ground, so the differential mode sees Y / 2.
    ports : {2, 4}, default 2
        4: adds the four-port view.
    sparams : path, TouchstoneFile, mapping, network block, or list of them, optional, keyword only
        Instead of the numbers and the table: the part's S-parameters from data, as :class:`SeriesImpedance` takes them, a
        ``.s2p`` read as the number is (``per_leg=True``: one leg's, from the leg to ground).

    Raises
    ------
    ValueError
        As :class:`SeriesImpedance`.
    FileNotFoundError
        A file of ``sparams`` that does not exist.

    Warns
    -----
    LinkElfWarning
        As :class:`PackageNetwork`, of a file of ``sparams``.

    Notes
    -----
    In the two-port view, with Y the differential admittance and the reference Z_d = 2 ``z0_ohm``,
    S11 = S22 = -Y Z_d / (Y Z_d + 2) and S12 = S21 = 2 / (Y Z_d + 2) (:func:`~linkelf.core.signal.analog.sparams.shunt_admittance_s2p`).
    The part is symmetric, so it has no ``flip``.

    The two values of ``per_leg`` differ in the common mode, which is why the block has to say. The four-port view has no
    conversion, since the two legs are equal. With ``per_leg=True`` both parts to ground are in parallel for the common
    mode, 4 Y of what the differential mode sees in a reference of ``z0_ohm`` / 2, which gives the same S-parameters.
    With ``per_leg=False`` the part sits between the legs, which move together in the common mode, so it is a through.

    Not modelled: a difference between the legs and the conversion it causes, the noise of R, and anything of the part's
    layout.

    Examples
    --------
    >>> s = ShuntAdmittance("r", r_ohm=100.0).two_port(np.array([1e9]))
    >>> float(s.s11[0].real), float(s.s21[0].real)
    (-0.3333333333333333, 0.6666666666666666)
    >>> m = ShuntAdmittance("pad", c_f=1e-13, per_leg=True, ports=4).four_port(np.array([10e9]))
    >>> bool(np.allclose(m.scc.s21, m.sdd.s21))
    True
    """

    name: str
    r_ohm: float = np.inf
    l_h: float = np.inf
    c_f: float = 0.0
    _no_numbers = (np.inf, np.inf, 0.0)
    _table_unit = "S"

    def _check_numbers(self):
        if not (self.r_ohm > 0 and self.l_h > 0 and 0 <= self.c_f < np.inf):
            raise ValueError(f"{self.name}: r_ohm and l_h must be above 0 (inf for none), c_f finite and not negative")

    def admittance(self, f_hz) -> np.ndarray:
        """Y(f), what the differential mode sees, in siemens."""
        f_hz = np.asarray(f_hz, dtype=float)
        y = parallel_rlc_admittance(f_hz, self.r_ohm, self.l_h, self.c_f) if self.table is None else self._tabled(f_hz)
        return _scaled(y, 0.5) if self.per_leg else y

    def _two_port(self, f_hz) -> S2p:
        if self._data is not None:
            return self._data.two_port(f_hz)
        return shunt_admittance_s2p(self.admittance(f_hz), 2 * self.z0_ohm)

    def _four_port(self, f_hz) -> MixedS4p:
        if self._data is not None:
            return self._data.four_port(f_hz)
        s = self._two_port(f_hz)
        return decoupled_mixed(s, s if self.per_leg else through_s2p(s.s21.size))


def series_r(name, r_ohm, z0_ohm=50.0, *, per_leg=False, ports=2) -> SeriesImpedance:
    """A resistor in series. See :class:`SeriesImpedance` for the arguments.

    Examples
    --------
    >>> series_r("r", 10.0).r_ohm
    10.0
    """
    return SeriesImpedance(name, r_ohm=r_ohm, z0_ohm=z0_ohm, per_leg=per_leg, ports=ports)


def series_l(name, l_h, z0_ohm=50.0, *, per_leg=False, ports=2) -> SeriesImpedance:
    """An inductor in series. See :class:`SeriesImpedance` for the arguments.

    Examples
    --------
    >>> series_l("l", 1e-9).impedance([1e9]).imag.round(6).tolist()
    [6.283185]
    """
    return SeriesImpedance(name, l_h=l_h, z0_ohm=z0_ohm, per_leg=per_leg, ports=ports)


def series_c(name, c_f, z0_ohm=50.0, *, per_leg=False, ports=2) -> SeriesImpedance:
    """A capacitor in series. See :class:`SeriesImpedance` for the arguments, and :func:`ac_cap` for one with its parasitics.

    Examples
    --------
    >>> series_c("c", 1e-9).two_port([0.0]).s21.tolist()
    [0j]
    """
    return SeriesImpedance(name, c_f=c_f, z0_ohm=z0_ohm, per_leg=per_leg, ports=ports)


def shunt_r(name, r_ohm, z0_ohm=50.0, *, per_leg=False, ports=2) -> ShuntAdmittance:
    """A resistor in shunt. See :class:`ShuntAdmittance` for the arguments.

    Examples
    --------
    >>> shunt_r("r", 100.0).admittance([0.0]).real.tolist()
    [0.01]
    """
    return ShuntAdmittance(name, r_ohm=r_ohm, z0_ohm=z0_ohm, per_leg=per_leg, ports=ports)


def shunt_l(name, l_h, z0_ohm=50.0, *, per_leg=False, ports=2) -> ShuntAdmittance:
    """An inductor in shunt. See :class:`ShuntAdmittance` for the arguments.

    Examples
    --------
    >>> shunt_l("l", 1e-9).two_port([0.0]).s21.tolist()
    [0j]
    """
    return ShuntAdmittance(name, l_h=l_h, z0_ohm=z0_ohm, per_leg=per_leg, ports=ports)


def shunt_c(name, c_f, z0_ohm=50.0, *, per_leg=False, ports=2) -> ShuntAdmittance:
    """A capacitor in shunt. See :class:`ShuntAdmittance` for the arguments.

    Examples
    --------
    >>> shunt_c("c", 1e-12).admittance([1e9]).imag.round(9).tolist()
    [0.006283185]
    """
    return ShuntAdmittance(name, c_f=c_f, z0_ohm=z0_ohm, per_leg=per_leg, ports=ports)


@dataclass
class ConnectorNetwork(Network):
    """A connector: a series inductance then a shunt capacitance across the pair, or its S-parameters from data (``sparams=``).

    Parameters
    ----------
    name : str
    l_h : float, optional
        The series inductance, what the differential mode sees (:class:`SeriesImpedance`). Required for the parametric model.
    c_f : float, optional
        The shunt capacitance across the pair, after the inductance (:class:`ShuntAdmittance`). Required for the parametric model.
    z0_ohm : float, default 50
        Single-ended reference; with ``sparams``, the reference every file is renormalized to.
    flip : bool, default False
        False: port 1 is the host's side, the inductance first. True: the connector turned round, the capacitance first, as the
        receive side in signal order; with ``sparams``, its parts in reverse order, each turned.
    noise : tuple, default ()
        The block's noise sources, of which a network section realizes none: leave it empty.
    ports : {2, 4}, default 2
        4: adds the four-port view: the two parts' common modes (the inductance's the same S-parameters, the capacitance
        across the pair a through), with no conversion; with ``sparams``, both modes of every part.
    sparams : path, TouchstoneFile, mapping, network block, or list of them, optional, keyword only
        In place of the parametric model: the connector's S-parameters from data, a list cascaded in signal order from the
        host's side, as :class:`PackageNetwork` takes them. The block then has no knobs but ``bypass``.

    Attributes
    ----------
    measured_f_hz : numpy.ndarray or None
        None for the parametric model; with ``sparams``, the data's grid.

    Raises
    ------
    ValueError
        Neither the parametric model nor ``sparams``, or both; a negative or infinite ``l_h`` or ``c_f``; and what
        :class:`PackageNetwork` refuses of ``sparams``.
    FileNotFoundError
        A file of ``sparams`` that does not exist.

    Warns
    -----
    LinkElfWarning
        As :class:`PackageNetwork`.

    Notes
    -----
    The parametric model is two lumped parts in one block: a connector file replaces both, and a run names one piece either way.
    In a network section the parametric model is folded as its two parts in the section's order (the capacitance first when
    turned), so a section with it is bit for bit the section with :func:`series_l` and :func:`shunt_c` in a row, as designs built
    their connectors before; the block's own ``two_port`` cascades the two parts as one and is the same to rounding (the star
    product is associative as mathematics, not bit for bit). A connector from data is one block in the fold, its files a group.
    Not modelled: the connector's length, its crosstalk and any difference between the legs.

    Examples
    --------
    >>> f = np.array([1e9, 20e9])
    >>> c = ConnectorNetwork("conn", 0.1e-9, 0.1e-12)
    >>> two = cascade_network([series_l("l", 0.1e-9).two_port(f), shunt_c("c", 0.1e-12).two_port(f)], f.size)
    >>> bool(np.array_equal(c.two_port(f).s21, two.s21)), sorted(c.knobs())
    (True, ['bypass', 'c_f', 'l_h'])
    >>> bool(np.array_equal(ConnectorNetwork("conn", 0.1e-9, 0.1e-12, flip=True).two_port(f).s11, two.s22))
    True

    In a section, the same to the bit as the two parts in a row:

    >>> ends = (TxPort("o", r_ohm=50.0), RxPort("i", r_ohm=50.0))
    >>> line = BoardNetwork("b", 50.0, 100.0, [0.0, 3.8e-4, 9.6e-5], 0.006)
    >>> one = network_section([line, c], *ends, f).h
    >>> bool(np.array_equal(one, network_section([line, series_l("l", 0.1e-9), shunt_c("c", 0.1e-12)], *ends, f).h))
    True
    """

    name: str
    l_h: float | None = None
    c_f: float | None = None
    z0_ohm: float = 50.0
    flip: bool = False
    noise: tuple = ()
    views = frozenset({"two_port"})
    noise_dependent = False
    KNOBS = (Knob("l_h", "value", "H"), Knob("c_f", "value", "F"))
    ports: int = field(default=2, kw_only=True)
    sparams: object = field(default=None, kw_only=True)
    _data = None                            # the parametric model; else its data's block, built once
    measured_f_hz = property(_data_grid, doc="None for the parametric model, which takes any grid; with ``sparams``, the data's grid "
                                             "(several parts: their overlap), past which there is no value. None when bypassed.")
    _no_knob_why = _measured_refusal

    def __post_init__(self):
        self._refuse_noise()
        _four_port_ready(self)
        _take_model(self, ("l_h", "c_f"), {})
        if self._data is None and not (0 <= self.l_h < np.inf and 0 <= self.c_f < np.inf):
            raise ValueError(f"{self.name}: l_h and c_f must be finite and not negative")

    def _parts(self) -> tuple:
        return (SeriesImpedance(f"{self.name}.l", l_h=self.l_h, z0_ohm=self.z0_ohm, ports=self.ports),
                ShuntAdmittance(f"{self.name}.c", c_f=self.c_f, z0_ohm=self.z0_ohm, ports=self.ports))

    def _two_port(self, f_hz) -> S2p:
        if self._data is not None:
            return _data_two_port(self, f_hz)
        f_hz = np.asarray(f_hz, dtype=float)
        return _oriented(cascade_network([b.two_port(f_hz) for b in self._parts()], f_hz.size), self.flip)

    def _four_port(self, f_hz) -> MixedS4p:
        if self.ports != 4:
            raise _no_four_port(self)
        if self._data is not None:
            return _data_four_port(self, f_hz)
        f_hz = np.asarray(f_hz, dtype=float)
        m = cascade_mixed_network([b.four_port(f_hz) for b in self._parts()], f_hz.size)
        return reverse_mixed(m) if self.flip else m


@dataclass
class EsdNetwork(Network):
    """A pad's ESD network: the clamp a pad needs against electrostatic discharge, and the network that hides its
    capacitance, built from the pad's specification over a topology contract (:class:`~linkelf.core.signal.analog.esd_contract.EsdCircuit`).

    The block's system level is the pad's specification, not element values: the clamp's capacitance its protection needs, the pad's
    own, the core's own, the termination the network is designed against, and the response target. The topology's circuit follows
    from them in closed form, or the block refuses with the reason; its element values are derived figures
    (:meth:`figures`). One leg's: each pad of a pair carries its own network to ground, so the differential mode sees each leg's
    two-port in 2 ``z0_ohm`` (as :class:`ShuntAdmittance` with ``per_leg=True``).

    Parameters
    ----------
    name : str
    c_esd_f : float
        The clamp's capacitance, F, 0 or more.
    termination_ohm : float
        The resistance the network is designed against, ohm: a source-series-terminated driver's output resistance, a TIA's input
        resistance.
    c_pad_f : float, default 0
        The pad's own capacitance, at the pad's side, F.
    c_core_f : float, default 0
        The core's own capacitance at its terminal, F. The core holds it (a TIA's ``c_in_f``), not this block; the bridged T-coil's
        closed form counts it at its centre tap.
    topology : str or EsdCircuit subclass, default "tcoil"
        ``"lumped"`` (:class:`~linkelf.core.signal.analog.esd_circuit.LumpedEsd`: the clamp and the pad as one capacitance),
        ``"peaking"`` (:class:`~linkelf.core.signal.analog.esd_circuit.SeriesPeakingEsd`), ``"tcoil"``
        (:class:`~linkelf.core.signal.analog.esd_circuit.BridgedTCoilEsd`), ``"distributed"``
        (:class:`~linkelf.core.signal.analog.esd_circuit.DistributedEsd`), or a class that meets the contract.
    damping : float, default sqrt(3) / 2
        The response target's damping (:class:`~linkelf.core.signal.analog.esd_contract.EsdResponse`).
    sections : int, default 4
        A distributed network's sections.
    band_hz : float, optional
        The band of its return-loss figure.
    device : mapping, optional
        The topology's device values: a coil-bearing topology's ``coil_q`` and ``coil_q_f_hz`` (the coils' Q at a frequency).
    core_port : {2, 1}, default 2
        Which of the block's ports is the core's terminal: 2 for a receiver's input (the signal from the pad to the core), 1 for a
        transmitter's output (the signal from the core to the pad).
    z0_ohm : float, default 50
        Single-ended reference.
    noise : tuple, default ()
        A network section realizes none: leave it empty.
    ports : {2, 4}, default 2
        4: adds the four-port view, the common mode the two legs in parallel (the same S-parameters in ``z0_ohm`` / 2), no conversion.

    Attributes
    ----------
    circuit : EsdCircuit
        The topology's circuit, derived from the specification.
    measured_f_hz : None
        It takes any grid.

    Raises
    ------
    ValueError
        A ``topology`` name that is not one of the four, a ``core_port`` other than 1 or 2, a noise source.
    UnrealizableResponse
        What the topology refuses (a ValueError): a damping at or below 1/2 for a T-coil, nothing to compensate, a termination that
        is not above 0, a coil Q without its frequency.

    Notes
    -----
    The lumped topology's two-port is computed as :func:`shunt_c` with ``per_leg=True`` computes it, so a link with it is a link with
    that part, to the bit. The block has no knobs but ``bypass``: its circuit is derived, and a setting of it is a new specification.
    The topology's notes: :mod:`linkelf.core.signal.analog.esd_circuit`. Not modelled: the clamp's conduction (the network is
    small-signal) and anything of the layout beyond the coils' Q.

    Examples
    --------
    A driver's 50 ohm and its 40 fF clamp: the T-coil hides the clamp, so the pad looks back into 50 ohm at every frequency.

    >>> e = EsdNetwork("esd", 40e-15, 50.0, core_port=1)
    >>> f = np.array([1e9, 30e9, 60e9])
    >>> bool(np.allclose(e.circuit.input_impedance(f), 50.0, rtol=1e-12))
    True
    >>> fig = e.figures()
    >>> round(fig["l1_h"].value * 1e12, 4), fig["l1_h"].origin, round(fig["bandwidth_extension"].value, 3)
    (33.3333, 'derived', 2.723)

    The lumped clamp is a shunt capacitance per leg, to the bit:

    >>> a = EsdNetwork("esd", 40e-15, 50.0, c_pad_f=10e-15, topology="lumped").two_port(f)
    >>> bool(np.array_equal(a.s21, shunt_c("c", 40e-15 + 10e-15, per_leg=True).two_port(f).s21))
    True
    """

    name: str
    c_esd_f: float
    termination_ohm: float
    c_pad_f: float = 0.0
    c_core_f: float = 0.0
    topology: object = "tcoil"
    damping: float = UNIFORM_GROUP_DELAY
    sections: int = 4
    band_hz: float | None = None
    device: Mapping | None = None
    core_port: int = 2
    z0_ohm: float = 50.0
    noise: tuple = ()
    views = frozenset({"two_port"})
    noise_dependent = False
    KNOBS = ()
    ports: int = field(default=2, kw_only=True)
    measured_f_hz = None

    def __post_init__(self):
        _four_port_ready(self)
        if self.core_port not in (1, 2):
            raise ValueError(f"{self.name}: core_port is 2 (a receiver's input, after the pad) or 1 (a transmitter's output, before "
                             f"it), not {self.core_port!r}")
        self._refuse_noise()
        cls = self.topology
        if isinstance(cls, str):
            if cls not in ESD_TOPOLOGIES:
                raise ValueError(f"{self.name}: topology is one of {list(ESD_TOPOLOGIES)} or an EsdCircuit class, not {cls!r}")
            cls = ESD_TOPOLOGIES[cls]
        self.circuit = cls.from_response(EsdResponse(float(self.damping), self.sections, self.band_hz),
                                         EsdLoading(float(self.c_esd_f), float(self.termination_ohm), float(self.c_pad_f),
                                                    float(self.c_core_f)),
                                         **dict(self.device or {}))

    @property
    def shunt_capacitance_f(self) -> float:
        """Every capacitance the network puts from the leg to ground, F (the clamp's and the pad's): a lumped count of the node."""
        return float(self.circuit.shunt_capacitance_f)

    @property
    def lumped_capacitance_f(self) -> float | None:
        """Its capacitance where the network is one capacitance to ground (the lumped clamp); None otherwise."""
        return self.circuit.lumped_capacitance_f

    def abcd(self, f_hz) -> tuple:
        """One leg's ``(A, B, C, D)`` on ``f_hz``, port 1 the pad's side (the circuit's)."""
        return self.circuit.abcd(np.asarray(f_hz, dtype=float))

    def y_matrix(self, f_hz) -> np.ndarray:
        """One leg's admittance matrix on ``f_hz``, port 1 the pad's side (the circuit's)."""
        return self.circuit.y_matrix(np.asarray(f_hz, dtype=float))

    def _two_port(self, f_hz) -> S2p:
        s = self.circuit.two_port(np.asarray(f_hz, dtype=float), self.z0_ohm)
        return _oriented(s, self.core_port == 1)

    def _four_port(self, f_hz) -> MixedS4p:
        if self.ports != 4:
            raise _no_four_port(self)
        s = self._two_port(f_hz)
        return decoupled_mixed(s, s)

    def figures(self):
        """Its element values (each derived from the specification, or given as a device value) and its response's figures (the
        bandwidth extension of its closed form, its shunt capacitance, the return loss over ``band_hz``), with the specification
        beside them as the system level's stated figures.

        Returns
        -------
        EsdFigures
        """
        c = self.circuit
        derived = set(c.derived())
        figs = [Figure(n, v, u, "derived" if n in derived else "given") for n, v, u in c.values()]
        figs += [Figure(n, v, u, "derived") for n, v, u in c.response_figures()]
        spec = (("c_esd_f", float(self.c_esd_f), "F"), ("c_pad_f", float(self.c_pad_f), "F"), ("c_core_f", float(self.c_core_f), "F"),
                ("termination_ohm", float(self.termination_ohm), "ohm"), ("damping", float(self.damping), ""),
                ("sections", float(self.sections), ""))
        return EsdFigures(tuple(figs), tuple(Figure(n, v, u, "stated", "specification") for n, v, u in spec))


def ac_cap(name, c_f, esr_ohm=0.0, esl_h=0.0, z0_ohm=50.0, *, ports=2) -> SeriesImpedance:
    """An AC-coupling capacitor on each leg of the pair: a series C with its ESR and ESL.

    Parameters
    ----------
    name : str
    c_f : float
        Capacitance of one capacitor. A pair has two, so the differential mode sees C / 2.
    esr_ohm, esl_h : float, default 0
        Series resistance and inductance of one capacitor. The differential mode sees 2 ESR and 2 ESL.
    z0_ohm : float, default 50
        Single-ended reference.
    ports : {2, 4}, default 2
        4: adds the four-port view, with the same S-parameters in the common mode.

    Returns
    -------
    SeriesImpedance
        With ``per_leg=True``, so its knobs ``c_f``, ``r_ohm`` and ``l_h`` read as a data sheet does.

    Notes
    -----
    This is the part of AC coupling that S-parameters hold: ESR, ESL and the capacitor near the signal band. S21 is 0 at
    DC and tends to a through above the corner, until 2 ESL takes over. The self-resonance is at 1 / (2 pi sqrt(ESL C)).

    The corner of a pair of 100 nF capacitors in a matched 100 ohm path is 1 / (2 pi Z_d C), 16 kHz, a time constant of
    about 530,000 UI at 53.125 GBd, far below a section's 10 MHz step. A section keeps the S-parameters, and its FIR leaves
    the corner out (:class:`NetworkSection`). So a run here has no baseline wander: that needs the slow path, a recursive
    filter that is not built. For scrambled data the wander is small. For a pattern that is not DC balanced, this block
    does not show what the capacitor does.

    Examples
    --------
    >>> c = ac_cap("cap", 100e-9, esr_ohm=0.02, esl_h=300e-12)
    >>> c.two_port([0.0]).s21.tolist()
    [0j]
    >>> round(float(abs(c.two_port([26.56e9]).s21[0])), 3)
    0.894
    >>> c.with_settings(c_f=220e-9).c_f
    2.2e-07
    """
    return SeriesImpedance(name, esr_ohm, esl_h, c_f, z0_ohm=z0_ohm, per_leg=True, ports=ports)


def _read_end(name, path, z0_ohm, f_max_hz, port_order, s1p_as=None):
    """(f_hz, Gamma, Gamma in both modes or None, order used) of a termination's file, in the references of the
    section: Gamma in 2 ``z0_ohm``, and the common mode in ``z0_ohm`` / 2. A ``.s1p`` reads as ``s1p_as`` says, else by its
    reference: the pair's port in 2 ``z0_ohm``, renormalized there; one leg in any other, renormalized to ``z0_ohm``,
    one leg's Gamma in ``z0_ohm`` being the pair's in 2 ``z0_ohm`` for two equal legs. A reference not the reading's warns."""
    if Path(path).suffix.lower() == ".s1p":                            # one port: the pair's, or one of two equal legs
        if port_order_given(port_order):
            raise ValueError(f"{name}: a .s1p file is one port, so it takes no port_order")
        t = read_touchstone(path)
        s, f_hz, _ = limit_frequency_range(t.s[:, 0, 0], t.f_hz, f_max_hz)
        reading = _s1p_reading(t.z_ref_ohm, z0_ohm, s1p_as)
        z_ref = 2 * z0_ohm if reading == "differential" else z0_ohm
        if not np.isclose(t.z_ref_ohm, z_ref):
            _warn_outside(_reference_said(name, Path(path).name, t.z_ref_ohm, z0_ohm, reading, "s1p_as"), LinkElfWarning,
                          stacklevel=3, skip_file_prefixes=_SKIP_FRAMES)     # at the line that built the port
        return f_hz, one_port_renormalized(s, t.z_ref_ohm, z_ref), None, (0,)
    t = read_touchstone(path, z0_ohm)                                  # a pair: its differential reflection
    n = t.s.shape[-1]
    if not port_order_given(port_order):
        if n != 2:
            raise ValueError(f"{name}: a termination reads a .s1p (one port, the pair's or one leg's), a .s2p (one pair), or a "
                             f"larger file with a port_order: {Path(path).name} has {n} ports, so say which two of "
                             "them are the pair that faces the network, as (+, -) or {'in+': i, 'in-': j}")
        order = np.array([0, 1])
    else:
        pins = ("out+", "out-") if isinstance(port_order, Mapping) and "out+" in port_order else ("in+", "in-")
        order = resolve_port_order(port_order, n, pins, where=Path(path).name)
    s, f_hz, _ = limit_frequency_range(reorder_ports(t.s, order), t.f_hz, f_max_hz)
    m = mixed_mode(s)
    return (f_hz, m.sdd[:, 0, 0], mode_matrix(*(x[:, 0, 0] for x in (m.sdd, m.sdc, m.scd, m.scc))),
            tuple(order.tolist()))


class _OldName(str):
    """What the old name of a field reads after the block is built: the value its new name holds. ``dataclasses.replace`` hands it
    back, and it then counts as not given."""


def _file_given(name: str, sparams, path) -> tuple:
    """``(sparams, path)`` of a port whose network file may come under its old name ``path`` (rule 6): the file under
    ``sparams``, and ``path`` reading the same."""
    if path is not None and not isinstance(path, _OldName):
        if sparams is not None and str(sparams) != str(path):
            raise ValueError(f"{name}: a port reads one file: give it as sparams ({sparams}); path is its old name, and it says {path}")
        sparams = path if sparams is None else sparams
    return sparams, None if sparams is None else _OldName(sparams)


@dataclass
class _Port(Network):
    """What a Tx output and a receiver input share: a termination from R and C, or from a file."""

    name: str
    r_ohm: float | None = None
    c_f: float = 0.0
    path: str | Path | None = None
    z0_ohm: float = 50.0
    f_max_hz: float = np.inf
    noise: tuple = ()
    views = frozenset({"one_port"})
    noise_dependent = False
    port_names = ("end",)
    measured: tuple | None = field(init=False, default=None, repr=False)
    port_order: object = field(default=None, kw_only=True)
    port_order_used: tuple | None = field(init=False, default=None)
    r_cm_ohm: float | None = field(default=None, kw_only=True)
    c_cm_f: float | None = field(default=None, kw_only=True)
    z_ohm: object = field(default=None, kw_only=True)
    s1p_as: str | None = field(default=None, kw_only=True)
    sparams: str | Path | None = field(default=None, kw_only=True)
    _modes: np.ndarray | None = field(init=False, default=None, repr=False)

    def __post_init__(self):
        self._refuse_noise()
        self.sparams, self.path = _file_given(self.name, self.sparams, self.path)
        given = [self.r_ohm is not None, self.sparams is not None, self.z_ohm is not None]
        if sum(given) != 1:
            raise ValueError(f"{self.name}: give r_ohm (and c_f), a file in sparams, or an impedance z_ohm, one of them")
        if self.s1p_as is not None:
            if self.s1p_as not in ("single_ended", "differential"):
                raise ValueError(f'{self.name}: s1p_as must be "single_ended" or "differential", or None for the reading the '
                                 f".s1p's reference gives, not {self.s1p_as!r}")
            if self.sparams is None:
                raise ValueError(f"{self.name}: s1p_as says how a .s1p file reads, and there is no file: r_ohm, c_f and z_ohm are "
                                 "per leg")
            if Path(self.sparams).suffix.lower() != ".s1p":
                raise ValueError(f"{self.name}: s1p_as says how a .s1p file reads; {Path(self.sparams).name} is not one (a .s2p or "
                                 "larger file holds the pair's pins)")
        common_mode_declared = self.r_cm_ohm is not None or self.c_cm_f is not None
        if self.z_ohm is not None:
            if not (callable(self.z_ohm) or callable(getattr(self.z_ohm, "input_impedance", None))):
                raise ValueError(f"{self.name}: z_ohm is a function of frequency, f_hz -> the impedance per leg in ohm, or a circuit "
                                 "with its input_impedance(f_hz)")
            if self.c_f or common_mode_declared or port_order_given(self.port_order):
                raise ValueError(f"{self.name}: an impedance z_ohm holds the whole termination: give no c_f, common mode or port_order "
                                 "with it")
            return
        if self.sparams is not None:
            if self.c_f:
                raise ValueError(f"{self.name}: a file already holds the capacitance; c_f goes with r_ohm")
            if common_mode_declared:
                raise ValueError(f"{self.name}: r_cm_ohm and c_cm_f go with r_ohm: a file holds its own common mode")
            f_hz, gamma, self._modes, self.port_order_used = _read_end(self.name, self.sparams, self.z0_ohm, self.f_max_hz,
                                                                       self.port_order, self.s1p_as)
            self.measured = f_hz, gamma
        elif port_order_given(self.port_order):
            raise ValueError(f"{self.name}: port_order says which ports of a file are the pair; there is no file")
        elif not 0 <= self.r_ohm < np.inf or self.c_f < 0:
            raise ValueError(f"{self.name}: r_ohm must be finite and not negative, c_f not negative")
        elif common_mode_declared and not (self._r_common > 0 and self._c_common >= 0):
            raise ValueError(f"{self.name}: the common mode needs a resistance above 0 (inf for none) and a capacitance "
                             "not negative")

    def no_through(self) -> str:
        return "a termination has no through: take it out of the link, and the section's end is matched"

    def stages(self) -> tuple:
        return (Filter("termination", form=self),)

    @property
    def _r_common(self) -> float:
        return self.r_ohm / 2 if self.r_cm_ohm is None else self.r_cm_ohm

    @property
    def _c_common(self) -> float:
        return 2 * self.c_f if self.c_cm_f is None else self.c_cm_f

    def _z(self, f_hz) -> np.ndarray:
        """``z_ohm`` on ``f_hz``: the function's value, or the circuit's ``input_impedance``."""
        z = getattr(self.z_ohm, "input_impedance", None) or self.z_ohm
        return np.asarray(z(f_hz), dtype=complex)

    @property
    def has_modes(self) -> bool:
        """Whether this end can say what it does in both modes: all can but a ``.s1p`` file and an impedance ``z_ohm`` (one leg's,
        differential only)."""
        if self.z_ohm is not None:
            return False
        return self.sparams is None or self._modes is not None

    def four_port_problem(self, section: str) -> str:
        """Why this end cannot close a 4-port section."""
        if self.z_ohm is not None:
            return (f"{self.name!r} is an impedance z_ohm, one leg's with no common mode, at the end of the 4-port section {section!r}: "
                    "give the section ports=2")
        return (f"{self.name!r} is a .s1p file, with no common mode, at the end of the 4-port section {section!r}: give a .s2p of "
                "the pair, or R and C")

    @property
    def measured_f_hz(self) -> np.ndarray | None:
        return None if self.measured is None else self.measured[0]

    def reflection(self, f_hz) -> np.ndarray:
        """Gamma(f) in the differential reference 2 ``z0_ohm``: 93A-17 with the termination's impedance."""
        f_hz = np.asarray(f_hz, dtype=float)
        if self.measured is not None:
            f_in, gamma = self.measured
            return gamma if np.array_equal(f_hz, f_in) else interp_measured(gamma, f_in, f_hz)
        if self.z_ohm is not None:
            return termination_reflection(self._z(f_hz), self.z0_ohm)
        if self.c_f == 0:
            return np.full(f_hz.shape, termination_reflection(self.r_ohm, self.z0_ohm))
        return termination_reflection(rc_impedance(f_hz, self.r_ohm, self.c_f), self.z0_ohm)

    def impedance(self, f_hz) -> np.ndarray:
        """The differential impedance the termination stands for, 2 (R parallel C) from its per-leg values."""
        f_hz = np.asarray(f_hz, dtype=float)
        if self.measured is not None:
            return impedance_of_reflection(self.reflection(f_hz), 2 * self.z0_ohm)
        if self.z_ohm is not None:
            return 2 * self._z(f_hz)
        return 2 * rc_impedance(f_hz, self.r_ohm, self.c_f)

    def _common_admittance(self, f_hz) -> np.ndarray:
        return 1 / self._r_common + 2j * np.pi * f_hz * self._c_common

    def reflection_modes(self, f_hz) -> np.ndarray:
        """Gamma(f) in both modes, (n_freq, 2, 2), rows the reflected mode and columns the incident one, differential
        first, in the references 2 ``z0_ohm`` and ``z0_ohm`` / 2."""
        f_hz = np.asarray(f_hz, dtype=float)
        if not self.has_modes:
            raise ValueError(f"{self.name}: a .s1p file or an impedance z_ohm is one differential port, with no common mode: give a "
                             ".s2p of the pair, or R and C")
        if self._modes is not None:
            f_in = self.measured[0]
            if np.array_equal(f_hz, f_in):
                return self._modes
            return mode_matrix(*(interp_measured(self._modes[:, i, j], f_in, f_hz) for i, j in
                                 ((0, 0), (0, 1), (1, 0), (1, 1))))
        dd = self.reflection(f_hz)
        if self.r_cm_ohm is None and self.c_cm_f is None:
            return mode_matrix(dd, 0.0, 0.0, dd)                       # R / 2 in Z0 / 2 is R in Z0
        y = self._common_admittance(f_hz) * self.z0_ohm / 2
        return mode_matrix(dd, 0.0, 0.0, (1 - y) / (1 + y))

    def impedance_modes(self, f_hz) -> np.ndarray:
        """The impedance matrix in both modes in ohm, (n_freq, 2, 2), between (V_d, V_c) and (I_d, I_c), as in
        :func:`~linkelf.core.signal.analog.network.impedance_of_mixed_reflection`."""
        f_hz = np.asarray(f_hz, dtype=float)
        if self.sparams is not None or self.z_ohm is not None:
            return impedance_of_mixed_reflection(self.reflection_modes(f_hz), self.z0_ohm)
        if self.r_cm_ohm is None and self.c_cm_f is None:
            return mode_matrix(self.impedance(f_hz), 0.0, 0.0, self.impedance(f_hz) / 4)
        y = self._common_admittance(f_hz)
        with np.errstate(divide="ignore", invalid="ignore"):
            return mode_matrix(self.impedance(f_hz), 0.0, 0.0, np.where(y == 0, np.inf, 1 / y))


class GaussianEdge(NamedTuple):
    """A driver's transition as a filter on a section's source: H_t of IEEE 802.3 Eq. (93A-46).

    Attributes
    ----------
    t_r_ns : float
        20 to 80 % transition time T_r, in ns.
    passes : float, default 2
        The exponent's factor. 2 is Eq. (93A-46).
    delay_ns : float, default 0
        A pure delay on top, in ns.

    Examples
    --------
    >>> e = GaussianEdge(0.008)
    >>> float(e.response(np.array([0.0]))[0].real), bool(abs(e.response(np.array([53.125e9]))[0]) < 1)
    (1.0, True)
    """

    t_r_ns: float
    passes: float = 2.0
    delay_ns: float = 0.0

    def response(self, f_hz) -> np.ndarray:
        delays = (self.delay_ns,) if self.delay_ns else ()
        return gaussian_response(np.asarray(f_hz, dtype=float) / 1e9, self.t_r_ns, passes=self.passes, delays_ns=delays)


@dataclass
class TxPort(_Port):
    """A Tx output: the source end of a network section.

    Parameters
    ----------
    name : str
    r_ohm : float, optional
        Termination per leg (802.3 R_d). 0 is an ideal voltage source.
    c_f : float, default 0
        Shunt capacitance per leg (802.3 C_d), at the port, behind the resistor.
    path : str or Path, optional
        The old name of ``sparams``, still accepted.
    sparams : str or Path, optional
        Instead of ``r_ohm`` and ``c_f``: a ``.s1p`` file (one port: one leg's or the pair's, as its reference says; see Notes),
        a ``.s2p`` file (one pair), or a larger file with a ``port_order``.
    z0_ohm : float, default 50
        Single-ended reference.
    f_max_hz : float, default inf
        Keep a file's data up to the first frequency at or above this.
    port_order : sequence of int or dict, optional
        Which two ports of a file are the pair that faces the network, 0-based: (+, -), or named,
        ``{"out+": 2, "out-": 3}`` (or ``"in+"``, ``"in-"``). A larger file needs it, and its other ports stay
        terminated in the reference. Refused when inconsistent. ``port_order_used`` records the order read.
    r_cm_ohm, c_cm_f : float, optional
        The common mode of a 4-port section, when it is not the two legs in parallel: the resistance from the pair
        to ground, ``inf`` for none, and the capacitance, both for the two legs together. Default: ``r_ohm`` / 2
        and 2 ``c_f``.
    kind : {"thevenin", "norton"}, default "thevenin"
        What the input waveform is. ``"thevenin"``: a voltage source behind the impedance, and the waveform
        (in V) is half its open-circuit voltage, so a matched section gives S21. ``"norton"``: a current source
        across the impedance, and the waveform is the source current in A (a photodiode, later).
    edge : GaussianEdge, optional
        The driver's transition, in the section's one transfer function: a sheet's reference link's (its die port, whenever the sheet
        gives T_r above 0), whose transmitter holds none. A transmitter's own edge lives on the transmitter
        (:class:`~linkelf.blocks.transmitter.PamTransmitter` ``edge``), and a lane with both warns
        (:class:`~linkelf.blocks.analog.TxFrontEndDoubleCountWarning`, raised by the link). Thevenin only.
    z_ohm : callable or circuit, optional, keyword only
        Instead of ``r_ohm`` and ``c_f`` or a file: the impedance per leg as a function of frequency, ``z_ohm(f_hz)`` in ohm, complex,
        or a circuit that gives it as ``input_impedance(f_hz)`` (a link's spec writes a circuit, not a function).
        One leg's, so differential only: no common mode, no 4-port section. A Thevenin source with it drives as a
        file does.
    s1p_as : {"single_ended", "differential"}, optional, keyword only
        What a ``.s1p`` holds, when its reference does not say it: one leg's reflection, renormalized from the
        file's reference to ``z0_ohm``, or the pair's port, renormalized to 2 ``z0_ohm``. Default None: the file's reference
        decides (see Notes). A ``.s1p`` only: refused with ``r_ohm``, ``z_ohm``, a ``.s2p`` or a larger file, and any other value.

    Warns
    -----
    LinkElfWarning
        A ``.s1p`` whose reference is not its reading's: neither ``z0_ohm`` nor 2 ``z0_ohm`` (read as one leg), or not the one
        ``s1p_as`` reads it in (2 ``z0_ohm`` for the pair's, ``z0_ohm`` for one leg's). The warning names the reference, the
        reading taken, the other and the keyword, at the line that built the port.

    Notes
    -----
    This is a termination view of the driver's output, not new physics: the driver stays what it is, and this
    block says what impedance the network sees and how the driver's waveform becomes a wave.

    **A ``.s1p``** is one port, and its reference, on its option line (50 ohm when it states none), says what it
    holds: in ``z0_ohm`` (within :func:`numpy.isclose`) one leg's reflection, the usual way a photodiode's or a TIA's port is
    written; in 2 ``z0_ohm`` the pair's port; in any other reference one leg's, renormalized to ``z0_ohm``, with a warning.
    For two equal legs one leg's reflection in ``z0_ohm`` and the pair's in 2 ``z0_ohm`` are the same number, so a leg's file is
    taken as is. ``s1p_as`` reads it otherwise, in any reference. Read as the pair's, a leg's 50 ohm file puts the pair at one
    leg's impedance, half the true one; read as one leg, a pair's file puts it at twice.

    The one conversion of a section is :func:`~linkelf.core.signal.analog.channel.voltage_transfer`, whose ``h_tx`` carries
    :meth:`drive`, the factor that turns the waveform into half the open-circuit voltage at the port:

    - ``"thevenin"`` with R and C: 1 / (1 + j w R C), because C sits at the port behind R. So the port equals
      R alone in front of a shunt C two-port, as 802.3's die model has it;
    - ``"thevenin"`` from a file: 1. A file gives the reflection and says nothing of how the source drives
      the port, so the waveform is taken as half the open-circuit voltage at the port itself;
    - ``"norton"``: Z(f) / 2, the source current across the differential impedance, halved.

    For one (R, C) a Thevenin source of waveform v and a Norton source of current v / R are the same circuit,
    with the same result.

    In a 4-port section the same holds per mode (:meth:`drive_modes`). R and C per leg stand for two legs to ground,
    so in the common mode they are R / 2 and 2 C in a reference of ``z0_ohm`` / 2, which gives the same reflection
    as in the differential mode. A file of one pair gives all four terms of the reflection, conversion included. A ``.s1p`` has no common mode, so it cannot end a 4-port section.

    Not modelled: an impedance that moves with the data or the swing (a driver's output impedance per level),
    return loss from the driver's supply, and the driver's own noise.

    Examples
    --------
    >>> p = TxPort("tx_out", r_ohm=50.0)
    >>> [float(x) for x in p.reflection(np.array([1e9]))], p.drive(np.array([1e9]))
    ([0.0], 1.0)
    >>> TxPort("pd", r_ohm=50.0, kind="norton").drive(np.array([1e9])).real.tolist()
    [50.0]
    """

    kind: str = "thevenin"
    side: str = field(default="source", init=False)
    edge: GaussianEdge | None = field(default=None, kw_only=True)

    def __post_init__(self):
        super().__post_init__()
        if self.kind not in ("thevenin", "norton"):
            raise ValueError(f'{self.name}: kind must be "thevenin" or "norton"')
        if self.edge is not None and self.kind == "norton":
            raise ValueError(f"{self.name}: a transition is a voltage source's, not a current source's")
        if self.kind == "norton" and self.r_ohm == 0:
            raise ValueError(f"{self.name}: a current source needs an impedance across it")
        if self.kind == "norton" and self.r_cm_ohm == np.inf and not self.c_cm_f:
            raise ValueError(f"{self.name}: a current source needs an impedance across it in the common mode too")

    @property
    def input_unit(self) -> str:
        """The unit of the waveform this port takes."""
        return "A" if self.kind == "norton" else "V"

    def drive(self, f_hz):
        """The waveform as half the open-circuit voltage at the port: ``h_tx`` of the section's conversion."""
        if self.kind == "norton":
            return self.impedance(f_hz) / 2
        edge = 1.0 if self.edge is None else self.edge.response(f_hz)
        if self.measured is not None or self.c_f == 0:
            return edge
        return edge / (1 + 2j * np.pi * np.asarray(f_hz, dtype=float) * self.r_ohm * self.c_f)

    def drive_modes(self, f_hz) -> np.ndarray:
        """:meth:`drive` in both modes, (n_freq, 2, 2): the ``h_tx`` of a 4-port section's conversion."""
        f_hz = np.asarray(f_hz, dtype=float)
        if self.kind == "norton":
            return self.impedance_modes(f_hz) / 2
        dd = np.broadcast_to(self.drive(f_hz), f_hz.shape)
        if self.r_cm_ohm is None and self.c_cm_f is None:
            return mode_matrix(dd, 0.0, 0.0, dd)
        if self._c_common == 0:
            return mode_matrix(dd, 0.0, 0.0, 1.0)
        if self._r_common == np.inf:
            return mode_matrix(dd, 0.0, 0.0, 0.0)                      # nothing drives a capacitor from behind an open
        return mode_matrix(dd, 0.0, 0.0, 1 / (1 + 2j * np.pi * f_hz * self._r_common * self._c_common))


@dataclass
class RxPort(_Port):
    """A receiver input: the load end of a network section.

    Parameters
    ----------
    name : str
    r_ohm : float, optional
        Termination per leg (802.3 R_d). It must be positive and finite: a high-impedance input is a large
        ``r_ohm``.
    c_f : float, default 0
        Shunt capacitance per leg (802.3 C_d).
    path : str or Path, optional
        The old name of ``sparams``, still accepted.
    sparams : str or Path, optional
        Instead of ``r_ohm`` and ``c_f``: a ``.s1p`` file (one port: one leg's or the pair's, as its reference says; see Notes),
        a ``.s2p`` file (one pair), or a larger file with a ``port_order``.
    z0_ohm : float, default 50
        Single-ended reference.
    f_max_hz : float, default inf
        Keep a file's data up to the first frequency at or above this.
    port_order : sequence of int or dict, optional
        Which two ports of a file are the pair that faces the network, 0-based: (+, -), or named,
        ``{"in+": 0, "in-": 1}`` (or ``"out+"``, ``"out-"``). A larger file needs it, and its other ports stay
        terminated in the reference. Refused when inconsistent. ``port_order_used`` records the order read.
    r_cm_ohm, c_cm_f : float, optional
        The common mode of a 4-port section, when it is not the two legs in parallel: the resistance from the pair
        to ground, ``inf`` for none (a floating centre), and the capacitance, both for the two legs together.
        Default: ``r_ohm`` / 2 and 2 ``c_f``.
    sense : {"voltage", "current"}, default "voltage"
        What the receiver reads: the voltage across its input impedance, or the current into it, as a
        :class:`~linkelf.blocks.analog.Tia` does. The section's output is in V or in A accordingly.
    z_ohm : callable or circuit, optional, keyword only
        Instead of ``r_ohm`` and ``c_f`` or a file: the impedance per leg as a function of frequency, ``z_ohm(f_hz)`` in ohm, complex,
        or a circuit that gives it as ``input_impedance(f_hz)`` (a link's spec writes a circuit, not a function): a
        modelled input, such as a shunt-feedback TIA's Z_in(f), which
        :meth:`Tia.from_shunt_feedback <linkelf.blocks.analog.Tia.from_shunt_feedback>` gives its own port. One leg's, so
        differential only: no common mode, no 4-port section.
    s1p_as : {"single_ended", "differential"}, optional, keyword only
        What a ``.s1p`` holds, when its reference does not say it: one leg's reflection, renormalized from the
        file's reference to ``z0_ohm``, or the pair's port, renormalized to 2 ``z0_ohm``. Default None: the file's reference
        decides (see Notes). A ``.s1p`` only: refused with ``r_ohm``, ``z_ohm``, a ``.s2p`` or a larger file, and any other value.

    Warns
    -----
    LinkElfWarning
        A ``.s1p`` whose reference is not its reading's, as at :class:`TxPort`.

    Notes
    -----
    This is a termination view of the receiver's input, not new physics: the receiver stays what it is, and this
    block says what impedance the network sees and what the receiver reads.

    A ``.s1p`` reads as at :class:`TxPort`: one leg's in ``z0_ohm``, the pair's in 2 ``z0_ohm``, one leg's with a
    warning in any other reference, unless ``s1p_as`` says otherwise.

    A current is the voltage across the input divided by the impedance of the input at each frequency, so with
    a C it is the current into R and C together. A current through R alone is that R as the port and C as a
    shunt in a two-port block in front of it.

    In a 4-port section the same holds per mode, as at :class:`TxPort`. A current is then I_d = (I+ - I-) / 2 in the
    differential mode and I_c = I+ + I- in the common mode.

    **Which ports carry thermal noise**. None does here. A physical termination's resistor
    has 4 k T / R, which a later step adds; a modelled input carries none of its own: a shunt-feedback TIA's low input impedance,
    R_F / (1 + A), comes from feedback, whose noise is the TIA's (R_F's 4 k T / R_F and the amplifier's sources, in its circuit or
    its stated figure), so a resistor's noise there would count it again (18.2 pA/sqrt(Hz) for 50 ohm at 300 K, more than a 16
    pA/sqrt(Hz) TIA's whole figure).

    Not modelled: an impedance that moves with the swing or the gain setting, what the receiver does with the
    common mode at its input (a finite common-mode rejection), and the receiver's own noise.

    Examples
    --------
    >>> p = RxPort("rx_in", r_ohm=150.0)
    >>> [float(x) for x in p.reflection(np.array([1e9]))], p.output_unit
    ([0.5], 'V')
    >>> RxPort("tia_in", r_ohm=25.0, sense="current").output_unit
    'A'
    """

    sense: str = "voltage"
    side: str = field(default="load", init=False)

    def __post_init__(self):
        super().__post_init__()
        if self.sense not in ("voltage", "current"):
            raise ValueError(f'{self.name}: sense must be "voltage" or "current"')
        if self.r_ohm == 0:
            raise ValueError(f"{self.name}: an input needs an impedance above 0: a virtual ground is a small r_ohm")

    @property
    def output_unit(self) -> str:
        """The unit of what the section gives this receiver."""
        return "A" if self.sense == "current" else "V"


def _measured_block(name, sparams, ports, port_order, *, z0_ohm=None, s2p_as="differential"):
    """A measurement as a block: a path, a :class:`TouchstoneFile` entry (or a mapping of its fields) with its options, or anything
    with a two-port view. ``z0_ohm``: the reference a file is renormalized to and a block must be in (a piece's); None, 50 ohm
    and any block's own. ``s2p_as``: how a ``.s2p`` entry that does not say is read."""
    if not hasattr(sparams, "two_port"):
        if isinstance(sparams, (str, Path)) and z0_ohm is None:             # an active block's file, as it always read
            return TouchstoneNetwork(name, sparams, port_order=port_order, ports=2 if ports is None else ports)
        entry = TouchstoneFile.of(sparams)
        if not Path(entry.path).expanduser().is_file():
            raise FileNotFoundError(f"{name}: {entry.path} is not a file")
        return TouchstoneNetwork(name, entry.path, 50.0 if z0_ohm is None else float(z0_ohm), float(entry.f_max_hz),
                                 entry.port_order if entry.port_order is not None else port_order, flip=bool(entry.reverse),
                                 ports=2 if ports is None else ports, s2p_as=s2p_as if entry.s2p_as is None else entry.s2p_as)
    if ports == 4 and "four_port" not in sparams.views:
        raise ValueError(f"{name}: ports=4 asks for both modes, and {sparams.name!r} has only the differential part")
    if z0_ohm is not None and sparams.z0_ohm != z0_ohm:
        raise ValueError(f"{name}: {sparams.name!r} is in a reference of {sparams.z0_ohm:g} ohm and the piece in {z0_ohm:g} ohm: "
                         "a piece is in one reference, so give its data in the piece's")
    return sparams


def _setting_table(name, sparams, setting=None, *, ports=None, port_order=None) -> dict:
    """The optional ``sparams=`` of a block as a table {setting: block}.

    Parameters
    ----------
    name : str
        The block's name.
    sparams : path, block with a two-port view, or dict of them
        One measurement, or one per setting. One measurement is the table of the present setting, so moving the
        block to another setting finds nothing, rather than keeping the old measurement.
    setting : optional
        The block's present setting (:meth:`SparamsOption.sparams_setting`).
    ports : {2, 4}, optional
        For a file, the ``ports`` of its :class:`TouchstoneNetwork`, default 2. A block given here must have what
        is asked.
    port_order : sequence of int or dict, optional
        For a file, the ``port_order`` of its :class:`TouchstoneNetwork`. With a table, the same for each file.

    Returns
    -------
    dict
        Files are read here, once: blocks already read pass through, so a copy of a block at another setting
        reads nothing again.
    """
    table = sparams if isinstance(sparams, dict) else {setting: sparams}
    return {k: _measured_block(f"{name}[{k}]", v, ports, port_order) for k, v in table.items()}


def _same_setting(a, b) -> bool:
    if isinstance(a, Real) and isinstance(b, Real):
        return abs(a - b) < 1e-9
    return a == b


class SparamsOption(Block):
    """What a block built from a measurement offers: the two-port view of its present setting.

    With ``sparams=`` the block offers the two-port view and only that one: the measurement is the block, it joins
    the adjacent section, and its S21, S11, S22 and S12 go into the cascade. No active block is a special case: a
    real one has S12 near 0, and with S12 = 0 the cascade's arithmetic isolates what follows it. Without
    ``sparams=`` the block keeps its behavioural form, has no two-port view, and so ends the section.

    With ``ports=4``, or a block in ``sparams`` that has both modes, it also offers the four-port view, and a section
    takes all 16 terms of the measurement. ``port_order`` is the file's port order, as at
    :class:`TouchstoneNetwork`, and each measured block records the order it used (``port_order_used``).

    A block with knobs takes one measurement per setting. The setting is read when the
    section is built, so a changed setting needs the section cascaded again, which
    :meth:`Link.with_sections <linkelf.blocks.link.Link.with_sections>` does. A Live setting would need that
    during a run and is refused.
    """

    def sparams_setting(self):
        """The key of the present setting in the table; None for a block with no knobs."""
        return None

    def _take_sparams(self, setting=None):
        """Read the table once and declare the views of what it holds."""
        self.sparams = _setting_table(self.name, self.sparams, setting, ports=self.ports, port_order=self.port_order)
        both = all("four_port" in b.views for b in self.sparams.values())
        self.ports = 4 if both else 2
        self.views = frozenset({"two_port", "four_port"} if both else {"two_port"})

    def _no_sparams_options(self):
        if self.ports is not None or self.port_order is not None:
            raise ValueError(f"{self.name}: ports and port_order go with sparams")

    def measured(self):
        """The block of the present setting."""
        key = self.sparams_setting()
        for k, block in self.sparams.items():
            if _same_setting(k, key):
                return block
        raise ValueError(f"{self.name}: no S-parameters for the setting {key!r}; the table has {list(self.sparams)}")

    @property
    def z0_ohm(self) -> float:
        return next(iter(self.sparams.values())).z0_ohm

    @property
    def measured_f_hz(self):
        return None if getattr(self, "bypass", False) else self.measured().measured_f_hz

    def two_port(self, f_hz) -> S2p:
        if self.sparams is None:
            raise ValueError(f"{self.name} has no two-port view: it was built without sparams=")
        if getattr(self, "bypass", False):
            return through_s2p(np.size(f_hz))
        return self.measured().two_port(f_hz)

    def four_port(self, f_hz) -> MixedS4p:
        if self.ports != 4:
            raise _no_four_port(self)
        if getattr(self, "bypass", False):
            return through_mixed(np.size(f_hz))
        return self.measured().four_port(f_hz)


class ModeTransfers(NamedTuple):
    """The transfers of a 4-port section, on its grid. The first letter is the output's mode, the second the input's.

    A voltage is V_d = V+ - V- or V_c = (V+ + V-) / 2, a current is I_d = (I+ - I-) / 2 or I_c = I+ + I-, and the
    input is a waveform of the source's kind in that mode. So ``cd`` is the common-mode voltage at the load per
    differential waveform. With matched ends it is SCD21 / 2, and ``dc`` is 2 SDC21: the factors come from the
    references of the two modes (:func:`~linkelf.core.signal.analog.channel.voltage_transfer_mixed`). A common-mode figure in wave
    ratios is SCD21 itself, so ``cd`` is half of that number for the same path.
    """

    dd: np.ndarray                  #: differential output per differential input: the through
    cd: np.ndarray                  #: common-mode output per differential input
    dc: np.ndarray                  #: differential output per common-mode input
    cc: np.ndarray                  #: common-mode output per common-mode input


class NetworkResponse(NamedTuple):
    """What :func:`network_section` gives: the cascade and the one conversion of it."""

    f_hz: np.ndarray                #: the section's grid
    s: S2p                          #: the cascade of the blocks, in the section's reference; SDD of ``mixed`` if any
    gamma_source: np.ndarray        #: Gamma of the source termination, 0 when matched; differential
    gamma_load: np.ndarray          #: Gamma of the load termination, 0 when matched; differential
    h: np.ndarray                   #: the transfer function from source to load; with ports=4, ``modes.dd``
    unit: str                       #: output per input: "V/V", "A/V", "V/A" or "A/A"
    mixed: MixedS4p | None = None   #: with ports=4, the cascade in both modes
    modes: ModeTransfers | None = None  #: with ports=4, the through and the mode-conversion transfers

    @property
    def ports(self) -> int:
        """4 when the section was cascaded in both modes, otherwise 2."""
        return 2 if self.mixed is None else 4


def _section_ports(blocks, ports) -> int:
    """The ``ports`` of a section: as asked, or 4 when a block has ``ports=4``. A 4-port section needs all its blocks."""
    if ports is None:
        ports = 4 if any(getattr(b, "ports", 2) == 4 for b in blocks) else 2
    if ports not in (2, 4):
        raise ValueError(f"a section's ports must be 2 or 4, not {ports!r}")
    missing = [b.name for b in blocks if "four_port" not in b.views]
    if ports == 4 and missing:
        raise ValueError(f"a 4-port section needs both modes of every block, and these have only the differential "
                         f"part: {missing}. Build them with ports=4, or give the section ports=2")
    return ports


def _current_out(h, z):
    """Currents into a load per input, from the voltages across it and its impedance matrix."""
    if np.any(z[:, 0, 1] != 0) or np.any(z[:, 1, 0] != 0):
        return np.linalg.solve(z, h)
    return np.stack([h[:, 0, :] / z[:, 0, 0, None], h[:, 1, :] / z[:, 1, 1, None]], 1)


@dataclass(frozen=True)
class _SourceSide:
    """What a load at the far end of a network section sees looking back: the section's pieces closed by its source termination,
    for a TIA referred to its pin. Evaluated on any grid, lazily; picklable.

    ``impedance(f)`` is Z_s per leg, z0 (1 + Gamma) / (1 - Gamma) of the reflection looking back (a section's differential reflection
    in 2 z0 of a single-ended chain is its leg's in z0); ``noise_current(f, T)`` its thermal noise as a short-circuit current,
    A^2/Hz, by Bosma's noise waves (:func:`~linkelf.core.noise.devices.source_noise_current`).

    Where a piece or the source is read from a file, Gamma is cascaded as it is on the files' common range (their grids' overlap,
    :func:`~linkelf.core.signal.analog.network.section_grid`). Beyond it each piece's file is extended by the section's rules
    (:func:`~linkelf.core.signal.analog.network.move_response` with the default
    :class:`~linkelf.core.signal.analog.network.ResponseRules`: each S-parameter's magnitude on its trend, capped at its last value,
    its phase at its group delay's trend), the pieces and the source with no file taken at the frequency itself, and the whole
    cascaded there; Gamma's magnitude is held at 1 or below, a passive network's bound (an extension's phases need not keep the
    unitary relations a lossless piece's data hold, so the cascade can reach above 1 there). A source port read from a file, a
    one-port, is continued beyond its data as its admittance at the data's last point, its conductance held (0 or more) and its
    susceptance carried as the capacitance it is there (an inductance where it is negative), not by its reflection moved by those
    rules: a capacitive port's reflection moved at its group delay rotates past a short into false resonances, its impedance 30 to
    40 times off beyond a photodiode's file; a port that is a conductance and a capacitance, as a
    photodiode's is, is continued exactly. The trend's anchor is ``f_top_hz`` (the
    Nyquist frequency of the TIA's grid, which the link sets), so a value does not depend on which frequencies are asked. Beyond the
    files the thermal noise is Twiss's 4 k T Re(1 / Z_s) of that Gamma, which Bosma's waves equal on the data for a network at one
    temperature (defect 2). Extending Gamma itself by those rules would rotate a reactance's reflection at a
    constant group delay through every reactance, and so through false resonances with the TIA's input; each piece's own data
    extended keeps the cascade's physics (on the 100G pluggable with its bond as a 110 GHz file, the TIA's noise density within 0.3 %
    of the parametric bond's up to 850 GHz, against a factor of 5 at a false resonance; with a 100 GHz file within 2 %). The
    extension holds each magnitude on its own trend, so a lossless piece is not kept lossless beyond its data: the source side's
    own thermal noise there is the extension's, far above a lossless bond's where both are far below the TIA's own."""

    pieces: tuple
    source: object
    z0_ohm: float
    name: str = ""
    f_top_hz: float | None = None

    def _measured(self) -> np.ndarray | None:
        """The files' common grid, or None where nothing is read from a file."""
        members = (*_folded(self.pieces), *(() if self.source is None else (self.source,)))
        grids = [m.measured_f_hz for m in members if getattr(m, "measured_f_hz", None) is not None]
        return section_grid(grids) if grids else None

    def _closed(self, f_hz):
        f = np.asarray(f_hz, dtype=float)
        s = cascade_network([b.two_port(f) for b in _folded(self.pieces)], f.size)
        g_s = np.zeros(f.shape) if self.source is None else np.broadcast_to(self.source.reflection(f), f.shape)
        return s, g_s

    def _gamma_on(self, f) -> np.ndarray:
        s, g_s = self._closed(f)
        return s.s22 + s.s21 * s.s12 * g_s / (1.0 - s.s11 * g_s)

    def _split(self, f_hz):
        """``(f, the measured grid or None, inside)``: which of ``f`` lie on the files' range."""
        f = np.asarray(f_hz, dtype=float)
        grid = self._measured()
        inside = np.ones(f.shape, dtype=bool) if grid is None else (f >= grid[0]) & (f <= grid[-1])
        return f, grid, inside

    def reflection(self, f_hz) -> np.ndarray:
        """Gamma looking back from the far end, in the leg's reference ``z0_ohm``."""
        f, grid, inside = self._split(f_hz)
        if inside.all():
            return self._gamma_on(f)
        out = np.empty(f.shape, dtype=complex)
        if inside.any():
            out[inside] = self._gamma_on(f[inside])
        beyond = f[~inside]
        top = max(float(grid[-1]), float(beyond.max()), float(self.f_top_hz or 0.0))
        f_ext = np.union1d(grid, np.r_[beyond, top])

        def moved(two_port):                       # a file's S-parameters on the common range, extended by the section's rules
            return S2p(*(move_response(x, grid, f_ext, ResponseRules()) for x in two_port(grid)))

        def measured(m):
            return getattr(m, "measured_f_hz", None) is not None

        s = cascade_network([moved(b.two_port) if measured(b) else b.two_port(f_ext) for b in _folded(self.pieces)], f_ext.size)
        if self.source is None:
            g_s = np.zeros(f_ext.shape)
        elif measured(self.source):
            g_s = _port_continued(self.source.reflection(grid), grid, f_ext, self.z0_ohm)
        else:
            g_s = np.broadcast_to(self.source.reflection(f_ext), f_ext.shape)
        g = s.s22 + s.s21 * s.s12 * g_s / (1.0 - s.s11 * g_s)
        mag = np.abs(g)
        g = np.where(mag > 1.0, g / np.where(mag > 0, mag, 1.0), g)               # a passive network's |Gamma| <= 1
        out[~inside] = g[np.searchsorted(f_ext, beyond)]
        return out

    def impedance(self, f_hz) -> np.ndarray:
        """Z_s(f) per leg, ohm; ``inf`` where the reflection is 1 (an open: an ideal current source)."""
        g = self.reflection(f_hz)
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(np.isclose(g, 1.0, rtol=0.0, atol=1e-15), np.inf, self.z0_ohm * (1.0 + g) / (1.0 - g))

    def noise_current(self, f_hz, temperature_k: float) -> np.ndarray:
        """The source side's thermal noise as a short-circuit current at the far end, A^2/Hz, at ``temperature_k``."""
        from linkelf.core.noise.devices import BOLTZMANN, source_noise_current

        f, _, inside = self._split(f_hz)
        if inside.all():
            s, g_s = self._closed(f)
            return source_noise_current(s, g_s, self.z0_ohm, temperature_k)[0]
        out = np.empty(f.shape)
        if inside.any():
            s, g_s = self._closed(f[inside])
            out[inside] = source_noise_current(s, g_s, self.z0_ohm, temperature_k)[0]
        g = self.reflection(f[~inside])                     # Twiss: 4 k T Re(Y_s), Y_s = (1 - Gamma) / (z0 (1 + Gamma))
        with np.errstate(divide="ignore", invalid="ignore"):
            re_y = np.where(np.abs(1.0 + g) > 0, (1.0 - np.abs(g) ** 2) / (self.z0_ohm * np.abs(1.0 + g) ** 2), 0.0)
        out[~inside] = 4.0 * BOLTZMANN * float(temperature_k) * np.maximum(re_y, 0.0)
        return out


def _capacitance_of(b) -> float | None:
    """A piece's capacitance to ground per leg where the piece is that alone (a bypassed piece: 0, a through); None otherwise."""
    if getattr(b, "bypass", False):
        return 0.0
    if isinstance(b, EsdNetwork):
        return b.lumped_capacitance_f
    if (isinstance(b, ShuntAdmittance) and b.per_leg and b.table is None and b._data is None and math.isinf(b.r_ohm)
            and math.isinf(b.l_h)):
        return float(b.c_f)
    return None


def _port_capacitance(port) -> float | None:
    """A source port's capacitance per leg where the port is that alone (no resistance, no file, no impedance); None otherwise."""
    if getattr(port, "path", None) is not None or getattr(port, "z_ohm", None) is not None:
        return None
    r = getattr(port, "r_ohm", None)
    return float(port.c_f) if r is not None and math.isinf(float(r)) else None


@dataclass(frozen=True)
class _NetworkNorton:
    """``norton(f_hz)`` of a source through pieces (:func:`network_norton`); picklable."""

    pieces: tuple
    source: object
    z0_ohm: float

    def __call__(self, f_hz):
        f = np.asarray(f_hz, dtype=float)
        z0 = float(self.z0_ohm)
        mats = [s2p_to_abcd(b.two_port(f), z0) for b in _folded(self.pieces)]
        ones, zeros = np.ones(f.shape, dtype=complex), np.zeros(f.shape, dtype=complex)
        abcd = cascade_abcd([(ones, zeros, zeros, ones), *mats])
        if self.source is None:
            y = zeros
        else:
            g = np.broadcast_to(np.asarray(self.source.reflection(f), dtype=complex), f.shape)
            with np.errstate(divide="ignore", invalid="ignore"):
                y = np.where(g == -1.0, np.inf, (1.0 - g) / (z0 * (1.0 + g)))
        return norton_at_port(abcd, y)


def network_norton(blocks, source=None, *, z0_ohm: float = 50.0) -> NortonSource:
    """A source through a section's pieces as its Norton equivalent at the far end, exact per frequency: what a TIA
    referred to its pin sees, its source admittance Y_s(f) and the current gain H(f) from the source's current, from the chain
    matrices of the pieces (each piece's two-port in the leg's reference, :func:`~linkelf.core.signal.analog.network.s2p_to_abcd`,
    cascaded) and the source's own admittance (:func:`~linkelf.core.signal.analog.network.norton_at_port`), not from a sum of
    capacitances. Where every piece is a capacitance to ground (:class:`ShuntAdmittance` per leg of a capacitance alone, a lumped
    :class:`EsdNetwork`) and the source a capacitance, ``capacitance_f`` is their sum, the pieces' in order with the source's added
    last, the closed form's loading. A piece read from a file is taken on its data's range.

    Parameters
    ----------
    blocks : sequence of network blocks
        In signal order from the source.
    source : TxPort, optional
        The source's port (a photodiode's, Norton); None: an ideal current source.
    z0_ohm : float, default 50

    Returns
    -------
    NortonSource

    Examples
    --------
    An ideal current source behind capacitances only is one capacitance, the closed form's loading:

    >>> n = network_norton([shunt_c("pd", 15e-15, per_leg=True), shunt_c("a", 6e-15, per_leg=True), shunt_c("b", 40e-15, per_leg=True)])
    >>> n.capacitance_f == 0.0 + 15e-15 + 6e-15 + 40e-15
    True
    >>> f = np.array([30e9])
    >>> bool(np.allclose(n.norton(f).y_s, 2j * np.pi * f * 61e-15, rtol=1e-12)), bool(np.allclose(n.norton(f).h, 1.0))
    (True, True)

    A photodiode's port (its shunt resistance) or a coil makes it a network, read exactly:

    >>> pd = TxPort("pd", r_ohm=1e4, c_f=15e-15, kind="norton")
    >>> network_norton([series_l("l", 50e-12, per_leg=True), shunt_c("b", 40e-15, per_leg=True)], pd).capacitance_f is None
    True
    """
    blocks = tuple(blocks)
    parts = [_capacitance_of(b) for b in _folded(blocks)]
    own = None if source is None else _port_capacitance(source)
    c = None
    if all(x is not None for x in parts) and (source is None or own is not None):
        crossing = 0.0
        for x in parts:
            crossing += x
        c = crossing if own is None else own + crossing
    return NortonSource(_NetworkNorton(blocks, source, float(z0_ohm)), capacitance_f=c)


def _port_continued(g_data, grid, f_ext, z0_ohm: float) -> np.ndarray:
    """A one-port's reflection on ``f_ext`` from its data on ``grid`` (``f_ext`` holds ``grid``): the data where they are; beyond
    them, on either side, its admittance at the nearest data point continued, the conductance held (0 or more) and the susceptance as
    the capacitance (or, negative, the inductance) it is at that point (:class:`_SourceSide`)."""
    g_data = np.asarray(g_data, dtype=complex)
    grid, f_ext = np.asarray(grid, dtype=float), np.asarray(f_ext, dtype=float)
    z0 = float(z0_ohm)
    out = np.empty(f_ext.shape, dtype=complex)
    on = np.searchsorted(f_ext, grid)
    out[on] = g_data
    for side, k in ((f_ext < grid[0], 0), (f_ext > grid[-1], -1)):
        if not side.any():
            continue
        with np.errstate(divide="ignore", invalid="ignore"):
            y_k = (1.0 - g_data[k]) / (z0 * (1.0 + g_data[k]))
        w_k, w = 2 * np.pi * float(grid[k]), 2 * np.pi * f_ext[side]
        g_c, b_c = max(float(y_k.real), 0.0), float(y_k.imag)
        with np.errstate(divide="ignore", invalid="ignore"):
            if b_c >= 0:
                y = g_c + 1j * (b_c / w_k) * w
            else:                                                     # an inductance: a short at DC
                y = g_c + 1j * b_c * w_k / np.where(w > 0, w, 1.0)
            out[side] = np.where((b_c < 0) & (w == 0), -1.0 + 0j, (1.0 - y * z0) / (1.0 + y * z0))
    return out


def _folded(blocks) -> list:
    """The blocks a section's fold cascades, in order: each block as it is, but a connector's parametric model as its two parts, the
    inductance then the capacitance (the other way round when it is turned), so that it cascades bit for bit as the two parts given
    one by one do (:func:`series_l` then :func:`shunt_c`, as two lumped parts). The star product
    is associative as mathematics and not bit for bit (:class:`NetworkGroup`); a part reads the same either way round."""
    out = []
    for b in blocks:
        if isinstance(b, ConnectorNetwork) and b._data is None and not b.bypass:
            parts = b._parts()
            out.extend(parts[::-1] if b.flip else parts)
        else:
            out.append(b)
    return out


def _four_port_response(blocks, source, load, f_hz, unit) -> NetworkResponse:
    """The section in both modes: one cascade, one conversion, the matrix form of what the two-port path does."""
    s = cascade_mixed_network([b.four_port(f_hz) for b in _folded(blocks)], f_hz.size)
    gamma_source = np.zeros((f_hz.size, 2, 2)) if source is None else source.reflection_modes(f_hz)
    gamma_load = np.zeros((f_hz.size, 2, 2)) if load is None else load.reflection_modes(f_hz)
    h = voltage_transfer_mixed(s, gamma_source, gamma_load, 1.0 if source is None else source.drive_modes(f_hz))
    if load is not None and load.sense == "current":
        h = _current_out(h, load.impedance_modes(f_hz))
    modes = ModeTransfers(h[:, 0, 0], h[:, 1, 0], h[:, 0, 1], h[:, 1, 1])
    return NetworkResponse(f_hz, s.sdd, gamma_source[:, 0, 0], gamma_load[:, 0, 0], modes.dd, unit, s, modes)


def network_section(blocks, source=None, load=None, f_hz=None, *, f_max_hz=None, f_step_hz=10e6,
                    ports=None) -> NetworkResponse:
    """Cascade adjacent blocks, then convert once: the transfer function from source to load.

    The S-parameters of ``blocks`` cascade into one S2p (:func:`~linkelf.core.signal.analog.network.cascade_network`), with
    all their reflections, and only that S2p is closed by the terminations at both ends. The conversion is
    :func:`~linkelf.core.signal.analog.channel.voltage_transfer`, IEEE 802.3 Eq. (93A-18), with the reflections of Eq.
    (93A-17) as arrays when the terminations depend on frequency. It is the only conversion; there is none
    per block.

    Parameters
    ----------
    blocks : sequence of two-port blocks
        In signal order, port 1 towards the source. Empty: the source meets the load directly.
    source : TxPort, optional
        None: a Thevenin source matched to the reference.
    load : RxPort, optional
        None: a load matched to the reference, voltage sensed.
    f_hz : array_like, optional
        The grid to work on. Default: :func:`~linkelf.core.signal.analog.network.section_grid` of the measured blocks.
    f_max_hz, f_step_hz : float
        The grid when no block is measured: 0 to ``f_max_hz``, at a step of at most ``f_step_hz``.
    ports : {2, 4}, optional
        2: the differential part of every block, whatever it holds, so an SDD-only cascade. 4: both modes of every
        block, with conversion, in :func:`~linkelf.core.signal.analog.sparams.cascade_mixed` and
        :func:`~linkelf.core.signal.analog.channel.voltage_transfer_mixed`. Default: 4 when a block has ``ports=4``, otherwise 2.

    Returns
    -------
    NetworkResponse
        With ``ports=4``, ``h`` is the through, differential to differential, and it holds whatever came back from
        the common mode. ``modes`` adds the transfers between the modes as separate results, and ``mixed`` the
        cascade.

    Raises
    ------
    ValueError
        Blocks in different references, nothing to build a grid from, or a 4-port section with a block or an end
        that has no common mode.

    Notes
    -----
    H is ``voltage_transfer(s, gamma_source, gamma_load, source.drive(f))``: V at the load per the source's
    waveform, with the waveform as in :class:`TxPort`. A current-sensing load gives that divided by the load's
    impedance at each frequency, in A. A Norton source gives the same per ampere of source current.

    An active block needs no special case. Its S12 is near 0, and with S12 = 0 the cascade's arithmetic stops
    anything downstream from reaching anything upstream: the denominators of
    :func:`~linkelf.core.signal.analog.sparams.cascade_s2p` touch only the block's own output side.

    Examples
    --------
    >>> f = np.array([0.0, 1e9, 2e9])
    >>> r = network_section([], TxPort("s", r_ohm=50.0), RxPort("l", r_ohm=150.0), f)
    >>> [float(round(x.real, 12)) for x in r.h], r.unit               # 2 R_L / (R_s + R_L)
    ([1.5, 1.5, 1.5], 'V/V')
    >>> r = network_section([], TxPort("s", r_ohm=50.0, kind="norton"), RxPort("l", r_ohm=50.0, sense="current"), f)
    >>> [float(round(x.real, 12)) for x in r.h], r.unit               # half the current each way
    ([0.5, 0.5, 0.5], 'A/A')
    """
    blocks = tuple(blocks)
    members = [*blocks, *(p for p in (source, load) if p is not None)]
    references = sorted({m.z0_ohm for m in members})
    if len(references) > 1:
        raise ValueError(f"blocks of one section need one reference: {[(m.name, m.z0_ohm) for m in members]}")
    ports = _section_ports(blocks, ports)
    if f_hz is None:
        grids = [m.measured_f_hz for m in members if m.measured_f_hz is not None]
        f_hz = section_grid(grids, f_max_hz, f_step_hz)
    f_hz = np.asarray(f_hz, dtype=float)
    unit_in = "V" if source is None else source.input_unit
    unit_out = "V" if load is None else load.output_unit
    if ports == 4:
        return _four_port_response(blocks, source, load, f_hz, f"{unit_out}/{unit_in}")
    s = cascade_network([b.two_port(f_hz) for b in _folded(blocks)], f_hz.size)
    gamma_source = np.zeros(f_hz.shape) if source is None else source.reflection(f_hz)
    gamma_load = np.zeros(f_hz.shape) if load is None else load.reflection(f_hz)
    h = voltage_transfer(s, gamma_source, gamma_load, 1.0 if source is None else source.drive(f_hz))
    if load is not None and load.sense == "current":
        h = h / load.impedance(f_hz)
    return NetworkResponse(f_hz, s, gamma_source, gamma_load, h, f"{unit_out}/{unit_in}")


#: how flat H(f) must be from a grid's first step to its second for a null at DC to be slower than the window: a
#: first-order corner meets this when its time constant is one window, 1 / (first step), or longer
_FLAT_FROM_THE_FIRST_STEP = 0.99

#: how small H(0) must be against H at the grid's first step to count as a null at DC. A capacitor's leak leaves H(0) small and
#: not 0, and that bin folds the same false baseline into the window as an exact 0
_NULL_AT_DC = 0.01

#: why a section's FIR has no null at DC, in a run's warning and the linear view's note
_DC_NULL_NOTE = ("DC is blocked here by AC coupling or a bias-tee inductor, with a corner far below the grid step, so the null at DC "
                 "is left out of the FIR and baseline wander is not modelled")


#: how large H(0) may be against H at the grid's first step and still be a slow shelf, not a response that is merely falling
_SHELF_AT_DC = 0.9

#: why a section's H(0) is not what its band says, in a run's warning
_DC_SHELF_NOTE = ("H(0) is well below a response that is flat from the grid's first step: a shelf with a corner far below the grid step. Its "
                  "FIR holds that as a false baseline until the path states ac_coupled")


def _dc_shelf(f_hz, h) -> float | None:
    """|H(0)| against H at the first step, for a shelf: flat from the first step, and not a null."""
    if not (f_hz.size > 3 and f_hz[0] == 0 and abs(h[1]) >= _FLAT_FROM_THE_FIRST_STEP * abs(h[2]) and abs(h[1]) > 0):
        return None
    ratio = float(abs(h[0]) / abs(h[1]))
    return ratio if _NULL_AT_DC < ratio <= _SHELF_AT_DC else None


def _dc_null_omitted(f_hz, h) -> bool:
    """A null at DC with H(f) already flat at the first step: a corner the section's window cannot hold."""
    return (f_hz.size > 3 and f_hz[0] == 0 and abs(h[0]) <= _NULL_AT_DC * abs(h[1])
            and abs(h[1]) >= _FLAT_FROM_THE_FIRST_STEP * abs(h[2]))


class SectionTruncation(NamedTuple):
    """How a section's FIR was cut: what a run reports for each section.

    ``taps`` and ``length_ui``: what the FIR keeps. ``threshold`` and ``threshold_length_ui``: the rule, and how long the
    threshold alone would keep. ``limit_ui``: the length limit, None for none. ``limit_cut``: the limit is what ended the
    FIR. ``dropped_energy``: the dropped tail's share of the response's energy. ``dropped_db``: its level against what
    is kept, ``-inf`` when nothing is dropped. ``dropped_abs_sum`` and ``dropped_rms``: the dropped tail as
    ISI, on the section's own response to a one-UI pulse read once per UI at its cursor's phase: the sum of the magnitudes of
    what the tail would have added, and its root sum of squares, each over the cursor (the largest sample of the kept pulse); a
    run warns when the sum is above ``SECTION_TAIL_LIMIT``, 0.05. ``wrapped_samples`` and ``wrapped_abs_sum``: a precursor that
    wrapped to the record's end and was folded onto the first tap
    (:func:`~linkelf.core.operators.transforms.fold_wrapped_precursor`): its length in samples and its sum of magnitudes over
    the response's peak; 0 where the record did not wrap. ``unfolded_samples``: the length of a run above the
    threshold at the record's end that the fold's bounds left where it is (too long or too large for a precursor, or not clear
    of content late in the record), the record used as it was before the fold; 0 with none. ``late_ui``: where the threshold's cut falls in
    the second half of the record (the record is 1 / f_step long), its place in UI, else 0: content that late is an echo that
    long, a spur of a measured file, or a response the record does not hold; a run warns of it. ``dc_shortfall``:
    the signed sum of the samples the cut dropped, over the response's largest gain: how far the FIR's DC gain falls
    short of the record's (below 0: over it). A lossy line's response falls as t^-3/2, so what a threshold drops is small
    sample by sample and not in sum; a constant level, and content below about 1 / (the FIR's length), read low by this
    share. A run warns above ``SECTION_DC_LIMIT``, 0.01.

    ``dc_error``: the FIR's DC gain (the sum of its taps) less the response's own H(0), over |H(0)|: what a
    constant level reads off by, above 0 over and below 0 short. H(0) is the response's value at its DC point; where it has
    none, or the FIR leaves out a null at DC, the value the section's rules carry it to, the FIR's own (its magnitude, with the
    sign of its real part). Where |H(0)| is under 1 % of the response's largest up to the symbol rate (a null at DC: a path
    that blocks DC, a crosstalk path) the share is over that largest. It holds the cut's part (``dc_shortfall`` times the
    largest gain over |H(0)|) and whatever else moves the DC gain; ``dc_shortfall``'s share of the largest gain reads a
    section that peaks far above H(0) as many times smaller than a constant level sees it. A run warns above
    ``SECTION_DC_LIMIT`` in either sign. ``half_rate_share`` and ``peak_over_band``: how the response stands
    near half the sample rate. ``half_rate_share``, on the band the FIR is made of (H moved onto the record's grid by the
    section's rules), the largest magnitude over the band's top eighth, the band the fold tapers
    (:data:`~linkelf.core.operators.transforms.WRAP_TAPER_FRACTION`), over the largest to half the sample rate.
    ``peak_over_band``, the largest magnitude to twice the half rate (a section computed from its values read there, one from
    data by its rules' extension) over the larger of its largest up to the symbol rate and its value at twice the half rate:
    above 1 where the response peaks above its band and falls again, a resonance; 1 on a response flat or falling from its
    band, or rising to a plateau (a line, a wire, an RC, a board, a shunt inductor). A run warns of a section whose
    ``peak_over_band`` is above ``SECTION_RESONANCE_OVER_BAND`` and whose ``half_rate_share`` is above
    ``SECTION_HALF_RATE_LIMIT``, 0.02: a resonance near the half rate, which the grid does not hold (:class:`NetworkSection`,
    notes)."""

    taps: int
    length_ui: float
    threshold: float
    threshold_length_ui: float
    limit_ui: float | None
    limit_cut: bool
    dropped_energy: float
    dropped_db: float
    dropped_abs_sum: float = 0.0
    dropped_rms: float = 0.0
    wrapped_samples: int = 0
    wrapped_abs_sum: float = 0.0
    unfolded_samples: int = 0
    late_ui: float = 0.0
    dc_shortfall: float = 0.0
    dc_error: float = 0.0
    half_rate_share: float = 0.0
    peak_over_band: float = 0.0


#: a run warns of a section whose cut drops more than this of its pulse's cursor, in the sum of the dropped tail's UI-spaced
#: magnitudes (:class:`SectionTruncation`): the tail as worst-case ISI. The threshold itself stays the profile's.
SECTION_TAIL_LIMIT = 0.05
#: a run warns of a section whose cut leaves its FIR's DC gain more than this share of the response's largest gain off the
#: record's (:class:`SectionTruncation`'s ``dc_shortfall``), or whose FIR's DC gain is more than this share of
#: |H(0)| off the response's H(0), in either sign (``dc_error``)
SECTION_DC_LIMIT = 0.01
#: a run warns of a section with a resonance above the signal's band (``peak_over_band`` above ``SECTION_RESONANCE_OVER_BAND``)
#: whose response over the top eighth of its band, to half the sample rate, reaches more than this share of its largest gain
#: there (:class:`SectionTruncation`'s ``half_rate_share``). Chosen by the accuracy accepted for the fold
#: (a 0.1 nH bond wire at 16 samples per UI, 1.3e-3 of H's peak, there H(0), up to f_b / 2 and 1.2e-2 up to 1.5 f_b):
#: over a sweep of 385 series-L, shunt-C sections, 12 to 64 samples per UI (the record), the sections it leaves
#: quiet are within 1.3e-3 and 1.2e-2 of |H(0)|, and it warns of each of the 33 the fold could not hold; at 0.05 the quiet
#: ones reach 2.9e-3 and 2.6e-2
SECTION_HALF_RATE_LIMIT = 0.02
#: a section's response peaks above its band, a resonance, where its largest to twice the half rate is more than this times the
#: larger of its largest up to the symbol rate and its value at twice the half rate (``peak_over_band``): a
#: line, a wire, an RC, a board or a shunt inductor, flat or falling from its band or rising to a plateau, reads 1. On the
#: sweep the resonances read 1.22 and more, and those the fold could not hold 4.2 and more; 1.1 leaves room for ripple
SECTION_RESONANCE_OVER_BAND = 1.1
#: the most samples per UI a run's note on the half rate searches for a rate that clears it
SECTION_HALF_RATE_SEARCH = 256
#: the step of the grid the search reads a computed section's response on beyond its own band, in parts of f_b / 2
_SEARCH_POINTS_PER_HALF_BAUD = 64


def _dropped_as_isi(kept: np.ndarray, tail, m: int) -> tuple[float, float]:
    """The dropped tail of a section's FIR as ISI: the section's response to a one-UI pulse, read once per UI at the cursor's
    phase; the sum of magnitudes and the root sum of squares of what the tail alone adds there, over the cursor."""
    if tail is None or not np.size(tail) or not kept.size:
        return 0.0, 0.0
    pulse = np.convolve(kept, np.ones(m))
    at = int(np.argmax(np.abs(pulse)))
    main = float(abs(pulse[at]))
    if main == 0.0:
        return 0.0, 0.0
    edge = np.r_[0.0, np.cumsum(tail)]                                   # the tail's own held pulse, from the cut on
    j = np.arange(np.size(tail) + m - 1)
    held = edge[np.minimum(j + 1, np.size(tail))] - edge[np.maximum(j + 1 - m, 0)]
    first = (at - kept.size) % m                                         # the cursor's phase, counted from the cut
    c = held[first::m]
    return float(np.abs(c).sum() / main), float(np.sqrt(np.sum(c ** 2)) / main)


def _band_reads(f_hz, magnitude, f_half_hz, f_b_hz) -> tuple[float, float, float, float, float]:
    """How |H| on ``f_hz`` stands near ``f_half_hz``, half a sample rate: ``(half_rate_share, peak_over_band,
    largest, peak, where)``. ``half_rate_share``, the largest over the top eighth of the band to ``f_half_hz`` (the band the fold
    tapers) over ``largest``, the largest to it; ``peak_over_band``, the largest to twice ``f_half_hz``, ``peak`` at ``where``,
    over the larger of the largest up to the symbol rate ``f_b_hz`` and the value at twice ``f_half_hz``: above 1 where the
    response peaks above its band and falls again, a resonance, and 1 on a response flat or falling from its band or rising to
    a plateau. ``f_hz`` reaches twice ``f_half_hz``. Zeros where the response is nothing."""
    tol = 1e-12 * f_half_hz
    inside = f_hz <= f_half_hz + tol
    a_in = magnitude[inside]
    largest = float(a_in.max()) if a_in.size else 0.0
    if not largest > 0.0:
        return 0.0, 0.0, 0.0, 0.0, 0.0
    top = a_in[f_hz[inside] >= (1.0 - WRAP_TAPER_FRACTION) * f_half_hz]
    window = f_hz <= 2.0 * f_half_hz + tol
    f_w, a_w = f_hz[window], magnitude[window]
    k = int(np.argmax(a_w))
    band = magnitude[f_hz <= f_b_hz]
    floor = max(float(band.max()) if band.size else 0.0, float(a_w[-1]))
    return (float(top.max()) / largest if top.size else 0.0, float(a_w[k]) / floor if floor > 0.0 else np.inf, largest,
            float(a_w[k]), float(f_w[k]))


@dataclass
class NetworkSection(Block):
    """Adjacent S-parameter blocks as one block: one cascade, one transfer function, one FIR.

    Normally built by :meth:`Link.with_sections <linkelf.blocks.link.Link.with_sections>`, from the blocks a
    link has in a row; it can also stand in a link as it is.

    Parameters
    ----------
    name : str
    blocks : sequence of two-port blocks
        In signal order.
    timebase : TimeBase
        The engine's grid.
    source : TxPort, optional
        None: a Thevenin source matched to the reference.
    load : RxPort, optional
        None: a load matched to the reference, voltage sensed.
    f_hz : array_like, optional
        The grid to work on; default :func:`~linkelf.core.signal.analog.network.section_grid`.
    f_step_hz : float, default 10 MHz
        Largest step when no block is measured (the top is the engine's Nyquist frequency).
    rules : ResponseRules
        How H(f) leaves the grid, and how its tail is cut: the threshold and a length limit in UI, whichever is
        shorter. A run gives the profile's (:func:`linkelf.profiles.design.section_rules`).
    block_len : int, optional
        FFT block of the overlap-save filter, as :class:`~linkelf.blocks.linear.ConvolutionFIR`.
    noise : tuple, default ()
        Passed to the linear view; the process view realizes none of it (the noise of the network is not modelled).
    ports : {2, 4}, optional
        As :func:`network_section`; after building, the value it took.
    wrapped_precursor : {"fold", "keep"}, default "fold"
        ``"fold"``: a precursor that wraps to the record's end is folded onto the first taps before the cut (below). ``"keep"``: the record as the inverse transform gives it, a sheet's channel's (below).

    Attributes
    ----------
    response : NetworkResponse
        The cascade and H(f).
    fir : ConvolutionFIR
        The overlap-save filter of ``impulse`` that the process view runs.
    modes : ModeTransfers or None
        With ``ports=4``, the through and the mode-conversion transfers on the section's grid.
    impulse : linkelf.core.operators.transforms.ImpulseResponse
        The FIR, with the correction and truncation levels of the response step.
    taps : numpy.ndarray
        The FIR the process view runs.
    truncation : SectionTruncation
        How it was cut. A run reports this for each section, and warns when the limit cut.
    dc_null_omitted : bool
        Whether the FIR leaves out a null at DC, see the notes. A read-only result worked out from the response, not a setting.
    input_unit, output_unit : str
        Of the process view: ``"V"`` or ``"A"``.

    Notes
    -----
    Linear view: H(f) as cascaded, and moved by ``rules`` onto any other grid, so a measured block is never
    extended on its own. Process view: a long FIR of H(f) (:func:`~linkelf.core.signal.analog.network.impulse_of_response`) by
    overlap-save, so it differs from the linear view by its truncation, stated in the linear view's note.

    **A precursor that wraps**. The FIR is a circular inverse transform of H(f) to fs / 2. A short, low-loss
    section (a bond wire, a package, a few millimetres of trace) is not small at fs / 2, so its response rings on both sides as
    1 / (pi k) and what would come before time 0 wraps to the record's end; the threshold then found it there and kept the whole
    record (5,312 UI at a 10 MHz step, or the limit's 4,096 UI, which cut the precursor off and its sum from the DC gain), with
    the precursor as echoes thousands of UI late. Where the record wraps, the section now tapers H over the top eighth of the
    band, drops the wrapped precursor and puts its sum and first moment on the first two taps
    (:func:`~linkelf.core.operators.transforms.fold_wrapped_precursor`): the FIR ends with its response (3 to 30 UI on such
    sections), its sum is H(0) but for the tail the threshold drops, and its delay at low frequency is H's. At 16 samples per UI
    and a threshold of 1e-5 its response is within 2e-5 of H up to 1.5 f_b on a lossless line and, on a bond wire of 0.3 nH
    in a 100 ohm differential reference, within 7e-4 up to f_b / 2 and 7e-3 up to 1.5 f_b; the error grows as f^2, with the response's size at
    fs / 2, and falls four times with each doubling of the samples per UI (the function's docstring has the table).
    ``truncation`` reports the fold (``wrapped_samples``, ``wrapped_abs_sum``). Only a precursor is folded: a
    run at the record's end that is longer or larger than the taper's own kernel can leave, or that content late in the record
    (an echo, a spur of a measured file) leaves no clear stretch before, is left where it is with the record as it was
    (``unfolded_samples``), and a run warns where the threshold's cut falls in the record's second half (``late_ui``). A section whose record does not
    wrap has the same taps to the bit. Exact to the last digit a folded section is not: a response that starts at time 0 and is not
    band-limited has no causal FIR on the grid, and the section adds no delay to hold its precursor, since the linear view,
    where the sampler's phase is found, has none.

    **The cut and the DC gain**. A lossy line's response falls as t^-3/2 (the skin effect), so the samples a
    threshold drops are small one by one and not in sum: cut at 1e-3 of the peak, 10 mm of board keeps 0.982 of its DC gain at
    16 samples per UI and 0.976 at 32, and 250 mm 0.943; at 1e-5, 40 mm keeps 0.992. A constant level, and content below
    about 1 / (the FIR's length), read low by that share (``truncation.dc_shortfall``, the dropped samples' signed sum over the
    response's largest gain); the linear view is exact. A run warns above 1 %, :data:`SECTION_DC_LIMIT`. A link that is AC
    coupled after the section is unaffected; a lower threshold or a longer limit keeps more of the response.

    **The DC gain against H(0), and a resonance near the half rate**. ``dc_shortfall`` is a share of the
    response's largest gain, so a section that peaks far above its H(0) reads small there however far its DC gain is off. A
    photodiode's 25 fF and 10 kohm, a bond of 15 pH a leg and a TIA's 20 fF input, at 53.125 GBd and 16 samples per UI, resonate
    at 392 GHz with a gain of 19.9 against an H(0) of 0.990, inside the band's top eighth (372 to 425 GHz), and its response at
    fs / 2 is 2.5 times H(0). Its precursor wraps, but its sum there is -0.250 against the fold's bound of 0.25 of the tapered
    peak, 0.220, so the fold leaves the record as it is (173 samples); the threshold keeps it whole and the limit of 4,096 UI
    cuts it, dropping the wrapped precursor, whose sum is -0.145: the FIR's DC gain is 1.135, 14.6 % over H(0), and
    ``dc_shortfall`` -0.0073, under the limit. The record itself sums to H(0); what is off is a response the grid does not hold.
    At 32 samples per UI the resonance lies under the half rate's eighth, the fold takes the precursor, and the FIR's DC gain
    is H(0) to 3e-7. ``truncation.dc_error`` is the FIR's DC gain less H(0), over |H(0)| (over the response's largest up to the
    symbol rate where |H(0)| is under 1 % of it, a null at DC), and a run warns above :data:`SECTION_DC_LIMIT` in either sign,
    with the cut's part and the rest. ``truncation.half_rate_share`` is the response's largest magnitude over the band's top
    eighth, as the record holds it, over its largest to fs / 2, and ``peak_over_band`` its largest to twice fs / 2 over the
    larger of its largest up to the symbol rate and its value at twice fs / 2: above 1 on a resonance, 1 on a response flat,
    falling or rising to a plateau. A run warns of a resonance near the half rate, ``peak_over_band`` above
    :data:`SECTION_RESONANCE_OVER_BAND` and ``half_rate_share`` above :data:`SECTION_HALF_RATE_LIMIT`, naming the fewest samples
    per UI that hold it (:meth:`half_rate_clearance`; 25 on the section above). A line, a wire, an RC, a board or a shunt
    inductor is not warned of however large it is at fs / 2: the fold holds those within the accuracy above. Of a sweep of 385
    series-L, shunt-C sections from 12 to 64 samples per UI, the fold could not hold 33, each a resonance in or just above the
    top eighth; the half-rate note warns of all 33 and leaves quiet only sections within 1.3e-3 of |H(0)| up to f_b / 2 and 1.2e-2
    up to 1.5 f_b, and the DC note fires on the same 33 and no other. Both notes are for a section that folds, as the two on
    its DC gain and its late content are; the fields are reported for every section, and no tap moves.

    **A sheet's channel is cut as before**. The fold is for the sections of a design's or a hand-built link
    (what :meth:`~linkelf.blocks.link.Link.with_sections` builds, and this class built directly). The channel of a sheet, a
    :class:`~linkelf.blocks.channel.PackagedChannel` (what a sheet lowers or configures into a link, and every crosstalk path
    of it), follows the truncation the annex's method states: its record as the inverse transform gives it, cut at the
    threshold, ``wrapped_precursor="keep"`` by default on that class, so a sheet's figures are to the bit what they were. The
    same networks in a section of this class get the fold; either class takes the other's rule by the parameter. A run gives
    the two notes of this decision (a DC gain left short, content late in the record) and the two of its DC check only for a
    section that folds.

    With ``ports=4`` both views carry the through, ``modes.dd``: a differential waveform in, a differential
    waveform out. The through already holds what went to common mode and came back, so a run sees that. What stays
    in common mode at the load does not reach the path: a receiver here reads only the differential mode, so the
    conversion transfers are results for analysis, in ``modes``, and no waveform carries them.

    A setting of a block is read when the section is built. To change one, build the section again:
    ``dataclasses.replace(section, blocks=...)`` here, or change the block and call ``with_sections`` again.

    **A null at DC.** AC coupling blocks DC: a series capacitor, or a bias-tee inductor to ground, gives H(0) at or near 0 on a
    grid with a DC point. The FIR is the inverse transform of H(f) on that grid, so its window is 1 / (grid step), 100 ns at
    10 MHz. A corner far below the step has a tail far longer than that, and one such bin folds the whole tail into the window,
    as a baseline taken over 100 ns instead of the capacitor's microseconds. So when H(0) is at most 1 % of H at the grid's
    first step, and H(f) is flat to 1 % from that step to its second, the FIR takes the response above DC and H(0) by the
    same rule as a grid with no DC point (``dc_null_omitted``), and a run warns. ``response`` and the linear view stay
    exact. This is worked out per section from its response. Data with no DC point has no H(0) to read and never sets it. A
    corner the window can hold, as a shunt inductor's near the step, is not flat there and keeps its null.

    Not modelled: the noise of the network, anything time-varying in it, a common-mode waveform on the path, a corner
    slower than the window, and crosstalk through the same network (see the module notes).

    **A grid too short.** The FIR needs H(f) on at least three points, and with no point at DC (data that has none, or a null at DC
    left out) eleven under the default rules, whose low-frequency repair of the phase rebuilds the lowest ten points from the one
    above them. A shorter grid is refused with a ``ValueError`` that names the section and the least number of points
    (:func:`~linkelf.core.signal.analog.network.response_too_short`).

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
    >>> line = BoardNetwork("line", 50.0, 100.0, [0.0, 0.0, 0.0], 0.0064 / 2)
    >>> sec = NetworkSection("thru", [line], tb)
    >>> sec.response.unit, sec.views == {"linear", "process"}
    ('V/V', True)
    >>> r = sec.process(Chunk(np.r_[1.0, np.zeros(255)], 0, tb), sec.init_state(tb, None))
    >>> int(np.argmax(r.out.values)), r.out.unit
    (136, 'V')
    """

    name: str
    blocks: tuple
    timebase: TimeBase
    source: TxPort | None = None
    load: RxPort | None = None
    f_hz: np.ndarray | None = None
    f_step_hz: float = 10e6
    rules: ResponseRules = ResponseRules()
    block_len: int | None = None
    noise: tuple = ()
    curve_slot = False                       # a section's blocks list no curve; a curve ends a section
    views = frozenset({"linear", "process"})
    noise_dependent = False
    response: NetworkResponse = field(init=False, repr=False)
    impulse: object = field(init=False, repr=False)
    fir: ConvolutionFIR = field(init=False, repr=False)
    ports: int | None = field(default=None, kw_only=True)
    wrapped_precursor: str = field(default="fold", kw_only=True)

    def __post_init__(self):
        self._refuse_noise()
        self.blocks = tuple(self.blocks)
        self.response = self._respond()
        self.ports = self.response.ports
        first = 1 if self.dc_null_omitted or (self.dc_shelf is not None and self.states_ac_coupling) else 0
        short = response_too_short(self.response.f_hz[first:], self.rules)
        if short:
            left = ", its null at DC left out" if first else ""
            raise ValueError(f"{self.name} ({', '.join(b.name for b in self.blocks)}{left}): {short}")
        # a precursor that wraps to the record's end (a short, low-loss section) is folded before the cut;
        # the channel of a sheet keeps its record (wrapped_precursor="keep")
        if self.wrapped_precursor not in ("fold", "keep"):
            raise ValueError(f'{self.name}: wrapped_precursor is "fold" or "keep", not {self.wrapped_precursor!r}')
        self.impulse = impulse_of_response(self.response.h[first:], self.response.f_hz[first:], self.timebase.dt_s, self.rules,
                                           samples_per_ui=self.timebase.samples_per_ui, wrapped_precursor=self.wrapped_precursor)
        self.fir = ConvolutionFIR(self.name, self.impulse.ir, self.timebase, self.block_len)

    def _respond(self) -> NetworkResponse:
        """The section's cascade and H(f), from which the FIR and the linear view come."""
        return network_section(self.blocks, self.source, self.load, self.f_hz, f_step_hz=self.f_step_hz,
                               f_max_hz=0.5 / self.timebase.dt_s, ports=self.ports)

    @property
    def modes(self) -> ModeTransfers | None:
        return self.response.modes

    @property
    def dc_null_omitted(self) -> bool:
        """Whether the FIR leaves out a null at DC: a read-only result worked out from the response, not a setting."""
        return _dc_null_omitted(self.response.f_hz, self.response.h)

    @property
    def dc_shelf(self) -> float | None:
        """|H(0)| against H at the grid's first step when a response flat from that step ends in a shelf: a corner far below the grid
        step that is not a null. None: there is none. The FIR keeps that bin, and so a false baseline, unless the path states AC coupling,
        whose :class:`~linkelf.blocks.linear.SlowCorner` then holds the shelf."""
        return _dc_shelf(self.response.f_hz, self.response.h)

    @property
    def states_ac_coupling(self) -> bool:
        """Whether a block of the section says, with its values, that it is AC coupled."""
        return any(isinstance(getattr(b, "ac_coupled", None), AcCoupling) for b in self.blocks)

    @property
    def taps(self) -> np.ndarray:
        return self.fir.taps

    @property
    def truncation(self) -> SectionTruncation:
        m, kept = self.timebase.samples_per_ui, self.impulse.ir.size
        isi_sum, isi_rms = _dropped_as_isi(self.impulse.ir, self.impulse.dropped_tail, m)
        record = kept + np.size(self.impulse.dropped_tail if self.impulse.dropped_tail is not None else ()) + self.impulse.wrapped_samples
        cut = self.impulse.threshold_samples
        late = cut / m if self.rules.truncation_threshold > 0 and 2 * cut > record else 0.0
        first = 1 if self.dc_null_omitted or (self.dc_shelf is not None and self.states_ac_coupling) else 0
        scale = float(np.max(np.abs(self.response.h[first:])))                  # the gain the FIR was made of, at its largest
        dropped = self.impulse.dropped_tail
        short = float(np.sum(dropped)) / scale if dropped is not None and np.size(dropped) and scale > 0 else 0.0
        held = self._held()
        h0 = self._dc_reference(held)                                             # the FIR's DC gain against H(0)
        level, norm, _ = self._dc_scales(h0)
        dc_error = float((np.sum(self.taps) - (level if np.real(h0) >= 0 else -level)) / norm) if norm > 0 else 0.0
        share, over_band = _band_reads(*self._read_to(2.0 * held[0][-1], held), held[0][-1], 1.0 / self.timebase.ui_s)[:2]
        return SectionTruncation(kept, kept / m, self.rules.truncation_threshold, self.impulse.threshold_samples / m,
                                 self.rules.truncation_length_ui, kept < self.impulse.threshold_samples,
                                 self.impulse.dropped_energy, self.impulse.truncation_db, isi_sum, isi_rms,
                                 int(self.impulse.wrapped_samples), float(self.impulse.wrapped_abs_sum),
                                 int(self.impulse.unfolded_samples), float(late), short, dc_error, share, over_band)

    def _dc_reference(self, held=None) -> complex:
        """H(0) as :attr:`truncation`'s ``dc_error`` reads the FIR against it: the response's value at its DC
        point; where it has none, or the FIR leaves out a null at DC, the value the section's rules carry it to, the FIR's own
        (``held``, :meth:`_held`'s, if given)."""
        first = 1 if self.dc_null_omitted or (self.dc_shelf is not None and self.states_ac_coupling) else 0
        if first == 0 and self.response.f_hz[0] == 0:
            return complex(self.response.h[0])
        return complex((self._held() if held is None else held)[1][0])

    def _dc_scales(self, h0=None) -> tuple[float, float, float]:
        """``(|H(0)|, what dc_error is a share of, the largest gain)``: |H(0)|, or, where |H(0)| is under 1 % of the response's
        largest up to the symbol rate (a null at DC: a path that blocks DC, a crosstalk path), that largest; a resonance above
        the band does not make H(0) a null. The largest gain is what ``dc_shortfall`` is a share of."""
        first = 1 if self.dc_null_omitted or (self.dc_shelf is not None and self.states_ac_coupling) else 0
        f, a = self.response.f_hz[first:], np.abs(self.response.h[first:])
        band = a[f <= 1.0 / self.timebase.ui_s]
        in_band = float(band.max()) if band.size else float(a.max())
        level = abs(self._dc_reference() if h0 is None else h0)
        return level, (level if level >= _NULL_AT_DC * in_band else in_band), float(a.max())

    def _held(self) -> tuple[np.ndarray, np.ndarray]:
        """H(f) as the FIR's record is made of it: the response (above DC where the FIR leaves out a null there) moved by the
        section's rules onto the record's grid, from DC to half the sample rate at the grid's own step
        (:func:`~linkelf.core.signal.analog.network.impulse_of_response`)."""
        first = 1 if self.dc_null_omitted or (self.dc_shelf is not None and self.states_ac_coupling) else 0
        f, h = self.response.f_hz[first:], self.response.h[first:]
        f_nyquist = 0.5 / self.timebase.dt_s
        grid = np.linspace(0.0, f_nyquist, int(np.floor(f_nyquist / (f[2] - f[1]) + 0.5)) + 1)
        return grid, move_response(h, f, grid, self.rules)

    def _read_to(self, f_top_hz: float, held=None) -> tuple[np.ndarray, np.ndarray]:
        """|H| as the record holds it (:meth:`_held`, or ``held``), and above the half rate to ``f_top_hz`` as
        :meth:`_magnitude_beyond` reads it."""
        f_held, h_held = self._held() if held is None else held
        f_more, a_more = self._magnitude_beyond(float(f_held[-1]), f_top_hz)
        return np.r_[f_held, f_more], np.r_[np.abs(h_held), a_more]

    def _computed(self) -> bool:
        """Whether every piece of the section is computed from its values (no data, no grid given), so its response holds at any
        frequency; and the class's response is the cascade's alone."""
        members = [*self.blocks, *(p for p in (self.source, self.load) if p is not None)]
        return (self.f_hz is None and type(self)._respond is NetworkSection._respond
                and all(getattr(m, "measured_f_hz", None) is None for m in members))

    def _magnitude_beyond(self, f_from_hz: float, f_top_hz: float) -> tuple[np.ndarray, np.ndarray]:
        """|H| above ``f_from_hz`` up to ``f_top_hz``, as a run at a rate that high would hold it: a computed section's pieces at
        those frequencies, on a grid of :data:`_SEARCH_POINTS_PER_HALF_BAUD` points per f_b / 2 (each rate's half lies on it);
        a section from data, the rules' extension of its response, read to ``f_top_hz``."""
        step = 0.5 / self.timebase.ui_s / _SEARCH_POINTS_PER_HALF_BAUD
        f = np.arange(int(np.floor(f_from_hz / step)) + 1, int(np.round(f_top_hz / step)) + 1) * step
        if not f.size:
            return f, f
        if self._computed():
            h = network_section(self.blocks, self.source, self.load, f, ports=self.ports).h
            return f, np.abs(h)
        first = 1 if self.dc_null_omitted or (self.dc_shelf is not None and self.states_ac_coupling) else 0
        f_in, a_in = self.response.f_hz[first:], np.abs(self.response.h[first:])
        a = interp_magnitude(f_in, a_in, f, self.rules.log_domain, self.rules.dc_mag, self.rules.hf_mag)
        if self.rules.zero_pad_span_hz is not None:
            a = np.abs(taper_and_pad(a, f, f_in[-1], self.rules.zero_pad_span_hz))
        return f, a

    def half_rate_clearance(self, limit: float = SECTION_HALF_RATE_LIMIT, *, up_to: int = SECTION_HALF_RATE_SEARCH) -> int | None:
        """The fewest samples per UI, from the section's own, at which a run of it is quiet near the half rate.

        The reading of :attr:`truncation`'s ``half_rate_share`` and ``peak_over_band`` at each rate: a run warns where the
        response's largest gain is a resonance above the signal's band (``peak_over_band`` above
        :data:`SECTION_RESONANCE_OVER_BAND`) and the band's top eighth to half the sample rate reaches more than ``limit`` of
        it. A section computed from its values is read at each rate's frequencies; one from data, by its rules' extension above
        its data, read to the top of the search.

        Parameters
        ----------
        limit : float, default :data:`SECTION_HALF_RATE_LIMIT`
        up_to : int, default :data:`SECTION_HALF_RATE_SEARCH`
            The most samples per UI searched.

        Returns
        -------
        int or None
            The section's own samples per UI where it is quiet already; None where no rate up to ``up_to`` clears it (a
            response that does not fall from its resonance).
        """
        m, f_b = int(self.timebase.samples_per_ui), 1.0 / self.timebase.ui_s
        t = self.truncation
        if not (t.half_rate_share > limit and t.peak_over_band > SECTION_RESONANCE_OVER_BAND):
            return m
        rates = np.arange(m + 1, int(up_to) + 1)
        if not rates.size:
            return None
        f, a = self._read_to(float(rates[-1]) * f_b)
        for r in rates:
            share, over_band = _band_reads(f, a, float(r) * f_b / 2, f_b)[:2]
            if not (share > limit and over_band > SECTION_RESONANCE_OVER_BAND):
                return int(r)
        return None

    @property
    def input_unit(self) -> str:
        return self.response.unit.split("/")[1]

    @property
    def output_unit(self) -> str:
        return self.response.unit.split("/")[0]

    @property
    def input_domain(self) -> str:
        """Its source's unit: what a link checks the block before it against."""
        return self.input_unit

    @property
    def output_domain(self) -> str:
        """Its load's unit."""
        return self.output_unit

    def no_through(self) -> str:
        return "" if self.input_unit == self.output_unit else f"it turns {self.input_unit} into {self.output_unit}"

    def stages(self) -> tuple:
        return (Filter("section", self.forward, form=tuple(self.blocks), h=self._h),)

    def _linear(self, f_hz) -> LinearView:
        f_hz = np.asarray(f_hz, dtype=float)
        r = self.response
        h = r.h if np.array_equal(f_hz, r.f_hz) else move_response(r.h, r.f_hz, f_hz, self.rules)
        return LinearView(f_hz=f_hz, h=h, noise=self.noise,
                          note=(f"{r.unit}; cascade of {[b.name for b in self.blocks]} on {r.f_hz.size} frequencies; the "
                                f"process view is its FIR of {self.taps.size} taps, tail dropped at "
                                f"{self.impulse.truncation_db:.1f} dB, causality off by "
                                f"{self.impulse.causality_correction_db:.1f} dB"
                                f"{'; ' + _DC_NULL_NOTE if self.dc_null_omitted else ''}"))

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        return self.fir.init_state(timebase, rng)

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.unit != self.input_unit:
            raise ValueError(f"{self.name} takes unit {self.input_unit!r}, its source's, not {chunk.unit!r}")
        r = self.fir.forward(chunk, state, settings)
        return dataclasses.replace(r, out=dataclasses.replace(r.out, unit=self.output_unit))
