"""S-parameter blocks: what a link's passive structure is made of, and how it joins a section.

Reflections belong to a network, not to a block, so these blocks have no transfer function of their own. Each
offers a two-port view (:class:`~linkelf.blocks.base.TwoPort`), or a one-port view at the end of a network
(:class:`~linkelf.blocks.base.OnePort`). With ``ports=4`` a block also offers a four-port view
(:class:`~linkelf.blocks.base.FourPort`).

- :class:`S2pNetwork`, :class:`S4pNetwork`: S-parameters already in memory;
- :class:`TouchstoneNetwork`: a measured file, through :func:`~linkelf.io.touchstone.mixed_mode`;
- :class:`PackageNetwork`, :class:`BoardNetwork`: :func:`~linkelf.core.signal.analog.channel.package_chain_s2p` and
  :func:`~linkelf.core.signal.analog.channel.board_s2p`, with their parameters as block settings;
- :class:`SeriesImpedance`, :class:`ShuntAdmittance`: a passive part with any Z(f) or Y(f), and the helpers
  :func:`series_r`, :func:`series_l`, :func:`series_c`, :func:`shunt_r`, :func:`shunt_l`, :func:`shunt_c`, :func:`ac_cap`;
- :class:`TxPort`, :class:`RxPort`: a Tx output and a receiver input, each from R and C or a file.

:func:`network_section` turns such blocks and their terminations into one transfer function, and
:class:`NetworkSection` is the same as a block, with the linear and process views. A link finds its sections
by itself: adjacent blocks with a two-port view form one, and a block without one ends it
(:meth:`Link.with_sections <linkelf.blocks.link.Link.with_sections>`). A block that can be built from a
measurement takes ``sparams=`` (:class:`SparamsOption`) and then joins the section like any other two-port.

**What a "port" counts here.** A two-port block has one differential port on each side, which is physically four
pins: the name counts differential ports. Its view is one pair per side in differential mode only: the reference
is 2 ``z0_ohm``, an impedance is differential, a current is the loop current of the pair, and ``r_ohm`` and
``c_f`` of a port are per leg, as 802.3's R_d and C_d.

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
import warnings
from collections.abc import Mapping
from dataclasses import dataclass, field
from numbers import Real
from pathlib import Path
from typing import NamedTuple

import numpy as np

from linkelf.core.signal.analog.channel import (board_s2p, package_chain_s2p, reverse_mixed, reverse_s2p,
                                                termination_reflection, voltage_transfer, voltage_transfer_mixed)
from linkelf.core.signal.analog.filters import gaussian_response
from linkelf.core.signal.analog.network import (ResponseRules, cascade_mixed_network, cascade_network,
                                                impedance_of_mixed_reflection, impedance_of_reflection,
                                                impulse_of_response, interp_measured, move_response,
                                                parallel_rlc_admittance, rc_impedance, response_too_short, section_grid,
                                                series_rlc_impedance)
from linkelf.core.signal.analog.sparams import (MixedS4p, S2p, decoupled_mixed, mixed_s4p, mode_matrix,
                                                series_impedance_s2p, shunt_admittance_s2p, through_mixed, through_s2p)
from linkelf.core.analysis.tdr import one_port_renormalized
from linkelf.core.types import Chunk, Response, SettingUpdate, TimeBase
from linkelf.blocks.base import Block, Knob, LinearView, ProcessResult
from linkelf.blocks.linear import AcCoupling, ConvolutionFIR
from linkelf.blocks.stages import Filter
from linkelf.io.com_channels import read_channel_sparameters
from linkelf.io.touchstone import (limit_frequency_range, mixed_mode, port_order_doubt, port_order_given, read_touchstone,
                                   renormalize, reorder_ports, resolve_port_order)

__all__ = ["Network", "S2pNetwork", "S4pNetwork", "TouchstoneNetwork", "PackageNetwork", "BoardNetwork", "NetworkGroup",
           "SeriesImpedance", "ShuntAdmittance", "series_r", "series_l", "series_c", "shunt_r", "shunt_l", "shunt_c", "ac_cap",
           "GaussianEdge", "TxPort", "RxPort", "SparamsOption", "SectionTruncation",
           "ModeTransfers", "NetworkResponse", "network_section", "NetworkSection"]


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


def _two_port_file(name, path, z0_ohm, f_max_hz, s2p_as, port_order) -> tuple[np.ndarray, S2p, np.ndarray]:
    """(f_hz, S, order used) of a ``.s2p`` file whose two ports are the two sides of the block."""
    if s2p_as not in ("differential", "single_ended"):
        raise ValueError(f'{name}: s2p_as must be "differential" or "single_ended", not {s2p_as!r}')
    t = read_touchstone(path)
    z_ref = 2 * z0_ohm if s2p_as == "differential" else z0_ohm
    s = t.s
    if t.z_ref_ohm != z_ref:
        warnings.warn(f"{name}: {Path(path).name} is in {t.z_ref_ohm:g} ohm and is read as {s2p_as}, so it is "
                      f"renormalized to {z_ref:g} ohm. If the file's header is wrong, this changes the data",
                      stacklevel=3)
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
                      stacklevel=3)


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
    UserWarning
        A ``.s2p`` file whose reference is not the one ``s2p_as`` reads it in (2 ``z0_ohm`` differential, ``z0_ohm`` single
        ended): its data are renormalized to that one, which changes them if the file's header is wrong. A ``port_order``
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


@dataclass
class PackageNetwork(Network):
    """A package: :func:`~linkelf.core.signal.analog.channel.package_chain_s2p`, with its parameters as block settings.

    Parameters
    ----------
    name : str
    length_mm, z_pkg_ohm : float or array_like
        Trace length and differential trace impedance, per segment, die side first.
    gamma_coeffs_per_mm : array_like
        ``[gamma_0, a_1, a_2]``, see :func:`~linkelf.core.signal.analog.sparams.line_propagation_per_mm`.
    tau_ns_per_mm : float
        Trace delay.
    c_pad_f, c_ball_f, l_comp_h, c_bump_f : float or array_like, default 0
        Per segment: pad and ball shunt capacitance, series inductance and bump capacitance.
    z0_ohm : float, default 50
        Single-ended reference.
    flip : bool, default False
        False: the die is on port 1, as a Tx package in signal order. True: the die is on port 2, as an Rx
        package in signal order.
    ports : {2, 4}, default 2
        4: adds the four-port view, see the notes.
    z_cm_ohm : float or array_like, optional
        Common-mode impedance of the trace, per segment, in the four-port view. It is the impedance of the two legs
        in parallel, Z_even / 2 of the pair. Default: ``z_pkg_ohm``, see the notes.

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

    Examples
    --------
    >>> p = PackageNetwork("pkg", 12.0, 95.0, [0.0, 1e-3, 1e-4], 0.006, c_pad_f=120e-15, c_ball_f=80e-15)
    >>> s = p.two_port(np.array([0.0, 10e9]))
    >>> round(float(abs(s.s21[0])), 12), bool(abs(s.s21[1]) < 1)
    (1.0, True)
    """

    name: str
    length_mm: object
    z_pkg_ohm: object
    gamma_coeffs_per_mm: object
    tau_ns_per_mm: float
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
    measured_f_hz: None = field(default=None, init=False)
    ports: int = field(default=2, kw_only=True)
    z_cm_ohm: object = field(default=None, kw_only=True)

    def __post_init__(self):
        _four_port_ready(self)

    def _chain(self, f_hz, z_c, common_mode=False) -> S2p:
        s = package_chain_s2p(np.asarray(f_hz, dtype=float), self.length_mm, self.c_pad_f, self.c_ball_f, z_c,
                              self.z0_ohm, self.gamma_coeffs_per_mm, self.tau_ns_per_mm, self.l_comp_h, self.c_bump_f,
                              common_mode=common_mode)
        return _oriented(s, self.flip)

    def _two_port(self, f_hz) -> S2p:
        return self._chain(f_hz, self.z_pkg_ohm)

    def _four_port(self, f_hz) -> MixedS4p:
        if self.ports != 4:
            raise _no_four_port(self)
        z_c = self.z_pkg_ohm if self.z_cm_ohm is None else self.z_cm_ohm
        return decoupled_mixed(self.two_port(f_hz), self._chain(f_hz, z_c, common_mode=True))


@dataclass
class BoardNetwork(Network):
    """A board trace: :func:`~linkelf.core.signal.analog.channel.board_s2p`, with its parameters as block settings.

    Parameters
    ----------
    name : str
    length_mm : float
        Trace length; 0 leaves the line out.
    z_c_ohm : float
        Differential trace impedance.
    gamma_coeffs_per_mm : array_like
        ``[gamma_0, a_1, a_2]``, see :func:`~linkelf.core.signal.analog.sparams.line_propagation_per_mm`.
    tau_ns_per_mm : float
        Trace delay.
    c_near_f, c_far_f : float, default 0
        Shunt capacitance at the line's two ends (802.3 C_0 at the device, C_1 at the connector).
    z0_ohm : float, default 50
        Single-ended reference.
    flip : bool, default False
        False: port 1 is the device side, as a Tx board in signal order. True: as an Rx board in signal order.
    ports : {2, 4}, default 2
        4: adds the four-port view, see the notes.
    z_cm_ohm : float, optional
        Common-mode impedance of the trace in the four-port view, as in :class:`PackageNetwork`. Default:
        ``z_c_ohm``.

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
    """

    name: str
    length_mm: float
    z_c_ohm: float
    gamma_coeffs_per_mm: object
    tau_ns_per_mm: float
    c_near_f: float = 0.0
    c_far_f: float = 0.0
    z0_ohm: float = 50.0
    flip: bool = False
    noise: tuple = ()
    views = frozenset({"two_port"})
    noise_dependent = False
    KNOBS = (Knob("length_mm", "value", "mm"),)
    measured_f_hz: None = field(default=None, init=False)
    ports: int = field(default=2, kw_only=True)
    z_cm_ohm: float | None = field(default=None, kw_only=True)

    def __post_init__(self):
        _four_port_ready(self)

    def _trace(self, f_hz, z_c, common_mode=False) -> S2p:
        s = board_s2p(np.asarray(f_hz, dtype=float), self.length_mm, self.c_near_f, self.c_far_f, z_c, self.z0_ohm,
                      self.gamma_coeffs_per_mm, self.tau_ns_per_mm, common_mode=common_mode)
        return _oriented(s, self.flip)

    def _two_port(self, f_hz) -> S2p:
        return self._trace(f_hz, self.z_c_ohm)

    def _four_port(self, f_hz) -> MixedS4p:
        if self.ports != 4:
            raise _no_four_port(self)
        z_c = self.z_c_ohm if self.z_cm_ohm is None else self.z_cm_ohm
        return decoupled_mixed(self.two_port(f_hz), self._trace(f_hz, z_c, common_mode=True))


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


def _scaled(x, k) -> np.ndarray:
    """``k`` times a complex array, by parts: a complex product would give an infinite value a NaN."""
    return k * x.real + 1j * (k * x.imag)


@dataclass
class _Lumped(Network):
    """What a series part and a shunt part share: numbers or a table, per pair or per leg, and the common mode."""

    name: str
    r_ohm: float
    l_h: float
    c_f: float
    table: Response | None = None
    z0_ohm: float = 50.0
    per_leg: bool = False
    ports: int = field(default=2, kw_only=True)
    views = frozenset({"two_port"})
    KNOBS = (Knob("r_ohm", "value", "ohm"), Knob("l_h", "value", "H"), Knob("c_f", "value", "F"))

    def __post_init__(self):
        _four_port_ready(self)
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
        """None for R, L and C, which take any grid; a table's grid, past which there is no value."""
        return None if self.bypass or self.table is None else np.asarray(self.table.f_hz, dtype=float)

    def knobs(self):
        """R, L and C and ``bypass``; a table holds no number to set, so only ``bypass``."""
        return {n: k for n, k in super().knobs().items() if self.table is None or n == "bypass"}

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
        Single-ended reference.
    per_leg : bool, default False
        False: Z is what the differential mode sees, half of it on each leg. True: Z is one part on each leg, so the
        differential mode sees 2 Z.
    ports : {2, 4}, default 2
        4: adds the four-port view.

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
        return series_impedance_s2p(self.impedance(f_hz), 2 * self.z0_ohm)

    def _four_port(self, f_hz) -> MixedS4p:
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
        Single-ended reference.
    per_leg : bool, default False
        False: Y is one part between the two legs, which is what the differential mode sees. True: Y is one part from
        each leg to ground, so the differential mode sees Y / 2.
    ports : {2, 4}, default 2
        4: adds the four-port view.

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
        return shunt_admittance_s2p(self.admittance(f_hz), 2 * self.z0_ohm)

    def _four_port(self, f_hz) -> MixedS4p:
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


def _read_end(name, path, z0_ohm, f_max_hz, port_order):
    """(f_hz, Gamma, Gamma in both modes or None, order used) of a termination's file, in the references of the
    section: Gamma in 2 ``z0_ohm``, and the common mode in ``z0_ohm`` / 2."""
    if Path(path).suffix.lower() == ".s1p":                            # already one differential port
        if port_order_given(port_order):
            raise ValueError(f"{name}: a .s1p file is one port, so it takes no port_order")
        t = read_touchstone(path)
        s, f_hz, _ = limit_frequency_range(t.s[:, 0, 0], t.f_hz, f_max_hz)
        return f_hz, one_port_renormalized(s, t.z_ref_ohm, 2 * z0_ohm), None, (0,)
    t = read_touchstone(path, z0_ohm)                                  # a pair: its differential reflection
    n = t.s.shape[-1]
    if not port_order_given(port_order):
        if n != 2:
            raise ValueError(f"{name}: a termination reads a .s1p (one differential port), a .s2p (one pair), or a "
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
    _modes: np.ndarray | None = field(init=False, default=None, repr=False)

    def __post_init__(self):
        if (self.r_ohm is None) == (self.path is None):
            raise ValueError(f"{self.name}: give r_ohm (and c_f), or a file in path")
        common_mode_declared = self.r_cm_ohm is not None or self.c_cm_f is not None
        if self.path is not None:
            if self.c_f:
                raise ValueError(f"{self.name}: a file already holds the capacitance; c_f goes with r_ohm")
            if common_mode_declared:
                raise ValueError(f"{self.name}: r_cm_ohm and c_cm_f go with r_ohm: a file holds its own common mode")
            f_hz, gamma, self._modes, self.port_order_used = _read_end(self.name, self.path, self.z0_ohm, self.f_max_hz,
                                                                       self.port_order)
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

    @property
    def has_modes(self) -> bool:
        """Whether this end can say what it does in both modes: all can but a ``.s1p`` file."""
        return self.path is None or self._modes is not None

    @property
    def measured_f_hz(self) -> np.ndarray | None:
        return None if self.measured is None else self.measured[0]

    def reflection(self, f_hz) -> np.ndarray:
        """Gamma(f) in the differential reference 2 ``z0_ohm``: 93A-17 with the termination's impedance."""
        f_hz = np.asarray(f_hz, dtype=float)
        if self.measured is not None:
            f_in, gamma = self.measured
            return gamma if np.array_equal(f_hz, f_in) else interp_measured(gamma, f_in, f_hz)
        if self.c_f == 0:
            return np.full(f_hz.shape, termination_reflection(self.r_ohm, self.z0_ohm))
        return termination_reflection(rc_impedance(f_hz, self.r_ohm, self.c_f), self.z0_ohm)

    def impedance(self, f_hz) -> np.ndarray:
        """The differential impedance the termination stands for, 2 (R parallel C) from its per-leg values."""
        f_hz = np.asarray(f_hz, dtype=float)
        if self.measured is not None:
            return impedance_of_reflection(self.reflection(f_hz), 2 * self.z0_ohm)
        return 2 * rc_impedance(f_hz, self.r_ohm, self.c_f)

    def _common_admittance(self, f_hz) -> np.ndarray:
        return 1 / self._r_common + 2j * np.pi * f_hz * self._c_common

    def reflection_modes(self, f_hz) -> np.ndarray:
        """Gamma(f) in both modes, (n_freq, 2, 2), rows the reflected mode and columns the incident one, differential
        first, in the references 2 ``z0_ohm`` and ``z0_ohm`` / 2."""
        f_hz = np.asarray(f_hz, dtype=float)
        if not self.has_modes:
            raise ValueError(f"{self.name}: a .s1p file is one differential port, with no common mode: give a .s2p of "
                             "the pair, or R and C")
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
        if self.path is not None:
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
        Instead of ``r_ohm`` and ``c_f``: a ``.s1p`` file (one differential port), a ``.s2p`` file (one pair), or a
        larger file with a ``port_order``.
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
        The driver's transition, in the section's one transfer function. A waveform that already has its edge needs none
        (:class:`~linkelf.blocks.transmitter.PamTransmitter` ``edge``). Thevenin only.

    Notes
    -----
    This is a termination view of the driver's output, not new physics: the driver stays what it is, and this
    block says what impedance the network sees and how the driver's waveform becomes a wave.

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
        Instead of ``r_ohm`` and ``c_f``: a ``.s1p`` file (one differential port), a ``.s2p`` file (one pair), or a
        larger file with a ``port_order``.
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

    Notes
    -----
    This is a termination view of the receiver's input, not new physics: the receiver stays what it is, and this
    block says what impedance the network sees and what the receiver reads.

    A current is the voltage across the input divided by the impedance of the input at each frequency, so with
    a C it is the current into R and C together. A current through R alone is that R as the port and C as a
    shunt in a two-port block in front of it.

    In a 4-port section the same holds per mode, as at :class:`TxPort`. A current is then I_d = (I+ - I-) / 2 in the
    differential mode and I_c = I+ + I- in the common mode.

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


def _measured_block(name, sparams, ports, port_order):
    """A measurement as a block: a path, or anything with a two-port view."""
    if not hasattr(sparams, "two_port"):
        return TouchstoneNetwork(name, sparams, port_order=port_order, ports=2 if ports is None else ports)
    if ports == 4 and "four_port" not in sparams.views:
        raise ValueError(f"{name}: ports=4 asks for both modes, and {sparams.name!r} has only the differential part")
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


def _four_port_response(blocks, source, load, f_hz, unit) -> NetworkResponse:
    """The section in both modes: one cascade, one conversion, the matrix form of what the two-port path does."""
    s = cascade_mixed_network([b.four_port(f_hz) for b in blocks], f_hz.size)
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
    s = cascade_network([b.two_port(f_hz) for b in blocks], f_hz.size)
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
    is kept, ``-inf`` when nothing is dropped."""

    taps: int
    length_ui: float
    threshold: float
    threshold_length_ui: float
    limit_ui: float | None
    limit_cut: bool
    dropped_energy: float
    dropped_db: float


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

    def __post_init__(self):
        self.blocks = tuple(self.blocks)
        self.response = self._respond()
        self.ports = self.response.ports
        first = 1 if self.dc_null_omitted or (self.dc_shelf is not None and self.states_ac_coupling) else 0
        short = response_too_short(self.response.f_hz[first:], self.rules)
        if short:
            left = ", its null at DC left out" if first else ""
            raise ValueError(f"{self.name} ({', '.join(b.name for b in self.blocks)}{left}): {short}")
        self.impulse = impulse_of_response(self.response.h[first:], self.response.f_hz[first:], self.timebase.dt_s, self.rules,
                                           samples_per_ui=self.timebase.samples_per_ui)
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
        return SectionTruncation(kept, kept / m, self.rules.truncation_threshold, self.impulse.threshold_samples / m,
                                 self.rules.truncation_length_ui, kept < self.impulse.threshold_samples,
                                 self.impulse.dropped_energy, self.impulse.truncation_db)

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
