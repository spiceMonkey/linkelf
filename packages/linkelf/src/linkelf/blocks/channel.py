"""The channel: what a user calls one, as a class of its own.

A channel holds :class:`~linkelf.blocks.network.Network` blocks and is not one itself, because it is several paths at
once: the through path and its crosstalk paths. Placed in a link, it gives the through path and one
:class:`~linkelf.blocks.link.AggressorPath` per crosstalk network, each with its own transmitter
(:meth:`Channel.add_crosstalk`): the channel holds the crosstalk data, and the link holds the paths.

:class:`PackagedChannel` is the channel of IEEE 802.3 Annex 93A: a measured channel with its boards and packages, closed by the die
terminations, as one network section per path. Each path is cascaded by itself: crosstalk through one
network, a file with more than one pair per side, is not modelled.
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass, field
from typing import Literal, NamedTuple

import numpy as np

from linkelf.core.signal.dsp.taps import tx_ffe_response
from linkelf.core.operators.filters import bessel_thomson_zpk, butterworth_zpk, tukey_response, zpk_response
from linkelf.core.signal.analog.network import ResponseRules
from linkelf.core.types import TimeBase
from linkelf.blocks.base import Knob
from linkelf.blocks.network import ModeTransfers, NetworkGroup, NetworkResponse, NetworkSection, PackageNetwork

__all__ = ["Channel", "Crosstalk", "RxFilter", "PackagedChannel"]


class Crosstalk(NamedTuple):
    """One crosstalk path: its networks in signal order, and how it couples."""

    networks: tuple
    kind: Literal["fext", "next"] = "fext"


@dataclass
class Channel:
    """A through path and its crosstalk paths.

    Parameters
    ----------
    name : str
    through : tuple of Network
        The through path's networks, in signal order.
    crosstalk : tuple of Crosstalk, default ()

    Examples
    --------
    >>> from linkelf.blocks import BoardNetwork, Link, PamTransmitter
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
    >>> line = lambda n: BoardNetwork(n, 10.0, 100.0, [0.0, 0.0, 0.0], 0.006)
    >>> ch = Channel("ch", (line("thru"),), (Crosstalk((line("xt"),), "next"),))
    >>> link = Link.chain(PamTransmitter("tx", tb), *ch.through_blocks())
    >>> a = ch.add_crosstalk(link, lambda i, kind: [PamTransmitter(f"tx_{i}", tb)], "thru").aggressors[0]
    >>> a.name, a.blocks, a.join_before, a.kind
    ('next_1', ('tx_1', 'xt'), 'thru', 'next')
    """

    name: str
    through: tuple
    crosstalk: tuple = ()

    def through_blocks(self) -> list:
        """What goes on a link's through path."""
        return list(self.through)

    def crosstalk_blocks(self, i: int) -> list:
        """What goes on crosstalk path ``i``, counted from 1, after its transmitter."""
        return list(self.crosstalk[i - 1].networks)

    def add_crosstalk(self, link, lead, join_before: str):
        """Put each crosstalk path on ``link``.

        Parameters
        ----------
        link : Link
            Changed in place, as :meth:`Link.add_aggressor <linkelf.blocks.link.Link.add_aggressor>` does.
        lead : callable
            ``lead(i, kind)``, the blocks ahead of path ``i``'s network: its transmitter, and a delay if it has one.
        join_before : str
            The block of the through path whose input takes every path's sum.

        Returns
        -------
        Link
            ``link``, with the paths named ``"<kind>_<i>"``.
        """
        for i, path in enumerate(self.crosstalk, start=1):
            link.add_aggressor(f"{path.kind}_{i}", [*lead(i, path.kind), *self.crosstalk_blocks(i)], join_before, path.kind)
        return link


@dataclass(frozen=True)
class RxFilter:
    """The receiver's filter H_r: settings of the filters of IEEE 802.3 Annex 93A, read at one frequency grid.

    It is not a block on a path. :class:`PackagedChannel` holds it and takes its response into the one FIR of each path, as
    Annex 93A takes H_r into the channel's transfer function. Two FIRs in a row would be truncated one by one.

    Parameters
    ----------
    butterworth_hz : float, optional
        Corner of the fourth-order Butterworth filter, Eq. (93A-20). None: not used.
    bessel_hz : float, optional
        3 dB frequency of the Bessel-Thomson filter. None: not used.
    bessel_order : int, default 4
    rc_start_hz, rc_end_hz : float, optional
        The raised-cosine band limit, from unity at the first to zero at the second. None: not used.

    Examples
    --------
    >>> RxFilter().response([1e9, 2e9]).tolist()
    [1.0, 1.0]
    >>> h = RxFilter(butterworth_hz=40e9).response([0.0, 40e9])
    >>> round(float(abs(h[0])), 12), round(float(abs(h[1])), 6)
    (1.0, 0.707107)
    """

    butterworth_hz: float | None = None
    bessel_hz: float | None = None
    bessel_order: int = 4
    rc_start_hz: float | None = None
    rc_end_hz: float | None = None

    def response(self, f_hz) -> np.ndarray:
        """H_r on ``f_hz``."""
        f_hz = np.asarray(f_hz, dtype=float)
        one = np.ones(f_hz.size)
        butterworth = one if self.butterworth_hz is None else zpk_response(f_hz, butterworth_zpk(self.butterworth_hz, 4))
        bessel = one if self.bessel_hz is None else zpk_response(f_hz, bessel_thomson_zpk(self.bessel_hz, self.bessel_order))
        cosine = one if self.rc_start_hz is None else tukey_response(f_hz, self.rc_start_hz, self.rc_end_hz)
        return butterworth * bessel * cosine


@dataclass
class PackagedChannel(NetworkSection, Channel):
    """The channel of IEEE 802.3 Annex 93A: a file, its boards and its packages, closed by the die terminations.

    The block is the through path's section, and each crosstalk path is another of the same class
    (:meth:`crosstalk_blocks`). Cascading comes first and converts once. The boards cascade onto the file
    as one group and the packages onto that, so the grouping is the one Annex 93A's assembly has, which makes the result
    bit for bit that assembly's where the star product's round-off would otherwise differ.

    :func:`~linkelf.system.reference.reference_link` builds one from a sheet.

    Parameters
    ----------
    name : str
    through : tuple of Network
        In signal order: usually the Tx package, a :class:`~linkelf.blocks.network.NetworkGroup` of the boards and the
        file, and the Rx package with ``flip=True``.
    crosstalk : tuple of Crosstalk, default ()
        The same, for each crosstalk path.
    source : TxPort, optional
        The Tx die termination, and with :attr:`~linkelf.blocks.network.TxPort.edge` the transition H_t.
    load : RxPort, optional
        The Rx die termination.
    rules : ResponseRules
        How H(f) leaves its grid. Its two truncation fields are replaced by the knobs below.
    timebase : TimeBase
    kind : {"thru", "fext", "next"}, default "thru"
        Which path this is, which says which package lengths it takes.
    package_case : int, default 0
        Which row of ``package_lengths_mm``, 0-based. A knob: another value cascades the section again from the same blocks,
        so the file is not read again. A crosstalk path is a block of its own, with the same knob.
    package_lengths_mm : dict, optional
        ``{"thru": rows, "fext": rows, "next": rows, "rx": rows}``, each one row per package case and one column per
        package segment. The first three are the Tx package of each kind of path, and ``"rx"`` every path's Rx package.
        None: each :class:`~linkelf.blocks.network.PackageNetwork` keeps its ``length_mm``.
    rx_filter : RxFilter, optional
        H_r, in the path's one FIR.
    tx_ffe_presets : array_like, optional
        One row of Tx FFE taps per package case: a preset of the package, on top of H_r, as the channel sees it.
    f_baud_hz : float, optional
        The rate those taps run at. Default: 1 / UI.
    truncation_threshold, truncation_length_ui : float
        The section's truncation, as in :class:`~linkelf.core.signal.analog.network.ResponseRules`.
    ports : {2, 4}, optional
        As :class:`~linkelf.blocks.network.NetworkSection`, from the blocks given.
    wrapped_precursor : {"keep", "fold"}, default "keep"
        As :class:`~linkelf.blocks.network.NetworkSection`'s, with the other default: a sheet's channel
        follows the truncation the annex's method states, its record as the inverse transform gives it, cut at the threshold,
        so a sheet's figures stay to the bit; a section of a design's or a hand-built link folds a precursor that wraps.
        ``"fold"`` asks for that here.

    Attributes
    ----------
    blocks : tuple of Network
        ``through`` at the package case: what the section cascades, set when the block is built (not a parameter).
    response, impulse, taps, truncation, modes, fir
        As :class:`~linkelf.blocks.network.NetworkSection`, with H_r and the preset in H(f). ``response.s`` is the cascade.

    Notes
    -----
    A process view of H_r apart from the section would be a second FIR, cut by its own threshold, and the path would no
    longer be the transfer function of Annex 93A. So H_r is a factor of this block's H(f), and the receiver's filter is not on
    the path a second time.

    The amplitudes A_v, A_fe and A_ne are the transmitters' (``amplitude_v``), not the channel's.

    Not modelled: crosstalk through one network, the common-mode waveform on the path, and a Tx FFE preset's own noise. A
    calibration path is not a crosstalk path, so it is not here: it is a declared noise.

    Examples
    --------
    >>> from linkelf.blocks import BoardNetwork, RxPort, TxPort
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
    >>> pkg = PackageNetwork("tx_package", 12.0, 95.0, [0.0, 1e-3, 1e-4], 0.006)
    >>> line = BoardNetwork("line", 100.0, 100.0, [0.0, 1e-3, 1e-4], 0.006)
    >>> lengths = {"thru": np.array([[5.0], [30.0]]), "rx": np.array([[5.0], [30.0]])}
    >>> ch = PackagedChannel("channel", (pkg, line), source=TxPort("tx_die", r_ohm=50.0), load=RxPort("rx_die", r_ohm=50.0), timebase=tb,
    ...                 f_hz=np.linspace(0.0, 100e9, 501), package_lengths_mm=lengths, rx_filter=RxFilter(butterworth_hz=40e9))
    >>> ch.through[0].length_mm.tolist(), ch.with_settings(package_case=1).through[0].length_mm.tolist()
    ([5.0], [30.0])
    >>> bool(abs(ch.linear([26e9]).h[0]) > abs(ch.with_settings(package_case=1).linear([26e9]).h[0]))
    True
    """

    blocks: tuple = field(init=False, repr=False)
    timebase: TimeBase = field(default=None, kw_only=True)
    kind: str = field(default="thru", kw_only=True)
    package_case: int = field(default=0, kw_only=True)
    package_lengths_mm: dict | None = field(default=None, kw_only=True, repr=False)
    rx_filter: RxFilter | None = field(default=None, kw_only=True)
    tx_ffe_presets: np.ndarray | None = field(default=None, kw_only=True, repr=False)
    f_baud_hz: float | None = field(default=None, kw_only=True)
    truncation_threshold: float = field(default=ResponseRules().truncation_threshold, kw_only=True)
    truncation_length_ui: float | None = field(default=None, kw_only=True)
    wrapped_precursor: str = field(default="keep", kw_only=True)      # a sheet's channel keeps its record
    KNOBS = (Knob("package_case", "index"), Knob("truncation_threshold", "value"), Knob("truncation_length_ui", "value", "UI"))

    def __post_init__(self):
        if self.timebase is None:
            raise ValueError(f"{self.name}: give a timebase")
        if self.kind not in ("thru", "fext", "next"):
            raise ValueError(f'{self.name}: kind must be "thru", "fext" or "next", not {self.kind!r}')
        self.through = self._at_case(self.through, self.kind)
        self.crosstalk = tuple(Crosstalk(self._at_case(c.networks, c.kind), c.kind) for c in self.crosstalk)
        self.blocks = self.through
        self.rules = self.rules._replace(truncation_threshold=self.truncation_threshold,
                                         truncation_length_ui=self.truncation_length_ui)
        super().__post_init__()

    def _row(self, table: str) -> np.ndarray:
        rows = np.atleast_2d(np.asarray(self.package_lengths_mm[table], dtype=float))
        if not 0 <= self.package_case < rows.shape[0]:
            raise ValueError(f"{self.name}: package case {self.package_case} is outside 0 .. {rows.shape[0] - 1}")
        return rows[self.package_case]

    def _at_case(self, networks, kind: str) -> tuple:
        """The networks of a path with the lengths of this package case."""
        if self.package_lengths_mm is None:
            return tuple(networks)
        return tuple(dataclasses.replace(n, length_mm=self._row("rx" if n.flip else kind)) if isinstance(n, PackageNetwork) else n
                     for n in networks)

    def _on_top(self, f_hz) -> np.ndarray:
        """What sits on the section's H(f): H_r and a package's Tx FFE preset."""
        h_r = np.ones(f_hz.size) if self.rx_filter is None else self.rx_filter.response(f_hz)
        if self.tx_ffe_presets is None:
            return h_r
        baud = 1 / self.timebase.ui_s if self.f_baud_hz is None else self.f_baud_hz
        return h_r * tx_ffe_response(np.atleast_2d(self.tx_ffe_presets)[self.package_case], f_hz, baud)

    def _respond(self) -> NetworkResponse:
        r = super()._respond()
        if self.rx_filter is None and self.tx_ffe_presets is None:
            return r
        modes = None if r.modes is None else ModeTransfers(*(x * self._on_top(r.f_hz) for x in r.modes))
        # a product with a fresh temporary on the right, as the statistical engine writes it: from 256 kB numpy computes that as
        # temporary *= h, and a complex product is not commutative in the last bit, so a named factor would differ on a long grid
        return r._replace(h=r.h * self._on_top(r.f_hz), modes=modes)

    # the channel's paths
    def through_blocks(self) -> list:
        return [self]

    def crosstalk_blocks(self, i: int, name: str | None = None) -> list:
        """Crosstalk path ``i``, counted from 1, as a block of this class named ``"xt_<i>"``, on the same package case."""
        path = self.crosstalk[i - 1]
        return [dataclasses.replace(self, name=f"xt_{i}" if name is None else name, through=path.networks, crosstalk=(), kind=path.kind,
                                    ports=None)]

    def with_network(self, block) -> "PackagedChannel":
        """The same channel with one network replaced, on the through path: a design's own package, board or file.

        Parameters
        ----------
        block : Network
            Takes the place of the network of its name, on the path or inside a group.

        Returns
        -------
        PackagedChannel
            A new block, cascaded again.

        Raises
        ------
        ValueError
            No network of the path has that name.
        """
        def swapped(n):
            if n.name == block.name:
                return block
            if isinstance(n, NetworkGroup):
                return dataclasses.replace(n, blocks=tuple(swapped(b) for b in n.blocks))
            return n

        def holds(n):
            return n.name == block.name or (isinstance(n, NetworkGroup) and any(holds(b) for b in n.blocks))

        if not any(holds(n) for n in self.through):
            raise ValueError(f"{self.name} has no network named {block.name!r}")
        return dataclasses.replace(self, through=tuple(swapped(n) for n in self.through))
