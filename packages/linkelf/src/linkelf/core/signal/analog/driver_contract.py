"""A switching driver's topology contract: what a
:class:`~linkelf.blocks.analog.SwitchingDriver` asks of any circuit it holds, and the response, loading and device figures that go
with it.

A switching driver is a logic stage: its output switches between two rails on its input's decision, as a CMOS inverter does, so its
swing is its rails' and not a gain times its input. It drives a load that holds no DC current, a modulator's reverse-biased junction
behind the package's crossing, so the swing across the junction at DC is the rails' difference.

**The system level** (:class:`DriverResponse`): the swing across the load, its 20 to 80 % edge at the load's last node (the junction),
and the bit rate. **The loading** (:class:`DriveLoad`): the network the driver's pin sees, a ladder of node capacitances and series
resistances (and inductances) from the pin outward, the junction last, read from the network the link holds at the pin: a line's
skin effect on its series resistances and its dielectric's loss tangent on its nodes, as the link's line holds them. **The device
figures** (:class:`DeviceClass`): plain numbers a user or a technology tool gives (LinkElf names no process
node), by the vocabulary of device figures (:mod:`linkelf.devices`): ``r_sw_w``, ``c_g_per_w``, ``c_d_per_w``, ``v_dd``,
``v_max``, ``v_th``, ``a_vt``, ``l_ch``, read from a device table's class by :meth:`DeviceClass.from_table`. The
switch's resistance is the switching figure ``r_sw_w``, the mean of V/I while it pulls its node from the rail to mid-swing, which an
edge's delay follows; not ``r_on_w``, the triode figure near V_DS = 0, some 2 to 3 times smaller.

**From the response**. :meth:`DriverCircuit.from_response` builds the circuit of a topology whose swing and edge are the
response's on the loading, in closed form, or refuses with the binding limit (:class:`~linkelf.core.signal.analog.circuit_contract.
UnrealizableResponse`): a device's rating, the stack's own loading, the pre-driver's last stage, the load's own RC behind the pin. The
closed form is the Elmore delay (the first moment of the step response) of the stage and the ladder set to the edge's single-pole
equivalent, ``tau = t_20-80 / ln 4``; the exact edges, read from the ladder's step response (:func:`ladder_step`), are reported
beside it. An exact edge is the time the step spends between 20 and 80 % of its final value (:func:`edge_20_80`): on
a monotone step the 80 % crossing less the 20 %; on a step that shelves near a level (a line's round trip) every interval it spends
in the band, so the edge moves continuously with the circuit's values where the first crossings would jump as a shelf reaches 80 %.

**The switch's resistance at its gate drive.** A device's on-resistance at its stage voltage V is the figure's ``r_sw_w`` (at
``v_dd``) times the overdrive's ratio, ``(v_dd - v_th) / (V - v_th)`` (the overdrive's law to first order), so a stack whose stages run
below the nominal supply has its switches' resistance raised by it; a stage voltage at or below ``v_th`` is refused.

**What the block runs** (:meth:`DriverCircuit.large_signal`): its input's decisions, each transition a step toward the other rail
after a delay that differs with the direction by the rise-fall skew (the pull-up's and the pull-down's strengths apart,
``pn_mismatch``), through the pre-driver's last stage as one pole; the conducting half at switch level is the section's
(:meth:`DriverCircuit.drive_ladder`): its first switch's resistance and the first node's capacitance the source port, a stack's
further switches and inner nodes rungs before the pin, the network after it run by the section as before. The mean of the two
halves' resistances is the section's; their difference is the skew.

**Two sizings.** ``sizing="closed form"`` (the default) sets the width from the Elmore delay; the first moment ignores
the inductances, so on a load that holds a line (the 2.5D crossing's redistribution line) it is safe-side and can be several times
so. ``sizing="exact"`` refines it: the narrowest width (the number of devices held) whose exact edge at the junction, the switch-level
ladder's step response through the load at the two halves' mean resistance, is the response's, found by a root find on a log grid of
widths and checked to 1 % after it; refused where no width reaches it, with the fastest exact edge named.
"""

from __future__ import annotations

import math
from abc import ABC, abstractmethod
from typing import NamedTuple

import numpy as np

from linkelf.core.noise.devices import driver_junction_noise_v2
from linkelf.core.signal.analog.circuit_contract import CircuitFigures, Figure, UnrealizableResponse

__all__ = ["DriverResponse", "DriveLoad", "TCoilBranch", "DeviceClass", "DriverFigures", "DriverCircuit", "DriverLargeSignal", "ladder_step",
           "edge_20_80", "time_in_band", "step_shape", "settling_error", "step_ringing", "crossing_time", "LN4", "SwitchingState", "switching_chunk"]

#: ln 4: a single pole's 20 to 80 % rise time over its time constant
LN4 = math.log(4.0)


class DriverResponse(NamedTuple):
    """A switching driver's system level (module notes).

    Attributes
    ----------
    swing_v : float
        The swing across the load at DC, peak to peak, V: the rails' difference.
    edge_s : float
        The 20 to 80 % edge at the load's last node (the junction), s.
    f_b_hz : float
        The bit rate, Hz.

    Examples
    --------
    >>> DriverResponse(2.0, 13e-12, 53.125e9).swing_v
    2.0
    """

    swing_v: float
    edge_s: float
    f_b_hz: float


class TCoilBranch(NamedTuple):
    """A bridged T-coil as one branch of a :class:`DriveLoad`: two coupled coils from
    the branch's near node (the pin's side) to its far node, a centre tap between them holding ``c_x_f`` to ground, and a bridging
    capacitance from the near node to the far one (the transmit pad's network of
    :class:`~linkelf.core.signal.analog.esd_circuit.BridgedTCoilEsd`, read from the driver's side).

    Attributes
    ----------
    l_near_h, l_far_h : float
        The coil on the near node's side and the one on the far node's, H.
    k : float
        Their coupling, 0 to below 1 (M = k sqrt(L_near L_far), the coils aiding from the near node to the far one).
    c_b_f : float
        The bridging capacitance, F.
    c_x_f : float
        The capacitance at the centre tap, F (the clamp's).
    r_near_ohm, r_far_ohm : float, default 0
        Each coil's series resistance, ohm.
    """

    l_near_h: float
    l_far_h: float
    k: float
    c_b_f: float
    c_x_f: float
    r_near_ohm: float = 0.0
    r_far_ohm: float = 0.0


class DriveLoad(NamedTuple):
    """The loading a driver's pin sees: a ladder from the pin outward, each node's capacitance to ground and the series
    resistance (and inductance) to the next, the last node the junction's; a branch may be a bridged T-coil (:class:`TCoilBranch`).

    Attributes
    ----------
    c_f : tuple of float
        Each node's capacitance, F, the pin's first and the junction's last.
    r_ohm : tuple of float
        The series resistance from node k to node k + 1, ohm; one fewer than ``c_f``. A T-coil branch's is its two coils' summed.
    l_h : tuple of float, default ()
        The series inductance with each resistance, H; empty, none. A T-coil branch's is 0 (its coils are its :class:`TCoilBranch`).
    name : str, default ""
    skin_hz : tuple of float, default ()
        Each series resistance's skin corner f_d, Hz, a line's law: the branch's resistance ``R sqrt(1 + j f / f_d)`` (the link's
        :class:`~linkelf.blocks.network.RlgcLine`'s); 0, or empty for every branch, its resistance at every frequency. A T-coil
        branch's is 0.
    tan_delta : tuple of float, default ()
        Each node's loss tangent: its admittance ``2 pi f C (tan_delta + j)``, a line's dielectric's; empty, none.
    tcoils : tuple, default ()
        Each branch's :class:`TCoilBranch` where the branch is a bridged T-coil, else None; empty, none (the
        transmit pad's T-coil in the driver's loading, refused before it).

    Notes
    -----
    The skin effect and the loss tangent leave the first moment (:meth:`elmore_s`) as it is: the skin law's first term in f is an
    inductance, and the loss tangent's conductance is 0 at DC. A T-coil's coils and its bridge leave it too: at first order in s an
    inductance carries no voltage, and the bridge, whose two ends settle to the same voltage, carries no charge; its centre tap's
    capacitance is charged through the near coil's resistance, so it counts as a node between the two coils' resistances. Where a
    load holds a skin corner, a loss tangent or a T-coil, :func:`ladder_step` takes its step from its transfer by an inverse FFT,
    else from its state space. A T-coil's transfer is its exact chain matrix
    (:func:`~linkelf.core.signal.analog.esd_circuit.bridged_t_abcd`).

    Examples
    --------
    >>> load = DriveLoad((10e-15, 15e-15), (60.0,))
    >>> round(load.total_c_f * 1e15, 6), round(load.elmore_s(50.0) * 1e12, 6)
    (25.0, 2.15)

    A T-coil between the pin and the junction, its clamp of 40 fF at the centre tap, 1 ohm in each coil:

    >>> t = DriveLoad((10e-15, 15e-15), (2.0,), tcoils=(TCoilBranch(20e-12, 20e-12, 0.5, 3e-15, 40e-15, 1.0, 1.0),)).check()
    >>> round(t.total_c_f * 1e15, 6), round(t.elmore_s(50.0) * 1e12, 6)
    (65.0, 3.32)
    """

    c_f: tuple
    r_ohm: tuple
    l_h: tuple = ()
    name: str = ""
    skin_hz: tuple = ()
    tan_delta: tuple = ()
    tcoils: tuple = ()

    def check(self) -> "DriveLoad":
        c, r = tuple(float(x) for x in self.c_f), tuple(float(x) for x in self.r_ohm)
        l = tuple(float(x) for x in self.l_h) or (0.0,) * len(r)
        if not c or len(r) != len(c) - 1 or len(l) != len(r):
            raise ValueError("a drive load has one more node capacitance than series resistances, and its inductances, if given, one "
                             "per resistance")
        sk = tuple(float(x) for x in self.skin_hz) or (0.0,) * len(r)
        tn = tuple(float(x) for x in self.tan_delta) or (0.0,) * len(c)
        if len(sk) != len(r) or len(tn) != len(c):
            raise ValueError("a drive load's skin corners, if given, are one per resistance, and its loss tangents one per node")
        if any(not (x >= 0 and math.isfinite(x)) for x in c + r + l + sk + tn) or sum(c) <= 0:
            raise ValueError("a drive load's values are finite and 0 or more, its capacitance above 0")
        return DriveLoad(c, r, l, self.name, sk, tn, self._checked_tcoils(r, l, sk))

    def _checked_tcoils(self, r: tuple, l: tuple, sk: tuple) -> tuple:
        """The T-coil branches checked: one entry per branch (None, an ordinary branch), each T-coil's values finite and 0 or more,
        its coupling below 1, its branch's resistance its coils' summed and its inductance and skin corner 0; () where none is one."""
        tc = tuple(self.tcoils)
        if not tc:
            return ()
        if len(tc) != len(r):
            raise ValueError("a drive load's T-coils, if given, are one entry per series branch (None for an ordinary one)")
        out = []
        for j, t in enumerate(tc):
            if t is None:
                out.append(None)
                continue
            t = TCoilBranch(*(float(x) for x in t))
            if any(not (x >= 0 and math.isfinite(x)) for x in t) or not t.k < 1.0:
                raise ValueError(f"a drive load's T-coil (branch {j}): its values finite and 0 or more, its coupling below 1, not {t}")
            if l[j] != 0.0 or sk[j] != 0.0 or abs(r[j] - (t.r_near_ohm + t.r_far_ohm)) > 1e-12 * max(1.0, r[j]):
                raise ValueError(f"a drive load's T-coil (branch {j}): the branch's r_ohm is its coils' resistances summed, "
                                 f"{t.r_near_ohm + t.r_far_ohm!r}, its l_h and skin corner 0 (its coils are the T-coil's)")
            out.append(t)
        return tuple(out) if any(t is not None for t in out) else ()

    @property
    def lossy(self) -> bool:
        """Whether a branch has a skin corner or a node a loss tangent (its step then by :func:`ladder_step`'s inverse FFT)."""
        return any(float(x) > 0 for x in tuple(self.skin_hz) + tuple(self.tan_delta))

    @property
    def bridged(self) -> bool:
        """Whether a branch is a bridged T-coil (its step then by :func:`ladder_step`'s inverse FFT)."""
        return any(t is not None for t in self.tcoils)

    def _tcoil(self, k: int):
        return self.tcoils[k] if self.tcoils else None

    def _branch_z(self, f: np.ndarray, k: int) -> np.ndarray:
        s = 2j * np.pi * f
        r = self.r_ohm[k] * (np.sqrt(1.0 + 1j * f / self.skin_hz[k]) if self.skin_hz[k] > 0 else 1.0)
        return r + s * self.l_h[k]

    def _branch_abcd(self, f: np.ndarray, k: int) -> tuple:
        """A T-coil branch's chain matrix, port 1 its near node (:func:`~linkelf.core.signal.analog.esd_circuit.bridged_t_abcd`)."""
        from linkelf.core.signal.analog.esd_circuit import bridged_t_abcd

        t = self.tcoils[k]
        return bridged_t_abcd(f, t.l_near_h, t.l_far_h, t.k, t.c_b_f, t.c_x_f, t.r_near_ohm, t.r_far_ohm)

    def _node_y(self, f: np.ndarray, k: int) -> np.ndarray:
        return 2.0 * np.pi * f * self.c_f[k] * (self.tan_delta[k] + 1j)

    @property
    def total_c_f(self) -> float:
        """Every node's capacitance, F, with each T-coil's centre tap: what the driver charges at DC."""
        if not self.bridged:
            return float(sum(self.c_f))
        return float(sum(self.c_f)) + float(sum(float(t[4]) for t in self.tcoils if t is not None))

    def elmore_s(self, r_source_ohm: float = 0.0, c_pin_f: float = 0.0) -> float:
        """The Elmore delay (the step response's first moment) at the last node, from a source of ``r_source_ohm`` with ``c_pin_f``
        more at the pin: the sum over nodes of each capacitance times the resistance common to its path and the last node's, which on
        a ladder is its whole path. The inductances do not enter the first moment; a T-coil's centre tap is a node between its coils'
        resistances, its bridge no node (the class's notes)."""
        path = float(r_source_ohm)
        total = path * float(c_pin_f)
        for k, c in enumerate(self.c_f):
            if k:
                t = self._tcoil(k - 1)
                if t is None:
                    path += float(self.r_ohm[k - 1])
                else:
                    path += float(t[5])
                    total += path * float(t[4])
                    path += float(t[6])
            total += path * float(c)
        return total

    def internal_elmore_s(self) -> float:
        """The load's own part of :meth:`elmore_s`: its series resistances' share, with no source."""
        return self.elmore_s(0.0)

    def with_pin(self, c_pin_f: float) -> "DriveLoad":
        """The same ladder with ``c_pin_f`` more at the pin (no loss tangent of its own: the pin's node keeps its loss, 2 pi f C
        tan_delta, over its larger capacitance)."""
        lad = self.check()
        c0 = lad.c_f[0] + float(c_pin_f)
        t0 = lad.tan_delta[0] * lad.c_f[0] / c0 if c0 > 0 else 0.0
        return DriveLoad((c0,) + lad.c_f[1:], lad.r_ohm, lad.l_h, lad.name, lad.skin_hz, (t0,) + lad.tan_delta[1:], lad.tcoils)

    def admittance(self, f_hz) -> np.ndarray:
        """The admittance at the pin, S, the ladder folded from its far end (a T-coil branch by its chain matrix)."""
        f = np.asarray(f_hz, dtype=float)
        lad = self.check()
        y = lad._node_y(f, len(lad.c_f) - 1)
        for k in range(len(lad.r_ohm) - 1, -1, -1):
            if lad._tcoil(k) is not None:
                a, b, cc, d = lad._branch_abcd(f, k)
                y = lad._node_y(f, k) + (cc + d * y) / (a + b * y)
                continue
            z = lad._branch_z(f, k) + np.where(y == 0, np.inf, 1.0 / np.where(y == 0, 1.0, y))
            y = lad._node_y(f, k) + 1.0 / z
        return y

    def transfer(self, f_hz, r_source_ohm: float) -> np.ndarray:
        """The voltage at the last node over the source's open-circuit voltage, from a source of ``r_source_ohm``."""
        f = np.asarray(f_hz, dtype=float)
        lad = self.check()
        # from the far end: the node's voltage over the next's, the ladder's chain
        y = lad._node_y(f, len(lad.c_f) - 1)
        ratio = np.ones(f.shape, dtype=complex)       # V_last / V_k
        for k in range(len(lad.r_ohm) - 1, -1, -1):
            if lad._tcoil(k) is not None:             # a T-coil: V_k = (A + B Y) V_{k+1}, its input admittance (C + D Y) / (A + B Y)
                a, b, cc, d = lad._branch_abcd(f, k)
                den = a + b * y
                ratio = ratio / den
                y = lad._node_y(f, k) + (cc + d * y) / den
                continue
            z = lad._branch_z(f, k)
            ratio = ratio / (1.0 + z * y)           # V_last / V_k = V_last / V_{k+1} * V_{k+1} / V_k
            y = lad._node_y(f, k) + y / (1.0 + z * y)
        return ratio / (1.0 + float(r_source_ohm) * y)


class DeviceClass(NamedTuple):
    """A device class's figures as plain numbers, the vocabulary's names (:mod:`linkelf.devices`), read from
    a device table's class by :meth:`from_table`.

    Attributes
    ----------
    name : str
        ``"core"`` or ``"thick"``, say: a class, not a node.
    oxide : {"thin", "thick"}
    v_dd : float
        The supply ``r_sw_w`` is quoted at, V.
    v_max : float
        The most a device's terminals may hold, |V_GS| and |V_DS|, for its rated life, V.
    v_th : float
        The threshold, V.
    r_sw_w : float
        A switch's effective switching resistance times its width at ``v_dd``, ohm m: the mean of V/I while it pulls its node from
        the rail to mid-swing, (3/4) V_DD / I_dsat to first order (the pull-up sized to the pull-down's strength: one figure).
    c_g_per_w, c_d_per_w : float
        Gate and drain capacitance per width, F/m.
    a_vt : float
        The threshold's matching coefficient (Pelgrom), V m.
    l_ch : float
        The channel length, m.
    source : str, default ""

    Examples
    --------
    >>> d = DeviceClass("core", "thin", 0.8, 0.88, 0.25, 600e-6, 1.0e-9, 0.8e-9, 1.1e-9, 18e-9)
    >>> round(d.tau_d_s * 1e12, 6)
    0.48
    """

    name: str
    oxide: str
    v_dd: float
    v_max: float
    v_th: float
    r_sw_w: float
    c_g_per_w: float
    c_d_per_w: float
    a_vt: float
    l_ch: float
    source: str = ""

    #: the device table's figures :meth:`from_table` reads, by field: each field the vocabulary's own name
    TABLE_FIGURES = ("v_dd", "v_max", "v_th", "r_sw_w", "c_g_per_w", "c_d_per_w", "a_vt", "l_ch")

    @classmethod
    def from_table(cls, table, device_class: str, *, oxide: str | None = None) -> "DeviceClass":
        """The class ``device_class`` of a device table: each of :attr:`TABLE_FIGURES` by its own name, the switch's
        resistance the switching figure ``r_sw_w``; ``oxide`` ``"thick"`` for the class named ``"thick"``, ``"thin"`` for any other,
        unless given.

        Raises
        ------
        MissingFigureError
            A figure the table's class lacks, named with the table and the class.

        Examples
        --------
        >>> from linkelf.devices import load_device_table
        >>> d = DeviceClass.from_table(load_device_table("example_finfet"), "thick")
        >>> d.oxide, d.v_dd, d.r_sw_w, d.source
        ('thick', 1.8, 0.0027, 'device table example_finfet, class thick')
        """
        v = [table.value(device_class, f) for f in cls.TABLE_FIGURES]
        return cls(device_class, ("thick" if device_class == "thick" else "thin") if oxide is None else oxide, *v,
                   source=f"device table {table.name}, class {device_class}")

    @property
    def tau_d_s(self) -> float:
        """The intrinsic delay r_sw_w c_d_per_w at ``v_dd``, s."""
        return float(self.r_sw_w) * float(self.c_d_per_w)

    def overdrive_ratio(self, v_gate: float) -> float:
        """The on-resistance at a gate drive ``v_gate`` over the figure's at ``v_dd``: (v_dd - v_th) / (v_gate - v_th)."""
        if float(v_gate) <= float(self.v_th):
            raise UnrealizableResponse(f"the {self.name} device's gate drive {float(v_gate):g} V is at or below its threshold "
                                       f"{float(self.v_th):g} V: it does not turn on")
        return (float(self.v_dd) - float(self.v_th)) / (float(v_gate) - float(self.v_th))


class DriverFigures(CircuitFigures):
    """A switching driver's figures (:meth:`DriverCircuit.figures`): its swing and the largest within its ratings, output
    resistance, edges (closed form and exact), rise-fall skew, supply sensitivity, energy per bit and its parts, output noise, its
    circuit values, each given or derived (:class:`~linkelf.core.signal.analog.circuit_contract.CircuitFigures`)."""

    def rows(self) -> list:
        """Every figure as a record's row, ``{name, value, unit, origin, source}``, the stated ones last."""
        return [{"name": f.name, "value": f.value, "unit": f.unit, "origin": f.origin, "source": f.source}
                for f in (*self.figures, *self.stated)]


class DriverLargeSignal(NamedTuple):
    """What the block runs (module notes): the rails' swing (the open-circuit swing at the pin), the pole of the pre-driver's last
    stage and the stack's inner nodes, the delay the rising and the falling transitions take apart (the rise-fall skew), and the
    stage's latency.

    Attributes
    ----------
    swing_v : float
    tau_s : float
    skew_s : float
        The rising transitions' delay less the falling ones', s.
    latency_s : float
    """

    swing_v: float
    tau_s: float
    skew_s: float
    latency_s: float


# ------------------------------------------------------------------ the ladder's exact step response

def _state_space(load: DriveLoad, r_source_ohm: float, c_pin_f: float, tau_in_s: float):
    """``(A, b, out)`` of the ladder driven from an open-circuit voltage through ``r_source_ohm`` with ``c_pin_f`` more at the pin,
    the voltage first through a pole ``tau_in_s`` (0: none): states the node voltages, the inductances' currents and the pole's."""
    lad = load.check().with_pin(c_pin_f)
    if lad.bridged:
        raise ValueError("a drive load with a T-coil has its step from its transfer (ladder_step), not this ladder's state space")
    n = len(lad.c_f)
    ind = [k for k in range(n - 1) if lad.l_h[k] > 0]
    m = n + len(ind) + (1 if tau_in_s > 0 else 0)
    a = np.zeros((m, m))
    b = np.zeros(m)
    c = np.asarray(lad.c_f, dtype=float)
    if np.any(c <= 0):
        raise ValueError("every node of the ladder holds some capacitance for its exact response")
    g_src = 1.0 / float(r_source_ohm)
    a[0, 0] -= g_src / c[0]
    src = m - 1 if tau_in_s > 0 else None
    if src is None:
        b[0] = g_src / c[0]
    else:
        a[0, src] += g_src / c[0]
        a[src, src] = -1.0 / tau_in_s
        b[src] = 1.0 / tau_in_s
    j = n
    for k in range(n - 1):
        r, l = lad.r_ohm[k], lad.l_h[k]
        if l > 0:                                       # the branch's current a state: L di/dt = v_k - v_{k+1} - R i
            a[j, k] += 1.0 / l
            a[j, k + 1] -= 1.0 / l
            a[j, j] -= r / l
            a[k, j] -= 1.0 / c[k]
            a[k + 1, j] += 1.0 / c[k + 1]
            j += 1
        else:
            if r <= 0:
                raise ValueError("a series branch of neither resistance nor inductance joins two nodes into one: merge them")
            g = 1.0 / r
            a[k, k] -= g / c[k]
            a[k, k + 1] += g / c[k]
            a[k + 1, k + 1] -= g / c[k + 1]
            a[k + 1, k] += g / c[k + 1]
    return a, b, n - 1


#: :func:`ladder_step`'s inverse FFT for a lossy load: the samples over the latest time asked for, and the FFT's period over it
_FD_STEP_SAMPLES = 2 ** 14
_FD_STEP_PERIODS = 4


def _fd_step(load: DriveLoad, r_source_ohm: float, t: np.ndarray, c_pin_f: float, tau_in_s: float, samples: int = _FD_STEP_SAMPLES,
             after=None):
    """The step at the last node from the ladder's transfer: the impulse response by an inverse FFT over ``_FD_STEP_PERIODS`` times
    the latest time (so the response has died before it wraps), ``samples`` over the latest time, integrated by the trapezoid rule
    and read at ``t`` linearly. ``after``, a response H(f) (a callable of Hz): ``(step, step through H)`` from the same transfer
    (the junction's step and the reference receiver's view of it)."""
    end = float(np.max(t)) if t.size else 0.0
    if not end > 0:
        return np.zeros_like(t) if after is None else (np.zeros_like(t), np.zeros_like(t))
    dt = end / int(samples)
    n = _FD_STEP_PERIODS * int(samples)
    f = np.fft.rfftfreq(n, dt)
    h = load.with_pin(c_pin_f).transfer(f, r_source_ohm)
    if tau_in_s > 0:
        h = h / (1.0 + 2j * np.pi * f * tau_in_s)
    grid = np.arange(n) * dt

    def step(hh):
        g = np.fft.irfft(hh, n)                              # the impulse response times dt
        return np.interp(t, grid, np.concatenate(([0.0], np.cumsum(0.5 * (g[:-1] + g[1:])))))

    return step(h) if after is None else (step(h), step(h * after(f)))


def ladder_step(load: DriveLoad, r_source_ohm: float, t_s, *, c_pin_f: float = 0.0, tau_in_s: float = 0.0) -> np.ndarray:
    """The voltage at the ladder's last node for a unit step of the source's open-circuit voltage at t = 0, from rest, exact (the
    state-space solution by eigen decomposition): an independent check of the closed forms. A load with a skin corner or a loss
    tangent (:attr:`DriveLoad.lossy`) has no state space of finite order, and one with a T-coil (:attr:`DriveLoad.bridged`) none here;
    its step is taken from its transfer
    (:meth:`DriveLoad.transfer`) by an inverse FFT of 2^14 samples over the latest time and four times that period, its impulse response
    integrated by the trapezoid rule (on a lossless ladder within some 1e-6 of the state space's).

    Parameters
    ----------
    load : DriveLoad
    r_source_ohm : float
    t_s : array_like
        Times, s, 0 or more.
    c_pin_f : float, default 0
        More capacitance at the pin (the driver's own drains).
    tau_in_s : float, default 0
        A pole the step passes first (the gate drive's), s; 0, none.

    Examples
    --------
    >>> v = ladder_step(DriveLoad((1e-12,), ()), 1000.0, [1e-9])
    >>> round(float(v[0]), 6)
    0.632121
    """
    if load.check().lossy or load.check().bridged:
        return _fd_step(load.check(), float(r_source_ohm), np.asarray(t_s, dtype=float), float(c_pin_f), float(tau_in_s))
    a, b, out = _state_space(load, r_source_ohm, c_pin_f, tau_in_s)
    w, v = np.linalg.eig(a)
    vinv = np.linalg.inv(v)
    t = np.asarray(t_s, dtype=float)
    # x(t) = -A^-1 b + V exp(W t) V^-1 A^-1 b, from rest
    x_inf = -np.linalg.solve(a, b)
    coef = vinv @ (-x_inf)
    x = x_inf[out] + np.real((v[out, :] * coef) @ np.exp(np.outer(w, t)))
    return np.asarray(x, dtype=float)


def crossing_time(t_s, y, level: float) -> float:
    """The first time the rising ``y`` reaches ``level``, interpolated linearly between samples; nan if it never does."""
    t, y = np.asarray(t_s, dtype=float), np.asarray(y, dtype=float)
    k = np.flatnonzero(y >= level)
    if k.size == 0:
        return math.nan
    i = int(k[0])
    if i == 0:
        return float(t[0])
    return float(t[i - 1] + (level - y[i - 1]) * (t[i] - t[i - 1]) / (y[i] - y[i - 1]))


def time_in_band(t_s, y, low: float = 0.2, high: float = 0.8) -> float:
    """The time ``y`` spends strictly between ``low`` and ``high``, s, ``y`` linear between samples: on a monotone rise the
    ``high`` crossing less the ``low`` one; on a waveform that shelves near a level or rings back into the band, every interval it
    spends there, so the measure moves continuously with the waveform (the first crossings jump where a shelf reaches a level).

    Examples
    --------
    >>> round(time_in_band([0.0, 1.0, 2.0, 3.0], [0.0, 1.0, 0.6, 1.0]), 12)    # through the band, back into it and out again
    1.6
    """
    t, y = np.asarray(t_s, dtype=float), np.asarray(y, dtype=float)
    y0, y1, dt = y[:-1], y[1:], np.diff(t)
    lo, hi = np.minimum(y0, y1), np.maximum(y0, y1)
    rises = hi > lo
    part = np.clip(np.minimum(hi, high) - np.maximum(lo, low), 0.0, None) / np.where(rises, hi - lo, 1.0)
    flat = ((y0 > low) & (y0 < high)).astype(float)
    return float(np.sum(np.where(rises, part, flat) * dt))


def edge_20_80(load: DriveLoad, r_source_ohm: float, *, c_pin_f: float = 0.0, tau_in_s: float = 0.0,
               points: int = 40001) -> tuple:
    """``(t_20_80, t_50)`` of the exact step at the last node (:func:`ladder_step`), s, on a grid of ``points`` to twelve times the
    Elmore delay: ``t_20_80`` the time it spends between 20 and 80 % of its final value (:func:`time_in_band`; on a monotone step
    the 80 % crossing less the 20 %), ``t_50`` its first 50 % crossing."""
    span = 12.0 * (load.elmore_s(r_source_ohm, c_pin_f) + tau_in_s)
    t = np.linspace(0.0, span, int(points))
    y = ladder_step(load, r_source_ohm, t, c_pin_f=c_pin_f, tau_in_s=tau_in_s)
    return time_in_band(t, y), crossing_time(t, y, 0.5)


def settling_error(t_s, y, ui_s: float, *, after_ui: float = 2.0) -> float:
    """The step's settling error: its largest departure from its final value (its last sample) as a share of it, from ``after_ui``
    unit intervals past its first 50 % crossing to its end (the junction's step of a driver and its transmit network
    settled to 1 % by 2 UI). inf where the step never reaches 50 % or ends before the window opens.

    Examples
    --------
    >>> t = np.linspace(0.0, 40.0, 40001)
    >>> round(settling_error(t, 1.0 - np.exp(-t), 1.0), 4)            # a pole: e^-(ln 2 + 2) of the final value, 0.06767
    0.0676
    """
    t, y = np.asarray(t_s, dtype=float), np.asarray(y, dtype=float)
    if not (t.size and y[-1] != 0):
        return math.inf
    y = y / y[-1]
    t50 = crossing_time(t, y, 0.5)
    if not np.isfinite(t50):
        return math.inf
    tail = y[t >= t50 + float(after_ui) * float(ui_s)]
    return float(np.max(np.abs(tail - 1.0))) if tail.size else math.inf


def step_ringing(t_s, y, ui_s: float, *, after_ui: float = 2.0, fit_ui: tuple = (1.0, 9.0), order: int = 8,
                 samples: int = 400) -> list:
    """The oscillating parts of a step's error: its departure from its final value (its last sample) fitted from
    ``fit_ui[0]`` to ``fit_ui[1]`` unit intervals past its first 50 % crossing, on about ``samples`` of its points, as a sum of
    damped exponentials by the matrix pencil (Hua and Sarkar, 1990: the poles the eigenvalues of the shifted singular subspace, at
    most ``order``, the amplitudes by least squares), each oscillating pair of poles (above 1 GHz, once for the pair) as
    ``(amplitude at after_ui past the crossing, frequency Hz, Q)`` with Q = |p| / (2 |Re p|), largest first. Empty where the step
    never reaches 50 %.

    Examples
    --------
    >>> t = np.linspace(0.0, 16.0, 32001)
    >>> w0, z = 2 * np.pi * 0.6, 0.3
    >>> wd = w0 * np.sqrt(1 - z * z)
    >>> y = 1 - np.exp(-z * w0 * t) * (np.cos(wd * t) + z / np.sqrt(1 - z * z) * np.sin(wd * t))
    >>> r = step_ringing(t * 1e-10, y, 1e-10)                         # a UI of 100 ps
    >>> len(r), round(r[0][1] / 1e9, 4), round(r[0][2], 4)            # one pair: its damped frequency, GHz, and Q = 1 / (2 zeta)
    (1, 5.7236, 1.6667)
    """
    t, y = np.asarray(t_s, dtype=float), np.asarray(y, dtype=float)
    if not (t.size and y[-1] != 0):
        return []
    y = y / y[-1]
    t50 = crossing_time(t, y, 0.5)
    if not np.isfinite(t50):
        return []
    sel = (t >= t50 + fit_ui[0] * ui_s) & (t <= t50 + fit_ui[1] * ui_s)
    step = max(1, int(np.sum(sel) // int(samples)))
    tt, ee = t[sel][::step], (y[sel] - 1.0)[::step]
    if tt.size < 8:
        return []
    dt = float(tt[1] - tt[0])
    n = ee.size
    m = n // 2
    hank = np.array([ee[i:i + m + 1] for i in range(n - m)])
    _, sv, vh = np.linalg.svd(hank, full_matrices=False)
    if not sv[0] > 0:
        return []
    k = min(int(order), int(np.sum(sv > sv[0] * 1e-9)))
    v = vh[:k].conj().T
    z = np.linalg.eigvals(np.linalg.pinv(v[:-1]) @ v[1:])
    poles = np.log(z.astype(complex)) / dt
    amps = np.linalg.lstsq(np.exp(np.outer(tt - tt[0], poles)), ee.astype(complex), rcond=None)[0]
    rings = []
    for p, a in zip(poles, amps):
        if p.real < 0 and p.imag > 2 * math.pi * 1e9:                    # one of each conjugate pair
            at = 2.0 * abs(a) * math.exp(p.real * (t50 + float(after_ui) * ui_s - tt[0]))
            rings.append((float(at), float(abs(p.imag) / (2 * math.pi)), float(abs(p) / (2 * abs(p.real)))))
    rings.sort(reverse=True)
    return rings


def step_shape(load: DriveLoad, r_source_ohm: float, *, c_pin_f: float = 0.0, tau_in_s: float = 0.0, band: float = 0.05,
               points: int = 40001) -> tuple:
    """``(overshoot, settle_s)`` of the exact step at the last node (:func:`ladder_step`) on :func:`edge_20_80`'s grid: its peak
    above its final value as a fraction of it, and the time from its 50 % crossing to the last instant it is outside ``band`` of
    the final value (the ringing a line's round trips leave after a fast edge; a monotone step's is its own tail).

    Examples
    --------
    >>> o, ts = step_shape(DriveLoad((1e-12,), ()), 1000.0)
    >>> round(o, 9), round(ts / 1e-9, 4)                      # a pole: no overshoot, ln(0.5 / 0.05) tau after its 50 %
    (0.0, 2.3026)
    """
    span = 12.0 * (load.elmore_s(r_source_ohm, c_pin_f) + tau_in_s)
    t = np.linspace(0.0, span, int(points))
    y = ladder_step(load, r_source_ohm, t, c_pin_f=c_pin_f, tau_in_s=tau_in_s)
    t50 = crossing_time(t, y, 0.5)
    out = np.flatnonzero(np.abs(y - 1.0) > float(band))
    k = int(out[-1]) if out.size else 0
    if k + 1 < t.size:                                       # the band's edge between the samples, linearly
        y0, y1 = y[k] - 1.0, y[k + 1] - 1.0
        edge = float(band) if y0 > 0 else -float(band)
        t_out = t[k] + (edge - y0) * (t[k + 1] - t[k]) / (y1 - y0) if y1 != y0 else t[k]
    else:
        t_out = t[k]
    return max(float(np.max(y)) - 1.0, 0.0), float(t_out) - t50


# ------------------------------------------------------------------ the contract

class DriverCircuit(ABC):
    """The interface every switching-driver topology meets (module notes). A topology's class holds what it needs; the block reads
    it only through these members.

    Subclasses give :meth:`from_response`, :attr:`swing_v`, :attr:`r_out_ohm`, :attr:`c_out_f`, :meth:`large_signal` and
    :meth:`figures`.
    """

    #: the topology's name in tables
    topology: str = ""

    @classmethod
    @abstractmethod
    def from_response(cls, response: DriverResponse, load: DriveLoad, device: DeviceClass, **options) -> "DriverCircuit":
        """The circuit of this topology whose swing and edge are ``response``'s on ``load``, with ``device``'s figures.

        Raises
        ------
        UnrealizableResponse
            No circuit of this topology gives it: the binding limit named.
        """

    @classmethod
    def largest_swing_v(cls, device: DeviceClass, **options) -> float:
        """The largest swing this topology puts across its load within the device's ratings, V."""
        raise NotImplementedError

    @property
    @abstractmethod
    def swing_v(self) -> float:
        """The open-circuit swing at its pin, V (the rails' difference; across the junction at DC)."""

    @property
    @abstractmethod
    def r_out_ohm(self) -> float:
        """The output resistance the section sees as its source, ohm (the mean of the pull-up's and the pull-down's)."""

    @property
    @abstractmethod
    def c_out_f(self) -> float:
        """The driver's own capacitance at its pin, F (its output devices' drains)."""

    @abstractmethod
    def large_signal(self) -> DriverLargeSignal:
        """What the block runs (module notes)."""

    @abstractmethod
    def figures(self) -> DriverFigures:
        """Its figures."""

    def drive_ladder(self) -> tuple:
        """``(r_source_ohm, c_first_f, rungs)``: what the section holds of the circuit (module notes), its source port's resistance
        and capacitance, then any further ``(r_ohm, c_f)`` rungs before the pin (a stack's switches and inner nodes); by default the
        output's resistance and drains and no rung."""
        return float(self.r_out_ohm), float(self.c_out_f), ()

    def noise_v_rms(self, temperature_k: float | None = None) -> float:
        """The thermal noise across the junction, V RMS: kT / C_j of a passive network in equilibrium (equipartition), the switch's
        channel taken as a resistance (module notes of :func:`~linkelf.core.noise.devices.driver_junction_noise_v2`), at
        ``temperature_k``; None: the circuit's own ``temperature_k`` (300 K where it has none)."""
        t = getattr(self, "temperature_k", 300.0) if temperature_k is None else temperature_k
        return math.sqrt(driver_junction_noise_v2(float(self.load.c_f[-1]), t))


# ------------------------------------------------------------------ the large-signal path a block runs

class SwitchingState(NamedTuple):
    """A switching path's state between chunks (:func:`switching_chunk`): the input's last whole level (None before the first),
    the output's present segment (its start time in samples, its value there, its target), and the switch events not yet reached."""

    level: int | None = None
    t0: float = 0.0
    y0: float = 0.0
    target: float = 0.0
    pending: tuple = ()


def _input_edges(h: np.ndarray, start: int, level: int | None, eps: float = 1e-9) -> tuple:
    """The input's edges, ``[(time in samples, new level)]``, from its samples as fractions of the way from its low level to its high:
    each sample the mean of a two-level waveform over [k, k + 1), so a sample between the levels holds an edge at k + 1 - h (rising)
    or k + h (falling), and two whole samples of different levels an edge at the second's start. Returns ``(edges, level)``."""
    full_hi, full_lo = h >= 1.0 - eps, h <= eps
    partial = ~(full_hi | full_lo)
    lev = np.where(full_hi, 1, 0)
    # the samples worth a look: every partial one, and every whole one whose level differs from the whole one before it
    whole = np.flatnonzero(~partial)
    look = set(np.flatnonzero(partial).tolist())
    if whole.size:
        lw = lev[whole]
        changed = whole[1:][lw[1:] != lw[:-1]]
        look.update(changed.tolist())
        look.add(int(whole[0]))
    edges = []
    for i in sorted(look):
        k = start + i
        if partial[i]:
            if level is None:
                continue                                        # before the first whole level: the run's start, no edge
            new = 1 - level
            t = k + (1.0 - h[i]) if new == 1 else k + h[i]
            edges.append((float(t), new))
            level = new
        else:
            if level is None:
                edges.append((float(k), int(lev[i])))         # the first whole level: the output sets out toward it
                level = int(lev[i])
            elif int(lev[i]) != level:
                level = int(lev[i])
                edges.append((float(k), level))
    return edges, level


def _box_mean(t0, y0, target, tau, a, b):
    """The mean over [a, b] of target + (y0 - target) exp(-(t - t0) / tau)."""
    if tau <= 0:
        return target + 0.0 * a
    return target + (y0 - target) * tau / (b - a) * (np.exp(-(a - t0) / tau) - np.exp(-(b - t0) / tau))


def switching_chunk(values, start: int, state: SwitchingState | None, *, levels_in: tuple, amplitude: float, tau_samples: float,
                    delay_rise_samples: float, delay_fall_samples: float) -> tuple:
    """A switching driver's large-signal path on one chunk (module notes): the input's decisions, each a step of the output toward
    +-``amplitude`` after its direction's delay, through one pole of ``tau_samples``; each output sample the mean of that waveform
    over its interval, as the input's samples are, so with no pole and no delay the output is the input rescaled, to the bit
    of its edges.

    Parameters
    ----------
    values : array_like
        The input's samples, two levels ``levels_in`` with its edges between them.
    start : int
        The chunk's first sample.
    state : SwitchingState or None
        None: rest, the output at 0 until the input's first whole level.
    levels_in : (low, high)
    amplitude : float
        The output's levels, +-amplitude.
    tau_samples : float
        The pole, samples, 0 or more.
    delay_rise_samples, delay_fall_samples : float
        Each direction's delay, samples, 0 or more.

    Returns
    -------
    (np.ndarray, SwitchingState)

    Examples
    --------
    >>> x = np.array([-0.5, -0.5, 0.1, 0.5, 0.5, 0.5])
    >>> y, s = switching_chunk(x, 0, None, levels_in=(-0.5, 0.5), amplitude=1.0, tau_samples=0.0, delay_rise_samples=0.0,
    ...                        delay_fall_samples=0.0)
    >>> np.round(y, 12).tolist()
    [-1.0, -1.0, 0.2, 1.0, 1.0, 1.0]
    """
    x = np.asarray(values, dtype=float)
    lo, hi = (float(v) for v in levels_in)
    if not hi > lo:
        raise ValueError(f"the input's levels rise, low first, not {levels_in!r}")
    st = SwitchingState() if state is None else state
    h = (x - lo) / (hi - lo)
    edges, level = _input_edges(h, int(start), st.level)
    a = float(amplitude)
    tau = float(tau_samples)
    new = [(t + (delay_rise_samples if lv == 1 else delay_fall_samples), a if lv == 1 else -a) for t, lv in edges]
    events = sorted(list(st.pending) + new)
    end = int(start) + x.size
    now = [e for e in events if e[0] < end]
    later = tuple(e for e in events if e[0] >= end)
    # each event's start value, from the segment before it
    seg_t, seg_y, seg_T = [st.t0], [st.y0], [st.target]
    for t, target in now:
        y = seg_T[-1] + (seg_y[-1] - seg_T[-1]) * (math.exp(-(t - seg_t[-1]) / tau) if tau > 0 else 0.0)
        seg_t.append(t)
        seg_y.append(y)
        seg_T.append(target)
    seg_t, seg_y, seg_T = np.array(seg_t), np.array(seg_y), np.array(seg_T)
    k = np.arange(int(start), end, dtype=float)
    s0 = np.searchsorted(seg_t[1:], k, side="right")              # the segment at each sample's start
    s1 = np.searchsorted(seg_t[1:], k + 1.0, side="left")          # the segment just before its end
    out = np.empty(x.size)
    same = s0 == s1
    i = s0[same]
    out[same] = _box_mean(seg_t[i], seg_y[i], seg_T[i], tau, k[same], k[same] + 1.0)
    for j in np.flatnonzero(~same):                                # a sample an event falls inside: piece by piece
        lo_t, total = k[j], 0.0
        for s in range(int(s0[j]), int(s1[j]) + 1):
            hi_t = seg_t[s + 1] if s + 1 < seg_t.size and seg_t[s + 1] < k[j] + 1.0 else k[j] + 1.0
            if hi_t > lo_t:
                total += float(_box_mean(seg_t[s], seg_y[s], seg_T[s], tau, lo_t, hi_t)) * (hi_t - lo_t)
            lo_t = hi_t
        out[j] = total
    return out, SwitchingState(level, float(seg_t[-1]), float(seg_y[-1]), float(seg_T[-1]), later)
