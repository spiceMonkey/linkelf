"""The ESD network's topology contract: what an
:class:`~linkelf.blocks.network.EsdNetwork` asks of any circuit it holds, and the specification, response and figures that go with it.

Every high-speed pad on an electronic die carries a clamp against electrostatic discharge, and the clamp's capacitance loads the
pad. A bandwidth-extension network hides it: a series coil, a bridged T-coil, or the clamp split along a line. The block keeps one
**system level**, the pad's specification (:class:`EsdLoading`: the clamp's capacitance its protection needs, the pad's own, the core's
own, and the resistance the network is designed against) and its response target (:class:`EsdResponse`), and reaches a circuit only
through this contract: :meth:`EsdCircuit.from_response` builds the topology's circuit from the two in closed form, or refuses with
the reason (:class:`~linkelf.core.signal.analog.circuit_contract.UnrealizableResponse`); the circuit gives its two-port, exact, and its
element values as derived figures. The block never asks which class it holds, so a new topology is a new class with its own tests.

**Ports and legs.** A circuit is one leg's, every element to ground on that leg: port 1 the pad's side (towards the package), port 2
the core's terminal (the driver's output, the TIA's input). Its two-port in the leg's reference z0 is the pair's differential two-port
in 2 z0 (as a per-leg part's is, :class:`~linkelf.blocks.network.ShuntAdmittance` with ``per_leg=True``).

**What a circuit holds.** The clamp and the pad, and the coils and capacitances of its topology. Not the core's own capacitance: the
core holds that (a TIA's input capacitance is its circuit's ``c_in_f``), so it is counted once; a topology's
design may count it where its closed form puts it (:attr:`EsdLoading.c_core_f`).
"""

from __future__ import annotations

import math
from abc import ABC, abstractmethod
from typing import NamedTuple

import numpy as np

from linkelf.core.signal.analog.circuit_contract import CircuitFigures, UnrealizableResponse
from linkelf.core.signal.analog.sparams import S2p

__all__ = ["EsdCircuit", "EsdLoading", "EsdResponse", "EsdFigures", "abcd_to_s2p"]

#: the damping of a second-order response whose poles lie at 30 degrees from the real axis: a uniform group delay (S. Galal and
#: B. Razavi, IEEE JSSC 38(12), 2003, Section III), the T-coil's k = 1/2
UNIFORM_GROUP_DELAY = math.sqrt(3.0) / 2.0


class EsdLoading(NamedTuple):
    """A pad's specification and its loading: what an ESD network is designed for.

    Attributes
    ----------
    c_esd_f : float
        The clamp's capacitance its protection needs, F, 0 or more (from a rating where a source ties the two, else as given).
    termination_ohm : float
        The resistance at the core's terminal the network is designed against, ohm, above 0: a driver's output resistance (a
        source-series-terminated driver's), a TIA's input resistance.
    c_pad_f : float, default 0
        The pad's own capacitance, at the network's outer port, F.
    c_core_f : float, default 0
        The core's own capacitance at its terminal, F: held by the core, not by the network; a topology's closed form may count it
        (the bridged T-coil's, at its centre tap).

    Examples
    --------
    >>> EsdLoading(40e-15, 50.0).c_pad_f
    0.0
    """

    c_esd_f: float
    termination_ohm: float
    c_pad_f: float = 0.0
    c_core_f: float = 0.0


class EsdResponse(NamedTuple):
    """An ESD network's response target, the system level's second half: what each topology reads of it.

    Attributes
    ----------
    damping : float, default sqrt(3) / 2
        zeta of the second-order transfer the coils give the clamp's node: a uniform group delay at sqrt(3) / 2 (the bridged T-coil's
        k = 1/2), a maximally flat magnitude at 1 / sqrt(2). Read by the bridged T-coil and the series coil.
    sections : int, default 4
        The number of sections a distributed network splits its clamp into. Read by the distributed network.
    band_hz : float, optional
        The band its figures are read over (the return loss's worst, the reflection seen from the pad); None: no band figures.

    Examples
    --------
    >>> round(EsdResponse().damping, 6)
    0.866025
    """

    damping: float = UNIFORM_GROUP_DELAY
    sections: int = 4
    band_hz: float | None = None


class EsdFigures(CircuitFigures):
    """An ESD network's figures (:meth:`~linkelf.blocks.network.EsdNetwork.figures`): its element values, each derived from its
    specification or given as a device value, and its response's figures (the bandwidth extension, the return loss over the band),
    with the system level's own specification beside them (:class:`~linkelf.core.signal.analog.circuit_contract.CircuitFigures`)."""


def abcd_to_s2p(a, b, c, d, z_ref_ohm: float) -> S2p:
    """A two-port's ABCD (chain) parameters to its S-parameters in one real reference.

    S11 = (A + B / Z - C Z - D) / den, S12 = 2 (A D - B C) / den, S21 = 2 / den, S22 = (-A + B / Z - C Z + D) / den, with
    den = A + B / Z + C Z + D (D. M. Pozar, Microwave Engineering, Table 4.2).

    Examples
    --------
    A through:

    >>> s = abcd_to_s2p(np.ones(1), np.zeros(1), np.zeros(1), np.ones(1), 50.0)
    >>> complex(s.s11[0]), complex(s.s21[0])
    (0j, (1+0j))
    """
    z = float(z_ref_ohm)
    a, b, c, d = (np.asarray(x, dtype=complex) for x in (a, b, c, d))
    den = a + b / z + c * z + d
    return S2p((a + b / z - c * z - d) / den, 2.0 * (a * d - b * c) / den, 2.0 / den, (-a + b / z - c * z + d) / den)


class EsdCircuit(ABC):
    """The interface every ESD topology meets (module notes). A topology's own class may hold whatever values it needs; the block reads
    it only through these members.

    Subclasses give :meth:`abcd`, :attr:`shunt_capacitance_f` and :meth:`values`; the rest have defaults.

    Attributes
    ----------
    loading : EsdLoading
        The specification it was designed for.
    response : EsdResponse
        The response target it was designed for.
    """

    loading: EsdLoading
    response: EsdResponse

    # ------------------------------------------------------------------ built from the response

    @classmethod
    @abstractmethod
    def from_response(cls, response: EsdResponse, loading: EsdLoading, **device) -> "EsdCircuit":
        """The circuit of this topology for ``loading`` with ``response``, and the device values ``device``.

        Raises
        ------
        UnrealizableResponse
            No circuit of this topology gives the response on that loading, with the reason.
        """

    # ------------------------------------------------------------------ the two-port

    @abstractmethod
    def abcd(self, f_hz) -> tuple:
        """``(A, B, C, D)`` on ``f_hz``, one leg's, port 1 the pad's side, finite at DC."""

    def two_port(self, f_hz, z0_ohm: float) -> S2p:
        """One leg's S-parameters in ``z0_ohm``, the pair's differential two-port in 2 ``z0_ohm``; port 1 the pad's side."""
        return abcd_to_s2p(*self.abcd(np.asarray(f_hz, dtype=float)), z0_ohm)

    def y_matrix(self, f_hz) -> np.ndarray:
        """One leg's admittance matrix on ``f_hz``, shape (n, 2, 2), S: Y11 = D / B, Y12 = -(A D - B C) / B, Y21 = -1 / B,
        Y22 = A / B. A network whose ports are joined by no impedance at a frequency (a lossless coil at DC, B = 0) has none there:
        those rows are ``inf``."""
        a, b, c, d = (np.asarray(x, dtype=complex) for x in self.abcd(np.asarray(f_hz, dtype=float)))
        out = np.full(a.shape + (2, 2), np.inf + 0j)
        ok = b != 0
        out[ok, 0, 0], out[ok, 0, 1] = d[ok] / b[ok], -(a[ok] * d[ok] - b[ok] * c[ok]) / b[ok]
        out[ok, 1, 0], out[ok, 1, 1] = -1.0 / b[ok], a[ok] / b[ok]
        return out

    @property
    @abstractmethod
    def shunt_capacitance_f(self) -> float:
        """Every capacitance it puts from the leg to ground, F: what a lumped count of the pad's node holds of it."""

    @property
    def lumped_capacitance_f(self) -> float | None:
        """Its capacitance where the whole network is one capacitance to ground (a node of capacitances reads exactly as their sum);
        None otherwise."""
        return None

    def input_impedance(self, f_hz, load_ohm=None) -> np.ndarray:
        """Z seen into port 1 with port 2 loaded by ``load_ohm`` (an array on ``f_hz``; default the termination with the core's
        capacitance beside it), ohm, one leg's."""
        f = np.asarray(f_hz, dtype=float)
        if load_ohm is None:
            load_ohm = _termination(self.loading, f)
        a, b, c, d = self.abcd(f)
        z_l = np.broadcast_to(np.asarray(load_ohm, dtype=complex), f.shape)
        return (a * z_l + b) / (c * z_l + d)

    def return_loss_db(self, f_hz, load_ohm=None) -> np.ndarray:
        """-20 log10 abs(Gamma) of :meth:`input_impedance` against the termination, dB; inf where it matches."""
        z = self.input_impedance(f_hz, load_ohm)
        r = float(self.loading.termination_ohm)
        g = np.abs((z - r) / (z + r))
        with np.errstate(divide="ignore"):
            return -20.0 * np.log10(g)

    # ------------------------------------------------------------------ figures

    @abstractmethod
    def values(self) -> tuple:
        """Its element values, ``((name, value, unit), ...)``."""

    def derived(self) -> tuple:
        """The names of :meth:`values` its closed form derived (the rest given)."""
        return tuple(n for n, _, _ in self.values())

    def free_variables(self, bounds=None) -> tuple:
        """The circuit values a realization may choose, below the specification: a tuple of
        :class:`~linkelf.core.signal.analog.circuit_contract.FreeVariable`, seeded at this circuit's, their bounds from ``bounds`` (a
        mapping of name to ``(low, high)`` or ``(low, high, source)``) or the topology's own. None by default: a topology with
        nothing to choose."""
        return ()

    def realize(self, values=None) -> "EsdCircuit":
        """The circuit with its free variables at ``values`` (a mapping, checked against :meth:`free_variables`), every other value
        its specification's; with none, itself."""
        if values:
            raise ValueError(f"a {type(self).__name__} has no free variables, not {sorted(values)}")
        return self

    def evaluate(self, values, f_hz) -> tuple:
        """The chain matrix of :meth:`realize` at ``values`` on ``f_hz``: what a realization pass cascades."""
        return self.realize(values).abcd(f_hz)

    def check(self, limits=None) -> tuple:
        """What the circuit misses of its limits (``limits``: ``{"coil_l_max_h": H}``), each a reason; empty where it meets them."""
        return ()

    def bandwidth_extension(self) -> float | None:
        """The closed form's bandwidth over the clamp's own on the termination, 1 / (2 pi R C); None where it has none."""
        return None

    def response_figures(self) -> tuple:
        """Its response's figures, ``((name, value, unit), ...)``: the bandwidth extension where its closed form has one, the total
        shunt capacitance, and over ``response.band_hz`` the worst return loss into the pad with the termination at the core."""
        out = [("shunt_capacitance_f", float(self.shunt_capacitance_f), "F")]
        ext = self.bandwidth_extension()
        if ext is not None:
            out.append(("bandwidth_extension", float(ext), ""))
        band = self.response.band_hz
        if band is not None:
            f = np.linspace(float(band) / 400.0, float(band), 400)
            out.append(("return_loss_db", float(np.min(self.return_loss_db(f))), "dB"))
        return tuple(out)


def _termination(loading: EsdLoading, f) -> np.ndarray:
    """The termination with the core's capacitance beside it, ohm, on ``f``."""
    w = 2 * np.pi * np.asarray(f, dtype=float)
    return 1.0 / (1.0 / float(loading.termination_ohm) + 1j * w * float(loading.c_core_f))


def _check_loading(loading: EsdLoading, name: str) -> None:
    """Refuse a specification no topology is designed for."""
    for field in ("c_esd_f", "c_pad_f", "c_core_f"):
        v = float(getattr(loading, field))
        if not (0.0 <= v < math.inf):
            raise UnrealizableResponse(f"a {name}'s {field} is finite and 0 or more, not {v!r}")
    r = float(loading.termination_ohm)
    if not (0.0 < r < math.inf):
        raise UnrealizableResponse(f"a {name} is designed against a termination above 0 and finite, not {r!r} ohm")
