"""A phase interpolator from its circuit: summed currents, with linear or sinusoidal weights, and blended CMOS inverters.

Their noise is :mod:`linkelf.core.noise.devices`'s (:func:`~linkelf.core.noise.devices.switched_pair_noise_a2_per_hz`; an RC node's k T / C).

References, cited as [K], [W], [P] and [A] below (paraphrased, never copied):

- [K] R. Kreienkamp et al., "A 10-Gb/s CMOS Clock and Data Recovery Circuit With an Analog Phase Interpolator", IEEE JSSC 40(3), 2005,
  section III: quadrature clocks through four differential pairs on one load, the tails their weights (Fig. 3); weights on a circle for a
  constant step and amplitude, triangular ones as their approximation (Eqs. 1 to 3, Fig. 4).
- [W] D. K. Weinlader, "Precision CMOS Receivers for VLSI Testing Applications", PhD dissertation, Stanford University, 2001, section 3.1 and
  appendix A: two buffers with their outputs tied, their relative strength the weight; the output as two exponentials (Eq. 3.1); its
  linearity against the inputs' spacing over the time constant (Fig. A.3) and with inputs of a finite rise time (Fig. A.5).
- [P] S. Palermo, "CDRs", lecture 18 of ECEN 689, Texas A&M University, 2011, slides 30 to 36: the two weightings and the two circuits.
- [A] E. J. Arenas et al., "A 128 Steps Phase Interpolator Implementation using Coarse and Fine Control Technique", Research Square preprint
  rs-4871170, 2024: the linear weights' code, its nonlinearity at 128 codes (Eqs. 2 and 3, Fig. 5), and a corrected code (Table 1).

**Summed currents** (:class:`CurrentSummingInterpolator`). The clocks at 0, 90, 180 and 270 degrees drive four differential pairs on one
pair of loads R_D. Their tails I_1 to I_4 give the weights a_I = (I_1 - I_2) / I_T and a_Q = (I_3 - I_4) / I_T, so with pairs that are
linear in the clock the output is a_I sin(w t) + a_Q sin(w t - 90 degrees), a sinusoid at the angle atan2(a_Q, a_I). With x the way through
a quadrant,

- ``weights="linear"``: abs(a_I) = 1 - x, abs(a_Q) = x: the angle atan(x / (1 - x)) misses x 90 degrees by up to 4.07 degrees, and the
  amplitude falls to 1 / sqrt(2) midway;
- ``weights="sinusoidal"``: cos and sin of x 90 degrees: the ideal phase and a constant amplitude, for weights a DAC has to round
  (``weight_steps``);
- a table of ``(a_I, a_Q)`` per code, as [A]'s.

A pair is not linear in the clock: its current follows the square law (or tanh), F(v; I), for a device of one width at the tail its code
gives it. So the weight a tail buys depends on the drive: a pair driven well past its V* switches the whole tail, whose fundamental goes as
I; one driven inside it goes as sqrt(I) by the square law, since its g_m does, which bends the phase toward the quadrant's middle. With all
four pairs always on (``always_on``, [K]'s form) a weight is the difference of two such pairs and nearly goes as I, so the bend is mostly
gone. The output here is that current's own: each code's four
currents over a period, their harmonics through the load's R_D / (1 + j w tau), and the rising zero of the sum. Clocks well past V* make the
currents square, and the sum of two square waves a quarter turn apart has its crossing pulled toward theirs: [K] low-passes its clocks for this
reason. The load's pole takes out what it can of the harmonics.

**From the response.** I_T R_D follows from the swing asked: the fundamental of one pair at its full tail, k_1 I_T, through the load at the
clock's rate, so I_T R_D = V_sw sqrt(1 + (w tau)^2) / k_1. Each side of the output holds C_L and one drain of each of the four pairs, each
sized for I_T: R_D = (tau - 4 (rho_dd / w_T) (I_T R_D) / V*) / C_L, refused at the pairs' own time constant. Each side carries half
the tails that are on, on average, and half the differential output about that, so the lowest it goes is V_DD - (R_D sum I_n + A) / 2, A the
output's amplitude; it must leave a tail its V* and the pair's steered device over it sqrt(2) V*; refused where it does not.

**Blended inverters** (:class:`CmosInterpolator`). P clock phases a spacing dt = T / P apart. The code picks two neighbours and drives a
share 1 - alpha of the segments by the earlier and alpha by the later, onto one node. Each segment is an inverter, a switch of resistance
to a rail, so the node sees one resistance R whatever the code, and a source between them:

    tau dv/dt + v = (1 - alpha) A(t) + alpha A(t - dt),    tau = R C,

A a clock's (inverted) edge from rail to rail. For steps, from a settled rail, the output crosses mid-rail at

    t = tau ln(2 (1 - alpha + alpha e^(dt / tau)))        where that is dt or later,
    t = -tau ln(1 - 1 / (2 (1 - alpha)))                  before the later edge,

[W] Eq. 3.1. The spacing over the time constant sets the nonlinearity: near nothing at dt / tau of 0.5 and strong at 2 ([W] Fig. A.3).
With edges that ramp for t_r the current starts gradually and the crossing straightens ([W] Fig. A.5). The ramp's response here is the node's
own, the convolution (t - tau (1 - e^(-t / tau))) / t_r while it ramps; [W] Eq. 3.2, as printed, multiplies the ramp by the step's
exponential instead, which is not a solution of the node's equation; its figure's conclusion stands. The clocks are periodic, so a node
that does not settle in half a period carries the last edge into the next: the crossing is read on the periodic steady state, exact piece by
piece.

**From the response.** Each segment can be on either side, so both sides' switches hang on the node, an n and a p each: R = (tau - 4 (R_sw W)
(C_d / W)) / C_L, refused at the switches' own time constant.

**Power.** Summed currents: V_DD times the tails that are on. Blended inverters: what flows from the supply, V_DD^2 / R times the mean of x (1 -
v) over a period, x the blend of the two clocks and v the output, both over V_DD: the pull-ups' share of the segments times the voltage across
them. It holds the node's charge, C V_DD^2 f, the current between the two sides while they disagree, and a ramped segment's own two
switches conducting together.

**Mismatch.** Each weight is made of equal elements switched in order, ``element_sigma`` the RMS relative error of one; a seed draws them.

**Where the jitter's figure ends.** It is the noise over the slope at the crossing. Blended inverters whose phases are many time constants
apart (from about 8) rest between the two edges, at mid-rail near an even blend: the slope there goes to 0 and the figure past any meaning,
since the output has no edge of its own to time. The nonlinearity is as large there.

**Left out.** Mismatch and skew of the clocks themselves (an I/Q error is a table's second harmonic); the switches' nonlinearity; the tails' and the DACs' settling as the code moves; the limiting buffer after the output, of which
only the crossing is asked; noise on the clocks and the supply.
"""

from __future__ import annotations

import functools
import math
from dataclasses import dataclass, field

import numpy as np

from linkelf.core.noise.devices import switched_pair_noise_a2_per_hz
from linkelf.core.constants import BOLTZMANN_J_PER_K as BOLTZMANN
from linkelf.core.operators.transfer_curves import PAIR_LAWS
from linkelf.core.signal.analog.circuit_contract import UnrealizableResponse
from linkelf.core.signal.analog.interpolator_contract import InterpolatorCircuit, InterpolatorLoading, InterpolatorResponse

__all__ = ["CurrentSummingInterpolator", "CmosInterpolator", "WEIGHTS", "summing_weights"]

#: the weightings a current-summing interpolator knows by name
WEIGHTS = ("linear", "sinusoidal")

#: the points of a period a pair's current is read at, and the harmonics its sum keeps
_POINTS = 4096
_HARMONICS = 129


def _number(name: str, v, *, zero: bool = False, inf: bool = False) -> float:
    x = float(v)
    if math.isnan(x) or x < 0 or (x == 0 and not zero) or (math.isinf(x) and not inf):
        raise ValueError(f"{name} is {'0 or more' if zero else 'above 0'}, not {v!r}")
    return x


def _codes(n, multiple: int) -> int:
    if isinstance(n, bool) or int(n) != n or int(n) < multiple or int(n) % multiple:
        raise ValueError(f"codes_per_turn is a positive multiple of {multiple}, not {n!r}")
    return int(n)


def summing_weights(n_codes: int, weights="linear") -> np.ndarray:
    """The two weights of each code over a turn, shape (N, 2): a_I on the clock at 0 degrees and a_Q on the one at 90, signed (module notes).

    Parameters
    ----------
    n_codes : int
        N, a multiple of 4.
    weights : {"linear", "sinusoidal"} or array_like
        A weighting by name, or the table itself, each weight from -1 to 1.

    Raises
    ------
    ValueError
        A count that is not a multiple of 4, another name, or a table of another shape or past 1.

    Examples
    --------
    >>> summing_weights(8).tolist()[:3]
    [[1.0, 0.0], [0.5, 0.5], [0.0, 1.0]]
    >>> summing_weights(8, "sinusoidal")[1].round(4).tolist()
    [0.7071, 0.7071]
    """
    n = _codes(n_codes, 4)
    if isinstance(weights, str):
        if weights not in WEIGHTS:
            raise ValueError(f"weights is one of {WEIGHTS} or a table of (a_I, a_Q), not {weights!r}")
        q, j = np.divmod(np.arange(n), n // 4)
        x = j / (n // 4)
        near, far = (1.0 - x, x) if weights == "linear" else (np.cos(x * np.pi / 2), np.sin(x * np.pi / 2))
        i = np.choose(q, [near, -far, -near, far])
        return np.stack([i, np.choose(q, [far, near, -far, -near])], axis=1) + 0.0
    t = np.asarray(weights, dtype=float)
    if t.shape != (n, 2) or not np.all(np.abs(t) <= 1.0 + 1e-12):
        raise ValueError(f"a table of weights is one (a_I, a_Q) per code, shape ({n}, 2), each from -1 to 1, not shape {t.shape}")
    return t


def _elements(share: np.ndarray, count: int, sigma: float, rng) -> np.ndarray:
    """The part of a weight's elements switched in for ``share`` of them (0 to 1), each element off by its own draw: the running sum of
    ``count`` elements over their ideal total, read in proportion inside an element."""
    if rng is None or not sigma:
        return share
    run = np.r_[0.0, np.cumsum(1.0 + sigma * rng.standard_normal(count))] / count
    return np.interp(share * count, np.arange(count + 1), run)


@dataclass(frozen=True)
class CurrentSummingInterpolator(InterpolatorCircuit):
    """The current-summing quadrature interpolator (module notes).

    Parameters
    ----------
    codes : int
        N, the codes of a turn, a multiple of 4.
    f_clk_hz : float
        The clocks' frequency, Hz.
    r_d_ohm : float
        R_D, each side's load, ohm.
    c_l_f : float
        C_L, each side's load that is not the interpolator's own, F.
    i_t_a : float
        I_T, a tail at its full weight, A, which sizes its pair.
    v_dd_v : float
        The supply, V.
    weights : {"linear", "sinusoidal"} or array_like, default "linear"
        The two weights per code (:func:`summing_weights`).
    weight_steps : int, optional
        The steps of each weight's DAC from 0 to 1, each weight rounded to the nearest; None: as asked. Linear weights fall on N / 4 steps.
    always_on : bool, default False
        Each weight as the difference of two tails that add to I_T (I_1 + I_2 = I_T), all four pairs always on, as [K]'s; False: only the
        two tails the quadrant needs.
    v_in_v : float, default 0.2
        The clocks' differential amplitude at the pairs, V: well past V* the pairs switch, and the edges they add bend the phase (module
        notes).
    v_star_v : float, default 0.2
        The pairs' V* at the full tail.
    law : {"square", "tanh"}, default "square"
        The pairs' law. By the square law a device of one width has V* = v_star_v sqrt(I / I_T) at a tail I; by tanh V* does not move.
    omega_t_rad_per_s, rho_dd, gamma : float
        The pairs' transit frequency (default infinite), C_dd / C_gg (1) and channel-noise coefficient (2/3).
    tail_v_star_v : float, default 0.2
        V* of the tail sources, which sets their noise.
    element_sigma : float, default 0
        The RMS relative mismatch of one element of a tail's DAC: ``weight_steps``, or N / 4, of them a tail, and twice that with
        ``always_on``, whose tails move by half a weight's step. Each tail draws its own.
    temperature_k : float, default 300

    Raises
    ------
    ValueError
        A value out of its range, or a code whose weights are, or round to, 0.
    UnrealizableResponse
        An output that leaves the tails no headroom.

    Examples
    --------
    128 codes with pairs inside their linear range: linear weights miss by 1.45 steps at most ([A]'s figures imply 1.50 for the same code),
    sinusoidal ones by none:

    >>> r, load = InterpolatorResponse(128, 2.5e9, 40e-12, swing_v=0.3e-3), InterpolatorLoading(20e-15)
    >>> kw = dict(v_dd_v=1.2, law="tanh", v_in_v=1e-3)                          # pairs inside their linear range
    >>> [round(CurrentSummingInterpolator.from_response(r, load, weights=w, **kw).performance().inl_peak_lsb, 2) for w in WEIGHTS]
    [1.45, 0.0]
    """

    codes: int
    f_clk_hz: float
    r_d_ohm: float
    c_l_f: float
    i_t_a: float
    v_dd_v: float
    weights: object = "linear"
    weight_steps: int | None = None
    always_on: bool = False
    v_in_v: float = 0.2
    v_star_v: float = 0.2
    law: str = "square"
    omega_t_rad_per_s: float = math.inf
    rho_dd: float = 1.0
    gamma: float = 2.0 / 3.0
    tail_v_star_v: float = 0.2
    element_sigma: float = 0.0
    temperature_k: float = 300.0

    #: the device class of a device table (:class:`~linkelf.devices.DeviceTable`) its devices are read from
    DEVICE_CLASS = "core"
    #: the device table's figures :meth:`device_from_table` reads, by the keyword each gives
    TABLE_FIGURES = {"v_dd_v": "v_dd", "omega_t_rad_per_s": "omega_T", "rho_dd": "rho_dd", "gamma": "gamma_n"}

    def __post_init__(self):
        put = lambda k, v: object.__setattr__(self, k, v)                                                      # noqa: E731
        put("codes", _codes(self.codes, 4))
        for k in ("f_clk_hz", "r_d_ohm", "c_l_f", "i_t_a", "v_dd_v", "v_in_v", "v_star_v", "rho_dd", "gamma", "tail_v_star_v"):
            put(k, _number(k, getattr(self, k)))
        put("omega_t_rad_per_s", _number("omega_t_rad_per_s", self.omega_t_rad_per_s, inf=True))
        for k in ("element_sigma", "temperature_k"):
            put(k, _number(k, getattr(self, k), zero=True))
        if self.law not in PAIR_LAWS:
            raise ValueError(f"law is one of {PAIR_LAWS}, not {self.law!r}")
        if self.weight_steps is not None and (isinstance(self.weight_steps, bool) or int(self.weight_steps) != self.weight_steps
                                              or self.weight_steps < 1):
            raise ValueError(f"weight_steps is a whole number of 1 or more, not {self.weight_steps!r}")
        w = summing_weights(self.codes, self.weights)
        if not isinstance(self.weights, str):
            put("weights", tuple(map(tuple, w.tolist())))
        if not np.all(np.max(np.abs(self._weights()), axis=1) > 0):
            raise ValueError("a code whose two weights are both 0 has no output" + (
                "" if self.weight_steps is None else f": {self.weight_steps} weight_steps round one away"))
        low, need = float(np.min(self.lowest_output_v())), self.tail_v_star_v + math.sqrt(2) * self.v_star_v
        if low < need:
            raise UnrealizableResponse(
                f"the interpolator has no headroom: its output falls to {low:.4g} V on its {self.v_dd_v:.4g} V supply, and a tail with the pair over "
                f"it needs {need:.4g} V: a smaller swing or time constant, a harder drive, or a higher supply")

    def _weights(self) -> np.ndarray:
        """The two weights of each code, rounded to ``weight_steps``."""
        w = summing_weights(self.codes, self.weights)
        return w if self.weight_steps is None else np.round(w * self.weight_steps) / self.weight_steps

    @classmethod
    def device_from_table(cls, table, device_class: str | None = None, *, temperature_k: float = 300.0) -> dict:
        """:meth:`from_response`'s device keywords from a device table: the figures :attr:`TABLE_FIGURES` names. The biases are
        the design's choice, not the table's.

        Raises
        ------
        MissingFigureError
            A figure the table's class lacks, named with the table and the class.
        """
        name = cls.DEVICE_CLASS if device_class is None else device_class
        return {k: table.value(name, f) for k, f in cls.TABLE_FIGURES.items()} | {"temperature_k": float(temperature_k)}

    @classmethod
    def from_response(cls, response: InterpolatorResponse, loading: InterpolatorLoading, *, v_dd_v: float, **device) -> "CurrentSummingInterpolator":
        """The interpolator whose output has ``response.tau_s`` and ``response.swing_v`` on ``loading`` (module notes).

        Raises
        ------
        UnrealizableResponse
            A time constant at or below the pairs' own (self-loading), or an output that would leave the tails no headroom.
        ValueError
            No swing, or a value out of its range.
        """
        if response.swing_v is None:
            raise ValueError("a current-summing interpolator's swing is its response's: give swing_v")
        tau, c_l = _number("tau_s", response.tau_s), _number("c_l_f", getattr(loading, "c_l_f", loading))
        swing, w = _number("swing_v", response.swing_v), 2 * math.pi * _number("f_clk_hz", response.f_clk_hz)
        probe = cls(response.codes_per_turn, response.f_clk_hz, 1.0, c_l, 1e-12, v_dd_v, **device)         # its checks, and the pair's fundamental
        ir = swing * math.sqrt(1 + (w * tau) ** 2) / probe.fundamental
        t_self = 4 * probe.rho_dd / probe.omega_t_rad_per_s * ir / probe.v_star_v
        if t_self >= tau:
            raise UnrealizableResponse(
                f"the interpolator's four pairs settle in {t_self * 1e12:.4g} ps on their own drains, at or past the {tau * 1e12:.4g} ps asked: no "
                "current gives it (self-loading): a smaller swing, a larger V*, or faster devices")
        r = (tau - t_self) / c_l
        return cls(response.codes_per_turn, response.f_clk_hz, r, c_l, ir / r, v_dd_v, **device)

    # ------------------------------------------------------------------ the node

    @property
    def node_c_f(self) -> float:
        """Each side's whole capacitance, F: the load and one drain of each of the four pairs."""
        return self.c_l_f + 4 * self.rho_dd * self.i_t_a / self.v_star_v / self.omega_t_rad_per_s

    @property
    def tau_s(self) -> float:
        """The output's time constant, s."""
        return self.r_d_ohm * self.node_c_f

    @property
    def fundamental(self) -> float:
        """k_1, the fundamental of a pair's current at its full tail over that tail."""
        return float(abs(self._pair_harmonics(np.array([1.0]))[0, 1]))

    @property
    def response(self) -> InterpolatorResponse:
        wt = 2 * math.pi * self.f_clk_hz * self.tau_s
        return InterpolatorResponse(self.codes, self.f_clk_hz, self.tau_s,
                                    self.fundamental * self.i_t_a * self.r_d_ohm / math.sqrt(1 + wt * wt))

    def _law(self, share: np.ndarray, v: np.ndarray):
        """A pair's normalized drive u, current i / I and slope at tails ``share`` of I_T, on the clock samples ``v``."""
        s = np.asarray(share, dtype=float)[:, None]
        v_star = self.v_star_v * (np.sqrt(np.maximum(s, 1e-300)) if self.law == "square" else np.ones_like(s))
        with np.errstate(over="ignore"):
            u = v[None, :] / v_star
        if self.law == "tanh":
            return u, np.tanh(u)
        u = np.clip(u, -math.sqrt(2), math.sqrt(2))
        return u, 0.5 * u * np.sqrt(np.maximum(4.0 - u * u, 0.0))

    def _clock(self) -> np.ndarray:
        return self.v_in_v * np.sin(2 * np.pi * np.arange(_POINTS) / _POINTS)

    def _pair_harmonics(self, share) -> np.ndarray:
        """Each pair's current's harmonics over I_T, as i(t) = Im sum_k c_k e^(j k w t), at tails ``share`` of I_T, shape (n, harmonics)."""
        s = np.asarray(share, dtype=float)
        i = s[:, None] * self._law(s, self._clock())[1]
        c = 2j * np.fft.rfft(i, axis=1)[:, :_HARMONICS] / _POINTS
        return np.where(np.arange(_HARMONICS) % 2 == 1, c, 0.0)                    # an odd law of a sine: the odd ones alone

    def tails(self, seed=None) -> np.ndarray:
        """The four tails of each code over I_T, shape (N, 4), on the clocks at 0, 180, 90 and 270 degrees; ``seed`` draws the elements'
        mismatch."""
        w = self._weights()
        pairs = []
        for a in w.T:
            pairs += [(1 + a) / 2, (1 - a) / 2] if self.always_on else [np.maximum(a, 0.0), np.maximum(-a, 0.0)]
        rng = None if seed is None else np.random.default_rng(seed)
        count = (self.weight_steps or self.codes // 4) * (2 if self.always_on else 1)          # (1 +- a) / 2 moves by half a weight's step
        return np.stack([_elements(p, count, self.element_sigma, rng) for p in pairs], axis=1)

    def lowest_output_v(self) -> np.ndarray:
        """How low either side of the output goes at each code, V: the supply less the tails' mean drop, half of them a side, and half the
        differential amplitude."""
        return self.v_dd_v - 0.5 * (self.i_t_a * self.r_d_ohm * np.sum(self.tails(), axis=1) + self.amplitude_v())

    def _output(self, seed=None) -> np.ndarray:
        """The output's harmonics at each code, V, v(t) = Im sum_k c_k e^(j k w t), shape (N, harmonics)."""
        t = self.tails(seed)
        k = np.arange(_HARMONICS)
        shares, at = np.unique(t, return_inverse=True)
        h = self._pair_harmonics(shares)[at.reshape(t.shape)]                       # (N, 4, harmonics)
        turn = np.exp(-2j * np.pi * np.array([0.0, 0.5, 0.25, 0.75])[:, None] * k[None, :])
        z = self.r_d_ohm / (1 + 2j * np.pi * self.f_clk_hz * self.tau_s * k)
        return self.i_t_a * np.sum(h * turn[None], axis=1) * z[None]

    def _crossings(self, c: np.ndarray) -> np.ndarray:
        """The rising zero of each row of harmonics nearest its fundamental's, in turns: bracketed on the sampled output, then halved. A pair
        driven well past V* on a fast node leaves flat steps, where a slope's own search would leave for another zero."""
        k = np.arange(c.shape[1])
        w = self._wave(c)
        n = w.shape[1]
        rises = (w < 0) & (np.roll(w, -1, axis=1) >= 0)
        if not np.all(rises.any(axis=1)):
            raise UnrealizableResponse("the interpolator's output does not cross its middle at every code")
        x0 = -np.angle(c[:, 1]) / (2 * np.pi)
        at = (np.arange(n) + 0.5) / n - x0[:, None]
        away = np.where(rises, np.abs(at - np.round(at)), np.inf)
        lo = np.argmin(away, axis=1) / n
        hi = lo + 1.0 / n
        for _ in range(48):
            mid = 0.5 * (lo + hi)
            below = np.sum((c * np.exp(2j * np.pi * k[None, :] * mid[:, None])).imag, axis=1) < 0
            lo, hi = np.where(below, mid, lo), np.where(below, hi, mid)
        return 0.5 * (lo + hi)

    def phases_turn(self, seed=None) -> np.ndarray:
        x = np.unwrap(self._crossings(self._output(seed)), period=1.0)
        return x - x[0]

    def _wave(self, c: np.ndarray) -> np.ndarray:
        t = np.arange(1024) / 1024
        return (c @ np.exp(2j * np.pi * np.outer(np.arange(c.shape[1]), t))).imag

    def amplitude_v(self) -> np.ndarray:
        w = self._wave(self._output())
        return 0.5 * (w.max(axis=1) - w.min(axis=1))

    def slope_v_per_s(self) -> np.ndarray:
        c = self._output()
        k = np.arange(c.shape[1])
        e = c * np.exp(2j * np.pi * k[None, :] * self._crossings(c)[:, None])
        return np.sum((2 * np.pi * self.f_clk_hz * k * e).real, axis=1)

    def noise_rms_v(self) -> np.ndarray:
        """Its own noise at each code, V RMS differential: the loads' and the pairs' currents
        (:func:`~linkelf.core.noise.devices.switched_pair_noise_a2_per_hz`), their density averaged over the clock's period, through the
        output's pole. The average stands for the crossing's own where the node's memory is a good part of the period, as an
        interpolator's is."""
        t = self.tails()
        shares, at = np.unique(t, return_inverse=True)
        u, f = self._law(shares, self._clock())
        s = switched_pair_noise_a2_per_hz(shares[:, None] * self.i_t_a, f, self.v_star_v * (np.sqrt(shares)[:, None] if self.law == "square" else 1.0),
                                          law=self.law, gamma=self.gamma, tail_v_star_v=self.tail_v_star_v, temperature_k=self.temperature_k)
        pairs = np.mean(s, axis=1)[at.reshape(t.shape)].sum(axis=1)
        loads = 8 * BOLTZMANN * self.temperature_k / self.r_d_ohm
        return np.sqrt((loads + pairs) * self.r_d_ohm ** 2 / (4 * self.tau_s))

    def power_w(self) -> np.ndarray:
        """The tails that are on, from the supply, W at each code."""
        return self.v_dd_v * self.i_t_a * np.sum(self.tails(), axis=1)

    def values(self) -> tuple:
        return (("r_d_ohm", self.r_d_ohm, "ohm"), ("i_t_a", self.i_t_a, "A"), ("g_m_s", self.i_t_a / self.v_star_v, "S"),
                ("node_c_f", self.node_c_f, "F"), ("c_l_f", self.c_l_f, "F"), ("tau_s", self.tau_s, "s"))


@dataclass(frozen=True)
class CmosInterpolator(InterpolatorCircuit):
    """The CMOS inverter interpolator (module notes): segments of two neighbouring clock phases on one node.

    Parameters
    ----------
    codes : int
        N, the codes of a turn, a multiple of ``phases``.
    f_clk_hz : float
        The clocks' frequency, Hz.
    r_ohm : float
        R, the output's resistance with every segment that is on, ohm.
    c_l_f : float
        C_L, the output's load that is not the interpolator's own, F.
    v_dd_v : float
        The supply, the output's swing, V.
    phases : int, default 8
        P, the clock phases of a turn, evenly spaced: 4 or more.
    rise_s : float, default 0
        t_r, the clocks' edges' ramp from rail to rail at the segments' gates, s; 0: steps, the worst case. At most half a period.
    r_sw_w, c_d_per_w, c_g_per_w : float, default 0
        A switch's switching resistance times its width, ohm m, and its drain and gate capacitance per width, F/m.
    element_sigma : float, default 0
        The RMS relative mismatch of one segment's strength.
    temperature_k : float, default 300

    Raises
    ------
    ValueError
        A value out of its range.

    Examples
    --------
    [W]'s worst case, steps: the crossing's nonlinearity at a spacing of half the time constant and of twice it:

    >>> t = 1 / 2.5e9
    >>> [round(CmosInterpolator(128, 2.5e9, 1e3, t / 8 / x / 1e3, 1.0).performance().inl_peak_lsb, 2) for x in (0.5, 2.0)]
    [0.66, 2.47]
    """

    codes: int
    f_clk_hz: float
    r_ohm: float
    c_l_f: float
    v_dd_v: float
    phases: int = 8
    rise_s: float = 0.0
    r_sw_w: float = 0.0
    c_d_per_w: float = 0.0
    c_g_per_w: float = 0.0
    element_sigma: float = 0.0
    temperature_k: float = 300.0

    #: the device class of a device table its devices are read from
    DEVICE_CLASS = "core"
    #: the device table's figures :meth:`device_from_table` reads, by the keyword each gives
    TABLE_FIGURES = {"v_dd_v": "v_dd", "r_sw_w": "r_sw_w", "c_d_per_w": "c_d_per_w", "c_g_per_w": "c_g_per_w"}
    device_from_table = CurrentSummingInterpolator.__dict__["device_from_table"]

    def __post_init__(self):
        put = lambda k, v: object.__setattr__(self, k, v)                                                      # noqa: E731
        if isinstance(self.phases, bool) or int(self.phases) != self.phases or self.phases < 4:
            raise ValueError(f"phases is a whole number of 4 or more, not {self.phases!r}")
        put("phases", int(self.phases))
        put("codes", _codes(self.codes, self.phases))
        for k in ("f_clk_hz", "r_ohm", "c_l_f", "v_dd_v"):
            put(k, _number(k, getattr(self, k)))
        for k in ("rise_s", "r_sw_w", "c_d_per_w", "c_g_per_w", "element_sigma", "temperature_k"):
            put(k, _number(k, getattr(self, k), zero=True))
        if self.rise_s > 0.5 / self.f_clk_hz:
            raise ValueError(f"the clocks' edges ramp for {self.rise_s:.4g} s, past half their period, {0.5 / self.f_clk_hz:.4g} s")

    @classmethod
    def from_response(cls, response: InterpolatorResponse, loading: InterpolatorLoading, *, v_dd_v: float, r_sw_w: float = 0.0,
                      c_d_per_w: float = 0.0, **device) -> "CmosInterpolator":
        """The interpolator whose output has ``response.tau_s`` on ``loading`` (module notes).

        Raises
        ------
        UnrealizableResponse
            A time constant at or below its switches' own (self-loading), or a swing asked that is not its supply.
        ValueError
            A value out of its range.
        """
        if response.swing_v is not None and not math.isclose(response.swing_v, v_dd_v, rel_tol=1e-9):
            raise UnrealizableResponse(f"a CMOS interpolator swings its supply, {v_dd_v:.4g} V, not {response.swing_v:.4g} V")
        tau, c_l = _number("tau_s", response.tau_s), _number("c_l_f", getattr(loading, "c_l_f", loading))
        t_self = 4 * _number("r_sw_w", r_sw_w, zero=True) * _number("c_d_per_w", c_d_per_w, zero=True)
        if t_self >= tau:
            raise UnrealizableResponse(
                f"the interpolator's own switches settle in {t_self * 1e12:.4g} ps (both sides' n and p drains on the node), at or past the "
                f"{tau * 1e12:.4g} ps asked: no width gives it (self-loading): faster devices, or a slower output")
        return cls(response.codes_per_turn, response.f_clk_hz, (tau - t_self) / c_l, c_l, v_dd_v, r_sw_w=r_sw_w, c_d_per_w=c_d_per_w, **device)

    # ------------------------------------------------------------------ the node

    @property
    def width_m(self) -> float:
        """The width of one kind of switch (n or p) on one side, all its segments together, m."""
        return self.r_sw_w / self.r_ohm

    @property
    def node_c_f(self) -> float:
        """The output's whole capacitance, F: the load and both sides' n and p drains."""
        return self.c_l_f + 4 * self.c_d_per_w * self.width_m

    @property
    def tau_s(self) -> float:
        """The output's time constant, s."""
        return self.r_ohm * self.node_c_f

    @property
    def spacing_s(self) -> float:
        """dt, the spacing of the clock phases, s."""
        return 1.0 / (self.phases * self.f_clk_hz)

    @property
    def input_load_f(self) -> float:
        """What one side's segments, all on, present to their clock, F."""
        return 2 * self.c_g_per_w * self.width_m

    @property
    def response(self) -> InterpolatorResponse:
        return InterpolatorResponse(self.codes, self.f_clk_hz, self.tau_s, self.v_dd_v)

    def later_share(self, seed=None) -> np.ndarray:
        """alpha, the share of the later phase, at each code of one spacing; ``seed`` draws the segments' mismatch."""
        n = self.codes // self.phases
        a = np.arange(n) / n
        if seed is None or not self.element_sigma:
            return a
        g = 1.0 + self.element_sigma * np.random.default_rng(seed).standard_normal(n)
        return np.r_[0.0, np.cumsum(g[:-1])] / np.sum(g)

    @functools.cached_property
    def _source(self) -> tuple:
        """One period of the two clocks from the earlier's rising edge: the breakpoints, and each clock's value at each piece's start and end
        (0 to 1)."""
        t, r, d = 1.0 / self.f_clk_hz, self.rise_s, self.spacing_s
        edges = np.array([0.0, r, t / 2, t / 2 + r])
        at = np.unique(np.round(np.r_[np.mod(np.r_[edges, edges + d], t), 0.0, t] / t, 14)) * t
        mid = 0.5 * (at[1:] + at[:-1])
        if not r:                                                                   # steps: constant pieces
            a, b = ((np.mod(mid - x, t) < t / 2).astype(float) for x in (0.0, d))
            return at, a, a, b, b

        def clock(x):
            return np.interp(np.mod(x, t), [0.0, r, t / 2, t / 2 + r, t], [0.0, 1.0, 1.0, 0.0, 0.0])
        half = 0.5 * np.diff(at)
        out = []
        for x in (0.0, d):                                                          # a line through each piece: its middle and its slope
            m, q = clock(mid - x), (clock(mid + 0.5 * half - x) - clock(mid - 0.5 * half - x))
            out += [m - q, m + q]
        return at, *out

    def _solve(self, alpha: float) -> tuple:
        """``(the rising crossing of mid-rail, s from the earlier edge; the slope there, 1/s; the highest and lowest output; the mean of
        x (1 - v))`` of the periodic steady state, over V_DD."""
        at, a0, a1, b0, b1 = self._source
        tau = self.tau_s
        x0, x1 = (1 - alpha) * a0 + alpha * b0, (1 - alpha) * a1 + alpha * b1
        dt = np.diff(at)
        s = (x1 - x0) / dt
        decay = np.exp(-dt / tau)
        # on a piece the output is x0 + s (t - tau) + k e^(-t / tau): v_end = x1 - s tau + (v0 - x0 + s tau) decay
        gain, off = 1.0, 0.0
        for i in range(dt.size):
            gain, off = gain * decay[i], off * decay[i] + x1[i] - s[i] * tau - (x0[i] - s[i] * tau) * decay[i]
        v = np.empty(dt.size + 1)
        v[0] = off / (1.0 - gain)
        for i in range(dt.size):
            v[i + 1] = x1[i] - s[i] * tau + (v[i] - x0[i] + s[i] * tau) * decay[i]
        tops, supply = list(v), 0.0
        for i in range(dt.size):
            k, h, e, rest = v[i] - x0[i] + s[i] * tau, dt[i], decay[i], -math.expm1(-dt[i] / tau)
            if s[i] and k / (s[i] * tau) > 1.0 and tau * math.log(k / (s[i] * tau)) < h:                       # a turn inside a ramp
                tops.append(x0[i] + s[i] * tau * math.log(k / (s[i] * tau)))
            y0 = x0[i] - s[i] * tau                                                        # v = y0 + s t + k e^(-t / tau)
            xy = x0[i] * y0 * h + s[i] * (x0[i] + y0) * h * h / 2 + s[i] ** 2 * h ** 3 / 3 + k * (
                x0[i] * tau * rest + s[i] * tau * (tau * rest - h * e))
            supply += (x0[i] + x1[i]) * h / 2 - xy
        rises = [i for i in range(dt.size) if v[i] < 0.5 <= v[i + 1]]
        if not rises:
            raise UnrealizableResponse(
                f"the interpolator's output does not cross mid-rail: its {tau * 1e12:.4g} ps time constant leaves it between {v.min():.3g} and "
                f"{v.max():.3g} of the supply")
        i = rises[0]
        k = v[i] - x0[i] + s[i] * tau
        lo, hi = 0.0, dt[i]
        f = lambda t: x0[i] + s[i] * (t - tau) + k * math.exp(-t / tau) - 0.5                                    # noqa: E731
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
            if hi - lo <= 1e-16 * at[-1]:
                break
        t = 0.5 * (lo + hi)
        return at[i] + t, s[i] - k / tau * math.exp(-t / tau), float(max(tops)), float(min(tops)), supply / at[-1]

    @functools.cached_property
    def _codes_solved(self) -> np.ndarray:
        return np.array([self._solve(a) for a in self.later_share()])

    def _whole_turn(self, one: np.ndarray) -> np.ndarray:
        return np.tile(one, self.phases)

    def phases_turn(self, seed=None) -> np.ndarray:
        t = self._codes_solved[:, 0] if seed is None or not self.element_sigma else np.array([self._solve(a)[0] for a in self.later_share(seed)])
        x = (t[None, :] + np.arange(self.phases)[:, None] * self.spacing_s).ravel() * self.f_clk_hz
        return x - x[0]

    def amplitude_v(self) -> np.ndarray:
        s = self._codes_solved
        return self._whole_turn(0.5 * (s[:, 2] - s[:, 3]) * self.v_dd_v)

    def slope_v_per_s(self) -> np.ndarray:
        return self._whole_turn(self._codes_solved[:, 1] * self.v_dd_v)

    def noise_rms_v(self) -> np.ndarray:
        """sqrt(k T / C) at every code: one resistance at one temperature on the node, V RMS."""
        return np.full(self.codes, math.sqrt(BOLTZMANN * self.temperature_k / self.node_c_f))

    def power_w(self) -> np.ndarray:
        """What it draws from the supply, W at each code (module notes)."""
        return self._whole_turn(self.v_dd_v ** 2 / self.r_ohm * self._codes_solved[:, 4])

    def values(self) -> tuple:
        return (("r_ohm", self.r_ohm, "ohm"), ("width_m", self.width_m, "m"), ("node_c_f", self.node_c_f, "F"), ("c_l_f", self.c_l_f, "F"),
                ("tau_s", self.tau_s, "s"), ("input_load_f", self.input_load_f, "F"))
