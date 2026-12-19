"""Detection: the PIN photodetector, field in and current out, with its equivalent circuit.
"""

from __future__ import annotations

import dataclasses
import functools

from dataclasses import dataclass, field

import numpy as np
from scipy import signal

from linkelf.blocks.base import Block, Knob, ProcessResult
from linkelf.blocks.linear import RationalFilter
from linkelf.blocks.stages import Filter, Source, TransferCurve
from linkelf.core.signal.optical.field import ELEMENTARY_CHARGE_C, field_power_w
from linkelf.core.signal.optical.photodetector import (TRANSIT_FORMS, UNIFORM_TRANSIT_F3DB_TAU, transit_bandwidth_hz,
                                                       transit_for_total_bandwidth, transit_response)
from linkelf.core.noise.optical.shot import shot_noise_density_a2_per_hz
from linkelf.core.noise.streams import noise_read, white_noise_new
from linkelf.core.types import Chunk, SettingUpdate, TimeBase
from linkelf.blocks.optical.common import (OpticalNoise, _OpticalPower, _PowerReport, _check_grid, _field_chunk,
                                           _filtered, _pole)
from linkelf.warn import LinkElfWarning

__all__ = ["Photodetector", "FrontEndDoubleCountWarning"]


class FrontEndDoubleCountWarning(LinkElfWarning):
    """A photodiode's or a TIA's front end given in two places, so a capacitance or a response may be counted twice.
    A link warns when it is built, for each of these pairings:

    - a :class:`Photodetector` in its lumped form (``bandwidth_hz``, "RC and transit time as one") ahead of a network section whose
      source port carries a capacitance: the RC is in the pole and again in the port;
    - a :class:`Photodetector` given its circuit (``c_pd_f``) ahead of a section whose source port's capacitance or resistance is not
      the circuit's: build the port with :meth:`Photodetector.output_circuit`;
    - a TIA built from its circuit with the photodiode's capacitance in it (``c_pd_f`` above 0) behind a
      photodiode that holds its own (``c_pd_f``) or a source port with a capacitance: C_pd in two places;
    - a TIA whose figures were quoted with a source (:class:`~linkelf.blocks.analog.Tia` ``quoted_source``) at the end of a
      section that models one: its figures already hold the source they were quoted with, and where the link's differs they do not
      transfer;
    - a :class:`Photodetector` in its lumped form (``bandwidth_hz`` with neither ``c_pd_f`` nor ``transit_time_s``: its pole holds
      its RC) before a TIA built from its circuit with the photodiode's capacitance in it, with or without a
      section between: C_pd in the pole and in the circuit;
    - a :class:`Photodetector` in its lumped form driving a behavioural TIA with a ``quoted_source`` directly, no section between:
      the diode's RC is in its pole and the quoted figures hold the source's capacitance.

    Each is said once per link and photodiode.
    """


@dataclass
class Photodetector(_OpticalPower, Block):
    """A PIN photodiode: field in, current out. The square law, the diode's response, its dark current and shot noise, and, given
    its circuit, its output port.

    i(t) = h_pd * (R sum_p |E_p(t)|^2 + i_shot(t)) + I_d: the square law sums the power of every polarization component
    (:func:`~linkelf.core.signal.optical.photodetector.photocurrent_a`), shot noise is drawn per sample from the instantaneous
    noiseless current of the junction, i = R sum_p |E_p|^2 + I_d, before the diode's response: Gaussian with variance 2 q i B,
    B = fs / 2 the band of the samples (:func:`~linkelf.core.noise.optical.shot.shot_noise_density_a2_per_hz`), so it is larger
    on the higher levels; the block's response h_pd then filters the photocurrent and its shot noise together, and the
    dark current adds. The junction's shot current passes the same response as the signal, so at the output its one-sided
    density is 2 q i |H_pd(f)|^2 and its variance 2 q i times the integral of |H_pd|^2 over 0 to fs / 2.
    The pole is the run's sampled one, so the variance is a little below the analog pole's 2 q i (pi / 2) f_3dB:
    with a 40 GHz pole at 53.125 GBd, 0.77 of it at 8 samples per UI, 0.87 at 16, 0.93 at 32 and 0.96 at 64. What follows,
    the :class:`~linkelf.blocks.analog.Tia`, shapes it further as it shapes the signal. The output is a ``"waveform"`` chunk
    in A.

    **Two forms**:

    - **lumped**, ``bandwidth_hz`` alone: one pole, the RC and the transit time as one, for a link where nothing models the diode's
      load (a behavioural TIA right after it). As before, to the bit.
    - **its circuit**, ``c_pd_f`` given: the block's response is the carriers' transit term alone
      (:func:`~linkelf.core.signal.optical.photodetector.transit_response`), and the output circuit, C_PD and R_sh across the source
      and R_PD in series, is the source end of the network section after it (:meth:`output_circuit`: a Norton
      :class:`~linkelf.blocks.network.TxPort` and a series piece), where the RC forms with whatever follows: bond wires, a package,
      the TIA's input. ``bandwidth_hz`` is then the whole diode's bandwidth into ``bandwidth_load_ohm``, RC included, the figure a
      data sheet states, and the transit term is solved from it exactly
      (:func:`~linkelf.core.signal.optical.photodetector.transit_for_total_bandwidth`); or the transit time is given,
      ``transit_time_s``. With neither the diode has no transit term.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    responsivity_a_per_w : float, default 1
        R in A/W; :func:`~linkelf.core.signal.optical.photodetector.quantum_responsivity_a_per_w` gives it from a quantum efficiency.
    bandwidth_hz : float, optional
        Lumped: the diode's pole, RC and transit time as one. With ``c_pd_f``: the whole diode's -3 dB bandwidth into
        ``bandwidth_load_ohm``, RC included. None: none.
    dark_current_a : float, default 0
        I_d, which carries shot noise as the photocurrent does.
    shot_noise : bool, default True
        Whether the shot noise it declares is realized.
    c_pd_f : float, optional, keyword only
        The junction capacitance C_PD: the circuit form. It lives in :meth:`output_circuit`'s port, not in the block's response.
    r_sh_ohm : float, default inf, keyword only
        The shunt resistance R_sh across the source (finite for :meth:`output_circuit`: a Norton port needs one).
    r_pd_ohm : float, default 0, keyword only
        The series contact and spreading resistance R_PD: a series piece after the port (:meth:`output_circuit`).
    transit_time_s : float, optional, keyword only
        The carriers' transit time tau, in place of a stated total. Without ``c_pd_f`` too: the transit term alone, the RC elsewhere
        (a TIA's circuit at its pin).
    transit_form : {"pole", "uniform"}, default "pole", keyword only
        The transit term's form (:func:`~linkelf.core.signal.optical.photodetector.transit_response`): one pole, rational, as a
        stated total is fitted; or the exact response of uniform generation, a triangle of length tau, run as a short FIR on the grid.
    bandwidth_load_ohm : float, default 50, keyword only
        With ``c_pd_f`` and ``bandwidth_hz``: the load the bandwidth was stated into (a data sheet's is 50 ohm).

    Attributes
    ----------
    transit_hz : float or None
        The transit term's -3 dB frequency, solved or given; None in the lumped form and with no transit term.
    pole : RationalFilter or None
        The one-pole response on the grid: the lumped form's at ``bandwidth_hz``, or the transit term's in the pole form; None
        with no response (no bandwidth, or the uniform form, whose transit term is an FIR).

    Raises
    ------
    ValueError
        A negative responsivity or dark current; ``bandwidth_hz`` and ``transit_time_s`` together; an unknown transit form; a
        circuit value out of range; a stated total the output circuit alone cannot reach
        (:func:`~linkelf.core.signal.optical.photodetector.transit_for_total_bandwidth`); a pole at or above the grid's Nyquist
        frequency.

    Notes
    -----
    The current that sets the shot noise is the square law's own with the dark current, before the response, so it is never below
    0. With no response the noise is white to fs / 2. The Gaussian form holds while a sample
    holds many electrons, i / (q fs) >> 1 (:mod:`linkelf.core.noise.optical.shot`).

    **Where each element lives**: the transit term in this block, before the section; C_PD and R_sh in the Norton
    port that heads the section and R_PD a series piece after it (:meth:`output_circuit`); bond wires, pads and packages network
    pieces after those; the TIA's input its own port (a circuit TIA's Z_in(f), :meth:`Tia.from_shunt_feedback
    <linkelf.blocks.analog.Tia.from_shunt_feedback>` with ``port``). Each once: a link warns of a capacitance placed twice
    (:class:`FrontEndDoubleCountWarning`). The thermal noise of R_sh, R_PD and lossy pieces is the passive front end's, which a
    pin-form circuit TIA takes at its pin (its ``front_end_temperature_k``); this block realizes shot noise only.

    Not modelled: the junction capacitance's dependence on bias (at most 0.014 dB on the pluggables), an APD's gain and excess
    noise, an optical preamplifier's ASE, saturation (S. Palermo, "Photodetectors", lecture 3 of ECEN 689, Texas A&M University,
    2022, slides 16 to 26; :mod:`linkelf.core.signal.optical.photodetector`).

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
    >>> pd = Photodetector("pd", tb, responsivity_a_per_w=0.8, dark_current_a=1e-8, shot_noise=False)
    >>> x = Chunk(np.full((2, 3), np.sqrt(0.5e-3) + 0j), 0, tb, "field", "sqrt(W)", carrier_hz=229e12)
    >>> out = pd.process(x, pd.init_state(tb, np.random.default_rng(1))).out
    >>> out.kind, out.unit, np.round(out.values * 1e3, 9).tolist()
    ('waveform', 'A', [0.80001, 0.80001, 0.80001])

    Its circuit: 50 GHz into 50 ohm with 40 fF and 10 kohm puts its transit pole at 75.55 GHz, and its port holds the RC:

    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)
    >>> pd = Photodetector("pd", tb, 0.8, 50e9, c_pd_f=40e-15, r_sh_ohm=1e4)
    >>> round(pd.transit_hz / 1e9, 2), [type(b).__name__ for b in pd.output_circuit("pd_out")]
    (75.55, ['TxPort'])
    """

    name: str
    timebase: TimeBase
    responsivity_a_per_w: float = 1.0
    bandwidth_hz: float | None = None
    dark_current_a: float = 0.0
    shot_noise: bool = True
    c_pd_f: float | None = field(default=None, kw_only=True)
    r_sh_ohm: float = field(default=np.inf, kw_only=True)
    r_pd_ohm: float = field(default=0.0, kw_only=True)
    transit_time_s: float | None = field(default=None, kw_only=True)
    transit_form: str = field(default="pole", kw_only=True)
    bandwidth_load_ohm: float = field(default=50.0, kw_only=True)
    views = frozenset({"process"})
    KNOBS = (Knob("responsivity_a_per_w", "value", "A/W"), Knob("bandwidth_hz", "value", "Hz"), Knob("dark_current_a", "value", "A"),
             Knob("shot_noise", "flag"))
    input_kinds = frozenset({"field"})
    input_domain = "field"
    output_domain = "A"
    pole: RationalFilter | None = field(init=False, repr=False)
    transit_hz: float | None = field(init=False, default=None)
    _fir: np.ndarray | None = field(init=False, default=None, repr=False)

    def __post_init__(self):
        if self.responsivity_a_per_w < 0 or self.dark_current_a < 0:
            raise ValueError(f"{self.name}: responsivity_a_per_w and dark_current_a cannot be negative")
        if self.transit_form not in TRANSIT_FORMS:
            raise ValueError(f"{self.name}: transit_form is one of {TRANSIT_FORMS}, not {self.transit_form!r}")
        if self.bandwidth_hz is not None and self.transit_time_s is not None:
            raise ValueError(f"{self.name}: give the stated bandwidth (bandwidth_hz) or the transit time (transit_time_s), not both")
        circuit = self.c_pd_f is not None
        if circuit and not (self.c_pd_f >= 0 and self.r_sh_ohm > 0 and self.r_pd_ohm >= 0 and self.bandwidth_load_ohm >= 0):
            raise ValueError(f"{self.name}: c_pd_f and r_pd_ohm must not be negative, r_sh_ohm and bandwidth_load_ohm above 0 and 0 or "
                             "more")
        if not circuit and (self.r_sh_ohm != np.inf or self.r_pd_ohm != 0.0):
            raise ValueError(f"{self.name}: r_sh_ohm and r_pd_ohm are the circuit's: give c_pd_f with them")
        self.pole, self._fir, self.transit_hz = None, None, None
        if not circuit and self.transit_time_s is None:            # the lumped form, as it was
            self.pole = _pole(self.bandwidth_hz, self.timebase, f"{self.name}.bandwidth")
            return
        if self.transit_time_s is not None:
            tau = float(self.transit_time_s)
            if not tau > 0:
                raise ValueError(f"{self.name}: transit_time_s must be above 0")
            self.transit_hz = transit_bandwidth_hz(form=self.transit_form, transit_time_s=tau)
        elif self.bandwidth_hz is not None:
            solved = transit_for_total_bandwidth(float(self.bandwidth_hz), c_pd_f=float(self.c_pd_f), r_sh_ohm=float(self.r_sh_ohm),
                                                 r_pd_ohm=float(self.r_pd_ohm), load_ohm=float(self.bandwidth_load_ohm),
                                                 form=self.transit_form)
            if self.transit_form == "pole":
                self.transit_hz = solved
            else:
                tau = solved
                self.transit_hz = transit_bandwidth_hz(form="uniform", transit_time_s=tau)
        else:
            return                                                   # the circuit with no transit term
        if self.transit_form == "pole":
            self.pole = _pole(self.transit_hz, self.timebase, f"{self.name}.transit")
        else:
            self._fir = _uniform_fir(tau, self.timebase.dt_s)

    def output_circuit(self, port: str = "pd_out", series: str | None = None) -> list:
        """The diode's output circuit as the head of the network section after it: a Norton
        :class:`~linkelf.blocks.network.TxPort` of R_sh and C_PD named ``port``, and, with R_PD above 0, a series piece of R_PD on the
        one leg, named ``series`` (default ``"<port>_rpd"``). Place them right after the block, before any bond or package.

        Raises
        ------
        ValueError
            The lumped form (no ``c_pd_f``), or an infinite R_sh: a Norton port needs a resistance across it.
        """
        from linkelf.blocks.network import SeriesImpedance, TxPort

        if self.c_pd_f is None:
            raise ValueError(f"{self.name}: the lumped form has no output circuit; give c_pd_f (and r_sh_ohm, r_pd_ohm)")
        if not np.isfinite(self.r_sh_ohm):
            raise ValueError(f"{self.name}: a Norton port needs a finite resistance across it; give r_sh_ohm (a PIN diode's is "
                             "kilohms to gigohms)")
        out = [TxPort(port, r_ohm=float(self.r_sh_ohm), c_f=float(self.c_pd_f), kind="norton")]
        if self.r_pd_ohm > 0:
            out.append(SeriesImpedance(series or f"{port}_rpd", r_ohm=float(self.r_pd_ohm), per_leg=True))
        return out

    def response(self, f_hz) -> np.ndarray:
        """The block's own response on ``f_hz`` as the run samples it: the lumped pole, or the transit term (the RC is the section's).
        1 where it has none."""
        f = np.asarray(f_hz, dtype=float)
        if self.pole is not None:
            return self.pole._h(f)
        if self._fir is not None:
            return _fir_response(self._fir, f, self.timebase.dt_s)
        return np.ones(f.shape, dtype=complex)

    def analog_transit(self, f_hz) -> np.ndarray:
        """The transit term as the analog circuit has it (:func:`~linkelf.core.signal.optical.photodetector.transit_response`); 1 with
        none, and the lumped pole's in the lumped form."""
        f = np.asarray(f_hz, dtype=float)
        if self.transit_hz is None:
            if self.c_pd_f is None and self.bandwidth_hz is not None:
                return 1.0 / (1.0 + 1j * f / float(self.bandwidth_hz))
            return np.ones(f.shape, dtype=complex)
        if self.transit_form == "pole":
            return transit_response(f, transit_hz=self.transit_hz)
        tau = float(self.transit_time_s) if self.transit_time_s is not None else UNIFORM_TRANSIT_F3DB_TAU / self.transit_hz
        return transit_response(f, form="uniform", transit_time_s=tau)

    def square_law(self, field_values) -> np.ndarray:
        """The curve: R times the power summed over the components, A."""
        e = np.asarray(field_values)
        p = field_power_w(e)
        return self.responsivity_a_per_w * (p if e.ndim < 2 else p.sum(axis=0))

    def noise_declarations(self) -> tuple:
        """Its shot noise, :class:`OpticalNoise`, when it realizes it."""
        if not self.shot_noise:
            return ()
        return (OpticalNoise(f"{self.name}.shot", "current", 2.0 * ELEMENTARY_CHARGE_C, "A^2/Hz per A",
                             note="one-sided density 2 q i of the instantaneous current before the diode's response, drawn per sample "
                                  "and filtered by the response"),)

    def no_through(self) -> str:
        return "it turns a field into a current"

    def quiet(self) -> "Photodetector":
        """The same photodetector with no shot noise; the dark current stays."""
        return dataclasses.replace(self, shot_noise=False)

    def stages(self) -> tuple:
        """In the order the process view runs them: the square law, the shot noise drawn from its current, then
        the response that filters both."""
        if self._fir is not None:
            response = Filter("transit", h=functools.partial(_fir_at, self._fir, self.timebase.dt_s))
        else:
            response = Filter("bandwidth" if self.transit_hz is None else "transit",
                              form=None if self.pole is None else self.pole.zpk, h=None if self.pole is None else self.pole._h)
        return (TransferCurve("square law", self.forward, curve=self.square_law, takes="field, sqrt(W)", gives="current, A"),
                Source("shot noise", declares=self.noise_declarations()), response)

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        _check_grid(self.name, self.timebase, timebase)
        return {"pole": None, "shot": white_noise_new(1.0, rng) if self.shot_noise else None}

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        x = _field_chunk(self.name, chunk).values
        state = dict(state)
        i = self.square_law(x)
        if state["shot"] is not None:
            # the junction's shot current, drawn from the unfiltered current and added before the response, which shapes it as it
            # shapes the signal: density 2 q i |H_pd|^2 at the output
            got = noise_read(state["shot"], chunk.n)
            state["shot"] = got.stream
            fs = 1 / self.timebase.dt_s
            i = i + np.sqrt(shot_noise_density_a2_per_hz(np.maximum(i + self.dark_current_a, 0.0)) * fs / 2.0) * got.samples
        if self._fir is not None:
            zi = state["pole"]
            if zi is None:
                zi = np.zeros((*np.shape(i)[:-1], self._fir.size - 1))
            i, state["pole"] = signal.lfilter(self._fir, [1.0], i, axis=-1, zi=zi)
        else:
            i, state["pole"] = _filtered(self.pole, i, state["pole"])
        i = i + self.dark_current_a
        return ProcessResult(out=Chunk(i, chunk.start, self.timebase, "waveform", "A"), state=state, consumed=chunk.n,
                             observables=_PowerReport(x))


def _uniform_fir(tau_s: float, dt_s: float) -> np.ndarray:
    """The uniform-generation transit response on the grid: the triangle h(t) = (2 / tau) (1 - t / tau) over 0 to tau weighted by
    each tap's linear-interpolation kernel, tap m = the integral of h(t) Lambda(t / dt - m), Lambda the hat of one sample either side.
    So its taps sum to 1 (its DC gain), its mean delay is the analog's, tau / 3, exactly, and a current linear between its samples
    passes it exactly (the integrals over each sample period, exact for a current held over each sample
    one sample later, put the response half a sample ahead of the analog one). Each tap from the triangle's integrals
    H1(t) = 2 t / tau - (t / tau)^2 and H2(t) = t^2 / tau - 2 t^3 / (3 tau^2), the integrals of h and of t h from 0."""
    n = int(np.ceil(tau_s / dt_s))
    g = np.arange(n + 1) * dt_s                                      # the sample times, 0 to n dt (n dt at or past tau)
    t = np.minimum(g, tau_s)
    h1 = 2.0 * t / tau_s - (t / tau_s) ** 2
    h2 = t ** 2 / tau_s - 2.0 * t ** 3 / (3.0 * tau_s ** 2)
    d1, d2 = np.diff(h1), np.diff(h2)                                # over each sample period
    taps = np.zeros(n + 1)
    taps[:-1] += (g[1:] * d1 - d2) / dt_s                            # the kernel falling over the period after its tap
    taps[1:] += (d2 - g[:-1] * d1) / dt_s                            # and rising over the period before
    return taps


def _fir_at(taps: np.ndarray, dt_s: float, f_hz) -> np.ndarray:
    """:func:`_fir_response` with its taps and grid first, for a picklable partial."""
    return _fir_response(taps, np.asarray(f_hz, dtype=float), dt_s)


def _fir_response(taps: np.ndarray, f_hz: np.ndarray, dt_s: float) -> np.ndarray:
    """An FIR's frequency response on ``f_hz`` at the grid ``dt_s``."""
    k = np.arange(taps.size)
    return np.exp(-2j * np.pi * np.outer(f_hz, k) * dt_s) @ taps
