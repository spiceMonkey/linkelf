"""Vertical-cavity surface-emitting laser (VCSEL): the rate equations of a directly modulated laser, still, small-signal and in time.

A directly modulated laser turns its drive current into light through its carriers: the current fills them, they give their gain to
the photons, and the photons empty them again. That exchange resonates, so the light rings after a fast edge; the photons' own
compression of the gain and their lifetime damp it; and the heat the laser makes moves its threshold up until the light rolls over.

**One contract, two laws** (:class:`VcselLaw`). A law gives its steady state (:meth:`~VcselLaw.steady`), its small-signal response and
its port's impedance (:meth:`~VcselLaw.small_signal`, :meth:`~VcselLaw.impedance`), its relative intensity noise
(:meth:`~VcselLaw.rin`) and the stream that steps it in time (:func:`vcsel_new`, :func:`vcsel_read`), all from the same equations:

- :class:`RateEquationLaw`: one pool of carriers N, photons S and the temperature T, built in closed form from the figures papers print
  (:meth:`~RateEquationLaw.from_figures`): threshold, slope, the D-factor and the K-factor, the parasitic pole, the V-I curve, the
  thermal resistance and the rollover;
- :class:`QuantumWellLaw`: the five coupled circuits of A. Grabowski, J. Gustavsson, Z. S. He, A. Larsson, "Large-signal equivalent
  circuit for datacom VCSELs", J. Lightwave Technol. 39(10), 3225-3236, 2021 (DOI 10.1109/JLT.2021.3064465): the input network and the
  junction's voltage, the carriers above the barriers and in the wells, the photons, the temperature.

**The law from figures.** With I the junction's current, eta its injection efficiency,

    dN/dt = eta (I - I_l(T)) / q - R(N) - G S,
    dS/dt = (G - 1 / tau_p) S + beta R(N),          G = g (N - N_tr) - e S,

G the modal gain per second, linear in the carriers and in the photons (the expansion of L. A. Coldren, S. W. Corzine, M. L. Masanovic,
*Diode Lasers and Photonic Integrated Circuits*, 2nd ed., Wiley 2012, chapter 5, dG = g dN - e dS), I_l the leakage that grows with heat, and R(N)
the recombination: a power N^p of the carriers up to threshold (p = 1 a constant lifetime, 2 light by pairs, 3 Auger) and that curve's tangent above it, where
the gain clamps them. Its linearization has, exactly and at every current above threshold (beta aside),

    w_r^2 = g eta (I - I_th) / q,        gamma = gamma_0 + K f_r^2,        K = 4 pi^2 tau_p (1 + a) / (1 + a tau_p gamma_0),   a = e / g,

so f_r = D sqrt(I - I_th) gives g = (2 pi D)^2 q / eta, gamma_0 = dR/dN at threshold, and the K-factor the sum of two effects: the photon lifetime
(4 pi^2 tau_p) and the gain compression. How K splits between them no small-signal figure says: ``photon_lifetime_share`` = 4 pi^2 tau_p / K
is a parameter of its own, assumed 0.7 where nothing is known. It moves the spontaneous light and the large-signal chirp's adiabatic part, not the
response. Threshold and slope are then exact too: P = slope (I - I_th).

**Heat.** T follows T_a + R_th (V I - P) with one pole, tau_th, and the leakage is I_l = I_th ((T - T_ref) / T_w)^2, so the threshold rises as
a parabola, as a VCSEL's does about the temperature where its gain peak meets its resonance. One figure, the current I_ro where the light rolls over,
sets T_w in closed form: dP/dI = 0 there, with dT/dI = R_th (V + I dV/dI) since dP/dI is 0. The resonance falls with it, since
f_r = D sqrt(I - I_th(T)). Where a laser's resonance is held back further than its threshold accounts for, its gain also steepens less with the carriers as it heats:
G - 1 / tau_p = m (g (N - N_th) - e S) with m = exp(-(T - T_ref) / T_g), so D falls as sqrt(m) and the threshold and the slope stay where they are. T_g is infinite unless given. It is a fit to
bandwidths and no more: it carries no claim about the transparency or the inversion of the hot laser (:meth:`RateEquationLaw.rin` keeps the cool laser's).

**The junction.** I(V) = (w / R) ln(1 + exp((V - V_on) / w)) - I_0: a diode below the turn-on voltage V_on, a line of slope R above it, and
invertible, V(I) = V_on + w ln(exp(R (I + I_0) / w) - 1); I_0 = (w / R) ln(1 + exp(-V_on / w)), a small saturation current, puts no current at 0 V. The parasitic capacitance C lies across it, and comes from the measured pole and the
impedance it was measured from: C = 1 / (2 pi f_p (R_m || R)), so another driver gives another pole.

**The drive** (:class:`VcselPort`). The laser's voltage is not a linear function of its current, so the driver's impedance belongs to the
laser's own equations. A port is a Norton source, R and C across it (a Thevenin source of open-circuit voltage v is one of current v / R); R
infinite and C 0 is an ideal current source. The bias I_b comes separately, through an ideal bias tee: the port sees the laser's voltage less its value
at the bias.

**In time.** The drive is held over each sample and the light read at its middle, as the micro-ring's is
(:mod:`~linkelf.core.signal.optical.microring`), and each sample is stepped in an even number of substeps, set once from the fastest rate at the bias. The law from figures takes the
classical fourth-order Runge-Kutta step; the quantum-well law, whose pad and mesa hold poles far above the sample rate, a second-order
exponential step (S. M. Cox, P. C. Matthews, "Exponential time differencing for stiff systems", J. Comput. Phys. 176(2), 2002) that takes its linear part exactly. A sample's step reads nothing but the state before it, so a record read
in pieces is the record read at once, to the last bit.

**The phase.** dphi/dt = (alpha / 2) g (N - N_b), the carriers' gain against its value at the bias, which is (alpha / 2) (d(ln S)/dt + e (S - S_b))
once the spontaneous light is small: the transient and the adiabatic chirp. alpha > 0 raises the frequency as the light rises (:mod:`linkelf.core.signal.optical.field`).

**Noise.** The Langevin forces of :mod:`linkelf.core.noise.optical.vcsel` are added at each substep's end; without a generator the stream
is the noiseless law, bit for bit. The stream draws the noise of the light *in* the cavity. The light that leaves is quieter: a photon lost through the mirror is one fewer inside and one more
outside, so part of its shot noise cancels against the cavity's own noise. :meth:`VcselLaw.rin` gives the leaving light's RIN with its shot noise taken off, which is what a measurement quotes, and with
``cavity=True`` the cavity's, which the stream draws. A photodiode behind the stream adds its full shot noise and knows nothing of that cancellation, so a run errs on the noisy side, by the difference of the two.

**The step follows the drive.** A sample whose light or whose settled current asks for a faster step than the bias's is stepped in more substeps, chosen from the state before it and its own drive
alone, so the chunks still do not show. A drive that takes the laser out of its law's range is refused with the sample's number.

Not modelled: transverse modes and mode partition noise, spatial hole burning, optical feedback, polarization switching, crosstalk between the
lasers of an array, aging, the thermal drift of the wavelength within a run, and spontaneous emission's own diffusion of the phase (the
carriers' part, alpha^2 of the linewidth, is there).
"""

from __future__ import annotations

import dataclasses
import itertools
import math
import warnings

from dataclasses import dataclass, field
from typing import NamedTuple

import numpy as np

from linkelf.core import constants
from linkelf.core.noise.optical.vcsel import langevin_covariance, leaving_light, resistor_current_density, rin_from_linear
from linkelf.core.signal.optical.field import ELEMENTARY_CHARGE_C, SPEED_OF_LIGHT_M_S
from linkelf.warn import LinkElfWarning

__all__ = ["VcselLaw", "VcselPort", "PortNetwork", "VcselSteady", "RateEquationLaw", "QuantumWellLaw", "VcselStream", "VcselAmbientWarning", "vcsel_new",
           "vcsel_read"]

_Q = ELEMENTARY_CHARGE_C
_C = SPEED_OF_LIGHT_M_S
_H = constants.PLANCK_J_S
_K = constants.BOLTZMANN_J_PER_K
_M0 = constants.ELECTRON_MASS_KG
_ZERO_C = 273.15
_TWO_PI = 2.0 * math.pi


class VcselPort(NamedTuple):
    """What drives the laser, as a Norton source: its current in A, with ``r_ohm`` and ``c_f`` across the port.

    A Thevenin source of open-circuit voltage v behind R is one of current v / R. The default is an ideal current source. The package between
    the driver and the laser, if any, is a series resistance and inductance and the capacitance it ends in; a peaking coil sits in series with ``r_ohm``.
    """

    r_ohm: float = math.inf
    c_f: float = 0.0
    peaking_h: float = 0.0         # in series with r_ohm: a shunt-peaking coil
    series_ohm: float = 0.0        # the package between the driver and the laser: its bump's or bond wire's resistance
    series_h: float = 0.0          # and inductance, the return's with it
    pad_f: float = 0.0             # the capacitance the package ends in, across the laser

    def conductance(self) -> float:
        if not self.r_ohm > 0 or not 0 <= self.c_f < math.inf:
            raise ValueError(f"a VCSEL's port takes r_ohm above 0 (inf: an ideal current source) and a finite c_f of 0 or more, not {self}")
        if self[2:] != (0.0, 0.0, 0.0, 0.0):
            if not all(0 <= x < math.inf for x in self[2:]):
                raise ValueError(f"a VCSEL's port takes a finite peaking_h, series_ohm, series_h and pad_f of 0 or more, not {self}")
            if self.series_ohm > 0 and not self.series_h > 0:
                raise ValueError("a package's series_ohm comes with its series_h: a resistance alone belongs to the driver's r_ohm")
            if self.peaking_h > 0 and math.isinf(self.r_ohm):
                raise ValueError("a peaking coil (peaking_h) is in series with the port's r_ohm, and this port has none")
            if self.peaking_h > 0 and self.series_h > 0 and not self.c_f > 0:
                raise ValueError("a peaking coil and a package's inductance meet at the driver's own capacitance: give its c_f")
        return 0.0 if math.isinf(self.r_ohm) else 1.0 / float(self.r_ohm)

    def shunt_f(self, own_f: float = 0.0) -> float:
        """The capacitance across the laser's node, F, ``own_f`` the laser's own: with nothing in series the driver's lies there too."""
        return own_f + (self.pad_f if self.series_h > 0 else self.c_f + self.pad_f)

    def network(self, own_f: float = 0.0) -> "PortNetwork | None":
        """The port with coils in it, as its state equations up to the laser's node (:class:`PortNetwork`); None for a port of R and C alone.

        Parameters
        ----------
        own_f : float
            The laser's own capacitance at the node.

        Raises
        ------
        ValueError
            A port :meth:`conductance` refuses, or a coil that ends at a node of no capacitance.
        """
        g = self.conductance()
        apart = self.series_h > 0 and (self.c_f > 0 or g > 0)         # behind an ideal current source of no capacitance an inductance changes nothing
        if not apart and not self.peaking_h > 0:
            return None
        node_f = self.shunt_f(own_f)
        if not node_f > 0:
            raise ValueError("a coil ends at the laser's node, which has no capacitance here: give the package's pad (pad_f)")
        names = (("v_drv",) if apart and self.c_f > 0 else ()) + (("i_peak",) if self.peaking_h > 0 else ()) + (("i_series",) if apart else ()) + ("v_laser",)
        at = {name: k for k, name in enumerate(names)}
        a, drive, draw, port_r, series = np.zeros((len(names),) * 2), *(np.zeros(len(names)) for _ in range(4))
        laser = at["v_laser"]
        drv, c_drv = (at.get("v_drv"), self.c_f) if apart else (laser, node_f)
        if drv is not None:                                          # the driver's node: its current, less its resistance's and the package's
            drive[drv] = 1 / c_drv
            if "i_peak" in at:
                k = at["i_peak"]
                a[drv, k] = -1 / c_drv
                a[k, drv], a[k, k] = 1 / self.peaking_h, -self.r_ohm / self.peaking_h
                port_r[k] = self.r_ohm / self.peaking_h
            else:
                a[drv, drv] = -g / c_drv
                port_r = drive
        if apart:
            k, il = at["i_series"], 1 / self.series_h
            a[k, k], a[k, laser], a[laser, k], series[k] = -self.series_ohm * il, -il, 1 / node_f, il
            if drv is None:                                          # no capacitance there: the node follows at once, v = (i_source - i) / g
                a[k, k] -= il / g
                drive[k] = il / g
                port_r = drive
            else:
                a[k, drv], a[drv, k] = il, -1 / c_drv
        draw[laser] = -1 / node_f
        return PortNetwork(names, a, drive, draw, port_r, series)


class PortNetwork(NamedTuple):
    """A port with coils (:meth:`VcselPort.network`): dx/dt = a x + drive i_source + draw i_laser, x its voltages and currents and both currents taken about the bias.

    ``v_drv`` is the voltage of the driver's node, ``i_peak`` the peaking coil's current, ``i_series`` the package's, ``v_laser`` the laser's node, always last.
    """

    names: tuple
    a: np.ndarray
    drive: np.ndarray
    draw: np.ndarray               # by the current the laser takes
    port_r: np.ndarray             # by one ampere of the port's resistance's own noise
    series: np.ndarray             # by one volt in series in the package

    def bias(self, v: float, i: float, series_ohm: float) -> np.ndarray:
        """The states' values at the bias: the peaking branch carries nothing there, as the port sees only what moves about it."""
        return np.array([{"v_drv": v + series_ohm * i, "i_peak": 0.0, "i_series": i, "v_laser": v}[n] for n in self.names])


class VcselSteady(NamedTuple):
    """A steady state (:meth:`VcselLaw.steady`): scalars, or one array each over the currents asked for."""

    current_a: object
    voltage_v: object
    power_w: object
    temperature_c: object
    carriers: object               # in the wells
    photons: object
    wavelength_m: object

    @property
    def heat_w(self):
        """What the laser turns into heat: V I - P."""
        return self.voltage_v * self.current_a - self.power_w


class VcselAmbientWarning(LinkElfWarning):
    """A VCSEL asked for at an ambient other than its reference by a law whose light and speed do not follow the heat: no rollover and no
    weakening of the gain were given, so the answer is the reference's, not that ambient's."""


class VcselLaw:
    """The contract a VCSEL's law keeps, whatever its equations (module notes).

    A law supplies its operating point (``_operating_point``), its equations with every state free (``_derivatives``), its Langevin rates
    (``_noise_blocks``) and its step in time (``_plan``, ``_advance``); this class turns them into the steady state, the small-signal response, the
    impedance and the RIN, so the four agree by construction.
    """

    ambient_c = 25.0

    def _ambient(self, ambient_c) -> float:
        """The ambient asked for, or the law's own."""
        return float(self.ambient_c if ambient_c is None else ambient_c)

    # what a law supplies
    def _operating_point(self, current_a: float, ambient_c: float):
        raise NotImplementedError

    def _derivatives(self, y, i_drive: float, op, port: VcselPort):
        raise NotImplementedError

    def steady(self, current_a, ambient_c: float | None = None) -> VcselSteady:
        """The steady state at a current, or at each of an array of them.

        Parameters
        ----------
        current_a : float or array_like
            The laser's current, above 0.
        ambient_c : float, optional
            Ambient temperature in Celsius; None: the law's own ``ambient_c``.

        Returns
        -------
        VcselSteady

        Raises
        ------
        ValueError
            A current not above 0.

        Warns
        -----
        VcselAmbientWarning
            An ambient other than the reference with a law built with nothing that follows the heat.
        """
        ta = self._ambient(ambient_c)
        i = np.asarray(current_a, dtype=float)
        if not np.all(np.isfinite(i)) or np.any(i <= 0):
            raise ValueError("a VCSEL's steady state takes finite currents above 0")
        rows = [self._operating_point(float(x), ta).steady for x in i.ravel()]
        if i.ndim == 0:
            return rows[0]
        return VcselSteady(*(np.array(c, dtype=float).reshape(i.shape) for c in zip(*rows)))

    def _linear(self, current_a: float, ambient_c, port: VcselPort, thermal: bool):
        """The equations linearized about a current: (op, J, dy/di_drive, dP/dy, dV_port/dy, dV_port/di_drive), by central differences."""
        op = self._operating_point(float(current_a), self._ambient(ambient_c))
        port.conductance()
        y0 = self._state(op, port)
        n = len(y0)
        jac, dp, dv = np.empty((n, n)), np.empty(n), np.empty(n)
        for k in range(n):
            step = 1e-6 * max(abs(y0[k]), 1e-12)
            up, dn = list(y0), list(y0)
            up[k] += step
            dn[k] -= step
            (fu, pu, vu), (fd, pd, vd) = self._derivatives(up, 0.0, op, port), self._derivatives(dn, 0.0, op, port)
            span = up[k] - dn[k]
            jac[:, k] = (np.array(fu) - np.array(fd)) / span
            dp[k], dv[k] = (pu - pd) / span, (vu - vd) / span
        di = 1e-4 * op.steady.current_a
        (fu, _, vu), (fd, _, vd) = self._derivatives(y0, di, op, port), self._derivatives(y0, -di, op, port)
        b = (np.array(fu) - np.array(fd)) / (2 * di)
        if not thermal:                                           # the temperature, the last state, held
            jac, b, dp, dv = jac[:-1, :-1], b[:-1], dp[:-1], dv[:-1]
        return op, jac, b, dp, dv, (vu - vd) / (2 * di)

    def small_signal(self, f_hz, current_a: float, ambient_c: float | None = None, *, port: VcselPort = VcselPort(),
                     thermal: bool = True) -> np.ndarray:
        """The light's response to the drive about a bias, in W per A of the port's source current.

        Parameters
        ----------
        f_hz : array_like
        current_a : float
            The bias.
        ambient_c : float, optional
        port : VcselPort
            What drives it. For a source of open-circuit voltage v behind R, divide by R for W/V.
        thermal : bool, default True
            Let the temperature move, with its slow pole (some MHz). False holds it at the bias's, as a measured S21, which starts above it.

        Returns
        -------
        numpy.ndarray
            Complex, of ``f_hz``'s shape.
        """
        _, jac, b, dp, _, _ = self._linear(current_a, ambient_c, port, thermal)
        f = np.asarray(f_hz, dtype=float)
        s = 2j * np.pi * f.reshape(-1, 1, 1) * np.eye(len(b)) - jac
        return (np.linalg.solve(s, np.broadcast_to(b, (f.size, len(b)))[..., None])[..., 0] @ dp).reshape(f.shape)

    def impedance(self, f_hz, current_a: float, ambient_c: float | None = None, *, thermal: bool = True) -> np.ndarray:
        """The laser's own impedance at its port about a bias, ohm."""
        _, jac, b, _, dv, direct = self._linear(current_a, ambient_c, VcselPort(), thermal)
        f = np.asarray(f_hz, dtype=float)
        s = 2j * np.pi * f.reshape(-1, 1, 1) * np.eye(len(b)) - jac
        z = np.linalg.solve(s, np.broadcast_to(b, (f.size, len(b)))[..., None])[..., 0] @ dv + direct
        return (z + self._series_impedance(f.ravel())).reshape(f.shape)

    def _series_impedance(self, f_hz):
        """What lies in series at the port and an ideal current source makes no state of."""
        return 0.0

    def bandwidth_hz(self, current_a: float, ambient_c: float | None = None, *, port: VcselPort = VcselPort(), drop_db: float = 3.0,
                     electrical: bool = True) -> float:
        """Where the response has fallen by ``drop_db`` from its value at low frequency, the temperature held.

        ``electrical`` True reads the drop as 20 log10 of the light's response, as a network analyzer behind a photodiode shows it; False as 10 log10.
        Up to 200 GHz; inf beyond.
        """
        f = np.linspace(0.0, 200e9, 4001)
        h = np.abs(self.small_signal(f, current_a, ambient_c, port=port, thermal=False))
        level = h[0] * 10 ** (-drop_db / (20.0 if electrical else 10.0))
        below = np.nonzero(h < level)[0]
        if below.size == 0:
            return math.inf
        k = below[0]
        return float(f[k - 1] + (h[k - 1] - level) / (h[k - 1] - h[k]) * (f[k] - f[k - 1]))

    def rin(self, f_hz, current_a: float, ambient_c: float | None = None, *, port: VcselPort = VcselPort(), resistors: bool = False,
            cavity: bool = False) -> np.ndarray:
        """The relative intensity noise of the light that leaves, less its shot noise, at a bias: one-sided, in 1/Hz
        (:func:`~linkelf.core.noise.optical.vcsel.leaving_light`).

        It is what a measurement gives once the detector's shot noise is subtracted. It can be below 0 at some frequencies: there the light is quieter than shot noise. So a level in dB is taken of
        an average over a band, or of the sum with the shot noise 2 h nu / P (:func:`~linkelf.core.noise.optical.vcsel.shot_rin`), which is never below 0; not point by point.

        Parameters
        ----------
        f_hz : array_like
        current_a : float
            The bias.
        ambient_c : float, optional
        port : VcselPort
            What drives it. The drive's own noise is not here.
        resistors : bool, default False
            Add the thermal noise of the laser's own resistances and of the port's, in this closed form only (the stream does not draw it).
        cavity : bool, default False
            The noise of the light inside the cavity instead, which the stream draws and some papers plot (a power proportional to the photon number): 0 or more everywhere.

        Returns
        -------
        numpy.ndarray
            Of ``f_hz``'s shape.
        """
        op, jac, _, dp, _, _ = self._linear(current_a, ambient_c, port, True)
        cov = np.zeros(jac.shape)
        k, block = self._carrier_index(port), self._noise_blocks(op)
        cov[k:k + len(block), k:k + len(block)] = block
        if resistors:
            for r_ohm, push in self._resistors(op, port):        # the rates one ampere of its noise gives the states
                cov += resistor_current_density(r_ohm, op.steady.temperature_c + _ZERO_C) * np.outer(push, push)
        inside = rin_from_linear(f_hz, jac, dp, cov, op.steady.power_w)
        return inside if cavity else leaving_light(f_hz, inside, jac, len(dp) - 2, op.steady.photons)


# ------------------------------------------------------------------ the law from figures


class _RatePoint(NamedTuple):
    steady: VcselSteady
    leak_a: float
    ambient_c: float


@dataclass(frozen=True)
class RateEquationLaw(VcselLaw):
    """One pool of carriers, photons and the temperature (module notes). Build it with :meth:`from_figures`.

    Parameters
    ----------
    threshold_a, injection_efficiency, gamma0_per_s, recombination_order : float
        I_th and eta; dR/dN at threshold; p.
    tau_p_s, transparency, gain_per_s, compression_per_s, spontaneous_fraction : float
        tau_p; N_tr; g; e; beta.
    watts_per_photon : float
        P / S.
    turn_on_v, resistance_ohm, softness_v : float
        V_on, R and w of the junction's V(I).
    capacitance_f : float, default 0
        C across the junction and its resistance.
    thermal_resistance_k_per_w, thermal_tau_s : float
    leak_scale_k : float, default inf
        T_w: how far above ``reference_c`` the threshold has doubled.
    gain_scale_k : float, default inf
        T_g: the heating over which the square of the D-factor falls by e.
    reference_c, ambient_c : float, default 25
        The junction temperature the figures hold at, and the ambient.
    wavelength_m : float

    Examples
    --------
    >>> law = RateEquationLaw.from_figures(threshold_a=0.5e-3, slope_w_per_a=0.5, d_hz_per_sqrt_a=8e9 / 1e-3 ** 0.5, k_s=0.25e-9,
    ...                                    gamma0_per_s=10e9, wavelength_m=1060e-9, turn_on_v=1.6, resistance_ohm=150.0)
    >>> s = law.steady(4.5e-3)
    >>> round(s.power_w * 1e3, 3), round(s.voltage_v, 3)
    (2.0, 2.275)
    >>> f_r, gamma = law.resonance(4.5e-3)
    >>> round(f_r / 1e9, 2), round(gamma * 1e-9, 1)                       # 8 sqrt(4) GHz; 0.25 ns x (16 GHz)^2 + 10 /ns
    (16.0, 74.0)
    """

    threshold_a: float
    injection_efficiency: float
    gamma0_per_s: float
    recombination_order: float
    tau_p_s: float
    transparency: float
    gain_per_s: float
    compression_per_s: float
    spontaneous_fraction: float
    watts_per_photon: float
    turn_on_v: float
    resistance_ohm: float
    softness_v: float
    capacitance_f: float = 0.0
    thermal_resistance_k_per_w: float = 0.0
    thermal_tau_s: float = 1e-7
    leak_scale_k: float = math.inf
    gain_scale_k: float = math.inf
    reference_c: float = 25.0
    ambient_c: float = 25.0
    wavelength_m: float = 1060e-9

    @classmethod
    def from_figures(cls, *, threshold_a: float, slope_w_per_a: float, d_hz_per_sqrt_a: float, k_s: float, gamma0_per_s: float,
                     wavelength_m: float, turn_on_v: float, resistance_ohm: float, softness_v: float = 0.05,
                     parasitic_pole_hz: float | None = None, pole_source_ohm: float = 50.0, capacitance_f: float | None = None,
                     thermal_resistance_k_per_w: float = 0.0, thermal_tau_s: float = 1e-7, rollover_a: float | None = None,
                     photon_lifetime_share: float = 0.7, injection_efficiency: float = 0.8, spontaneous_fraction: float | None = None,
                     recombination_order: float = 2.0, gain_scale_k: float = math.inf, reference_c: float = 25.0, ambient_c: float | None = None) -> "RateEquationLaw":
        """The law whose figures are these, in closed form (module notes).

        Parameters
        ----------
        threshold_a, slope_w_per_a : float
            The L-I curve's threshold and slope with the junction at ``reference_c``.
        d_hz_per_sqrt_a : float
            The D-factor: f_r = D sqrt(I - I_th). 1 GHz/sqrt(mA) is 1e9 / sqrt(1e-3) Hz/sqrt(A).
        k_s, gamma0_per_s : float
            The K-factor in s and the damping's offset in 1/s: gamma = K f_r^2 + gamma_0.
        wavelength_m : float
        turn_on_v, resistance_ohm, softness_v : float
            The V-I curve's straight part: its intercept at no current and its slope dV/dI; and how softly it bends below.
        parasitic_pole_hz, pole_source_ohm : float
            The parasitic pole and the impedance it was measured from (a network analyzer's 50 ohm): together they give the capacitance.
        capacitance_f : float, optional
            Or the capacitance itself. Neither: none.
        thermal_resistance_k_per_w, thermal_tau_s : float
        rollover_a : float, optional
            The current of the most light at an ambient of ``reference_c``; with a thermal resistance only. None: the threshold does not move with the heat.
        photon_lifetime_share : float, default 0.7
            4 pi^2 tau_p / K, in (0, 1]: the part of the K-factor that is the photon lifetime; the rest is gain compression. No small-signal figure gives it: assumed.
        injection_efficiency : float, default 0.8
            Assumed where a paper does not give it. It scales the numbers of carriers and photons, and so the noise, not the L-I curve or the response.
        spontaneous_fraction : float, optional
            beta, the share of the recombination that lands in the mode. None: what Einstein's relation gives at threshold, n_sp / tau_p photons per second.
        recombination_order : float, default 2
            p of R(N) up to threshold, 1 to 3: 2, light by pairs, assumed where nothing is known. It sets how many carriers the threshold current holds, p eta I_th / (q gamma_0).
        gain_scale_k : float, default inf
            T_g: D^2 falls as exp(-(T - T_ref) / T_g). From bandwidths or resonances at currents that heat the laser; inf: D does not move.
        reference_c, ambient_c : float
            ``ambient_c`` None: ``reference_c``.

        Returns
        -------
        RateEquationLaw

        Raises
        ------
        ValueError
            Figures no such law can give: a value not above 0; a K-factor whose lifetime K / 4 pi^2 is not below the carriers' 1 / gamma_0; more light per
            carrier than one photon each; a D-factor so small that the carriers at threshold are below what transparency needs; a rollover at or below threshold, or
            so late that the heat there cannot turn the light over; a rollover with no thermal resistance; a pole and a capacitance both.
        """
        given = dict(threshold_a=threshold_a, slope_w_per_a=slope_w_per_a, d_hz_per_sqrt_a=d_hz_per_sqrt_a, k_s=k_s, gamma0_per_s=gamma0_per_s,
                     wavelength_m=wavelength_m, resistance_ohm=resistance_ohm, softness_v=softness_v, thermal_tau_s=thermal_tau_s,
                     turn_on_v=turn_on_v)
        for name, value in given.items():
            if not (math.isfinite(value) and value > 0):
                raise ValueError(f"a VCSEL's {name} is finite and above 0, not {value!r}")
        if not (0 < photon_lifetime_share <= 1 and 0 < injection_efficiency <= 1):
            raise ValueError("photon_lifetime_share and injection_efficiency lie in (0, 1]")
        if not (math.isfinite(thermal_resistance_k_per_w) and thermal_resistance_k_per_w >= 0):
            raise ValueError("thermal_resistance_k_per_w is finite and 0 or more")
        if not gain_scale_k > 0:
            raise ValueError("gain_scale_k is above 0 (inf: the D-factor does not move with the heat)")
        if not 1 <= recombination_order <= 3:
            raise ValueError("recombination_order lies between 1 and 3")
        eta, kappa = float(injection_efficiency), k_s / (4 * math.pi ** 2)
        if not kappa * gamma0_per_s < 1:
            raise ValueError(f"no such law: the K-factor's lifetime K / 4 pi^2 ({kappa * 1e12:.3g} ps) must be below the carriers' 1 / gamma_0 "
                             f"({1e12 / gamma0_per_s:.3g} ps)")
        tau_p = photon_lifetime_share * kappa
        a = (kappa - tau_p) / (tau_p * (1.0 - kappa * gamma0_per_s))
        gain = (_TWO_PI * d_hz_per_sqrt_a) ** 2 * _Q / eta
        per_photon = 1.0 / tau_p + a * gamma0_per_s                       # the current each photon costs, eta I / q
        watts = slope_w_per_a * _Q / eta * per_photon
        photon_w = _H * _C / wavelength_m / tau_p
        if watts > photon_w * (1 + 1e-12):
            raise ValueError(f"no such law: a slope of {slope_w_per_a:g} W/A at an injection efficiency of {eta:g} takes {watts / photon_w:.3g} photons out per photon "
                             f"lost; at {wavelength_m * 1e9:.0f} nm the slope is at most {slope_w_per_a * photon_w / watts:.3g} W/A")
        n_th = recombination_order * eta * threshold_a / _Q / gamma0_per_s
        n_tr = n_th - 1.0 / (tau_p * gain)
        if n_tr < 0:
            raise ValueError(f"no such law: with this D-factor the gain that meets the loss takes {1.0 / (tau_p * gain):.3g} carriers above transparency, and the threshold "
                             f"current holds {n_th:.3g}: a larger D-factor, threshold, photon_lifetime_share or recombination_order, or a smaller gamma_0")
        beta = spontaneous_fraction
        if beta is None:
            beta = min(1.0, gain * recombination_order / gamma0_per_s)      # n_sp / tau_p over R(N_th), with n_sp = N_th / (N_th - N_tr) = N_th g tau_p
        if not 0 <= beta <= 1:
            raise ValueError("spontaneous_fraction lies in [0, 1]")
        if parasitic_pole_hz is not None:
            if capacitance_f is not None:
                raise ValueError("give the parasitic pole or the capacitance, one of them")
            if not (parasitic_pole_hz > 0 and pole_source_ohm > 0):
                raise ValueError("parasitic_pole_hz and pole_source_ohm are above 0")
            seen = resistance_ohm if math.isinf(pole_source_ohm) else resistance_ohm * pole_source_ohm / (resistance_ohm + pole_source_ohm)
            capacitance_f = 1.0 / (_TWO_PI * parasitic_pole_hz * seen)
        cap = 0.0 if capacitance_f is None else float(capacitance_f)
        if not 0 <= cap < math.inf:
            raise ValueError("capacitance_f is finite and 0 or more")
        law = cls(threshold_a=float(threshold_a), injection_efficiency=eta, gamma0_per_s=float(gamma0_per_s),
                  recombination_order=float(recombination_order), tau_p_s=tau_p, transparency=n_tr, gain_per_s=gain,
                  compression_per_s=a * gain, spontaneous_fraction=float(beta), watts_per_photon=watts, turn_on_v=float(turn_on_v),
                  resistance_ohm=float(resistance_ohm), softness_v=float(softness_v), capacitance_f=cap,
                  thermal_resistance_k_per_w=float(thermal_resistance_k_per_w), thermal_tau_s=float(thermal_tau_s), gain_scale_k=float(gain_scale_k),
                  reference_c=float(reference_c),
                  ambient_c=float(reference_c if ambient_c is None else ambient_c), wavelength_m=float(wavelength_m))
        return law if rollover_a is None else dataclasses.replace(law, leak_scale_k=law._leak_scale(float(rollover_a), float(slope_w_per_a)))

    def _leak_scale(self, i_ro: float, slope: float) -> float:
        """T_w from the rollover: at dP/dI = 0, 1 = I_th 2 dT dT' / T_w^2 with dT' = R_th (V + I V'), so the light there is
        slope (I - I_th - dT / (2 dT')), and dT = R_th (V I - P) closes it."""
        r_th = self.thermal_resistance_k_per_w
        if not r_th > 0:
            raise ValueError("a rollover needs a thermal resistance: with none the heat moves nothing")
        if not i_ro > self.threshold_a:
            raise ValueError(f"no such law: the rollover ({i_ro * 1e3:g} mA) lies at or below the threshold ({self.threshold_a * 1e3:g} mA)")
        v, dv = self.voltage(i_ro), self.differential_resistance(i_ro)
        w = v + i_ro * dv
        power = slope * (i_ro - self.threshold_a - v * i_ro / (2 * w)) / (1 - slope / (2 * w))
        heat = v * i_ro - power
        if not (power > 0 and heat > 0):
            raise ValueError(f"no such law: a rollover at {i_ro * 1e3:g} mA leaves no light there; it lies too close to the threshold")
        return math.sqrt(2 * self.threshold_a * (r_th * heat) * (r_th * w))

    # the junction
    @property
    def saturation_a(self) -> float:
        """I_0, A."""
        return self.softness_v / self.resistance_ohm * math.log1p(math.exp(-self.turn_on_v / self.softness_v))

    def voltage(self, current_a):
        """V(I), V: 0 at no current, a line of slope R above the turn-on."""
        x = self.resistance_ohm * (np.asarray(current_a, dtype=float) + self.saturation_a) / self.softness_v
        v = self.turn_on_v + self.softness_v * (x + np.log(-np.expm1(-x)))
        return float(v) if np.ndim(v) == 0 else v

    def differential_resistance(self, current_a):
        """dV/dI = R / (1 - exp(-R (I + I_0) / w)), ohm."""
        x = self.resistance_ohm * (np.asarray(current_a, dtype=float) + self.saturation_a) / self.softness_v
        r = self.resistance_ohm / -np.expm1(-x)
        return float(r) if np.ndim(r) == 0 else r

    def leakage_a(self, temperature_c) -> float:
        """I_l(T), A."""
        if math.isinf(self.leak_scale_k):
            return 0.0
        return self.threshold_a * ((temperature_c - self.reference_c) / self.leak_scale_k) ** 2

    def steepness(self, temperature_c) -> float:
        """m(T): the gain's steepness against its value at ``reference_c``."""
        return math.exp(-(temperature_c - self.reference_c) / self.gain_scale_k)

    def _net(self, n, s, t) -> float:
        """The modal gain G, 1/s."""
        return 1.0 / self.tau_p_s + self.steepness(t) * (self.gain_per_s * (n - self.threshold_carriers) - self.compression_per_s * s)

    def threshold_at(self, temperature_c) -> float:
        """The threshold with the junction at a temperature, A."""
        return self.threshold_a + self.leakage_a(temperature_c)

    def resonance(self, current_a: float, ambient_c: float | None = None) -> tuple[float, float]:
        """(f_r in Hz, gamma in 1/s) of the carriers and photons at a bias: the natural frequency and the damping rate of their linearization, w_r^2 its determinant and
        gamma minus its trace."""
        st = self.steady(float(current_a), ambient_c)
        m = self.steepness(st.temperature_c)
        gs, es, net = m * self.gain_per_s * st.photons, m * self.compression_per_s * st.photons, self._net(st.carriers, st.photons, st.temperature_c)
        slope = self.gamma0_per_s * min(1.0, st.carriers / self.threshold_carriers) ** (self.recombination_order - 1)
        j11, j12 = -slope - gs, -(net - es)
        j21 = gs + self.spontaneous_fraction * slope
        j22 = net - es - 1 / self.tau_p_s
        det = j11 * j22 - j12 * j21
        return math.sqrt(max(det, 0.0)) / _TWO_PI, -(j11 + j22)

    @property
    def threshold_carriers(self) -> float:
        """N_th, what the threshold current holds: R(N_th) = eta I_th / q."""
        return self.recombination_order * self.injection_efficiency * self.threshold_a / _Q / self.gamma0_per_s

    def _recombination(self, n):
        """R(N), 1/s."""
        n_th = self.threshold_carriers
        r_th = self.gamma0_per_s * n_th / self.recombination_order
        return r_th + self.gamma0_per_s * (n - n_th) if n > n_th else r_th * (n / n_th) ** self.recombination_order

    def _still(self, pump: float, m: float = 1.0) -> tuple[float, float]:
        """N and S that a pump eta (I - I_l) / q settles to: S of the photons' own equation, a quadratic with one root above 0, and N where
        (1 - beta) R(N) + S(N) / tau_p meets the pump, which rises with N throughout."""
        if pump <= 0:
            return 0.0, 0.0
        g, e, rp, b, n_th = m * self.gain_per_s, m * self.compression_per_s, 1.0 / self.tau_p_s, self.spontaneous_fraction, self.threshold_carriers

        def photons(n):
            sp, q = b * self._recombination(n), g * (n_th - n)
            root = math.sqrt(q * q + 4 * e * sp)
            if q > 0:
                return 2 * sp / (q + root)
            return (root - q) / (2 * e) if e > 0 else math.inf

        def excess(n):
            s = photons(n)
            return math.inf if s == math.inf else (1 - b) * self._recombination(n) + s * rp - pump

        lo, hi = 0.0, self.threshold_carriers
        while excess(hi) < 0:
            lo, hi = hi, 1.5 * hi
        while excess(hi) == math.inf:                               # with no compression the photons grow without bound at the clamp: come at it from below
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if excess(mid) < 0 else (lo, mid)
            if hi - lo < 1e-15 * hi:
                hi = lo
        n = _root(excess, lo, hi, excess(lo), excess(hi)) if hi > lo else lo
        return n, max((pump - (1 - b) * self._recombination(n)) / rp, 0.0)

    def _operating_point(self, current_a, ambient_c):
        v = self.voltage(current_a)

        def at(dt_k):
            leak = self.leakage_a(ambient_c + dt_k)
            pump = self.injection_efficiency * max(current_a - leak, 0.0) / _Q
            n, s = self._still(pump, self.steepness(ambient_c + dt_k))
            return leak, n, s, s * self.watts_per_photon

        r_th = self.thermal_resistance_k_per_w
        lo, hi = 0.0, r_th * v * current_a                        # R_th (V I - P(dT)) - dT falls from lo to hi: one root
        rise = 0.0
        if r_th > 0:
            f_lo = r_th * (v * current_a - at(lo)[3])
            f_hi = r_th * (v * current_a - at(hi)[3]) - hi
            # far below the turn-on the fitted junction holds microvolts and the trace of spontaneous light is worth more than V I: no heat then
            rise = 0.0 if f_lo <= 0 else _root(lambda x: r_th * (v * current_a - at(x)[3]) - x, lo, hi, f_lo, f_hi)
        leak, n, s, p = at(rise)
        return _RatePoint(VcselSteady(float(current_a), v, p, ambient_c + rise, n, s, self.wavelength_m), leak, ambient_c)

    # the equations with every state free: [v, N, S, T], or [N, S, T] when nothing stores charge at the port
    def _carrier_index(self, port):
        net = port.network(self.capacitance_f)
        if net is not None:
            return len(net.names)
        return 1 if port.shunt_f(self.capacitance_f) > 0 else 0

    def _state(self, op, port):
        st, net = op.steady, port.network(self.capacitance_f)
        core = [st.carriers, st.photons, st.temperature_c]
        if net is not None:
            return [*net.bias(st.voltage_v, st.current_a, port.series_ohm).tolist(), *core]
        return [st.voltage_v, *core] if self._carrier_index(port) else core

    def _current(self, v):
        x = (v - self.turn_on_v) / self.softness_v
        return self.softness_v / self.resistance_ohm * (x + math.log1p(math.exp(-x)) if x > 0 else math.log1p(math.exp(x))) - self.saturation_a

    def _current_behind(self, i_source, g, v_dc, guess):
        """The current of a junction with no capacitance on a Norton port: I + g (V(I) - V_dc) = i_source, by Newton steps in V from ``guess``."""
        if g == 0.0:
            return max(i_source, 0.0), guess
        v = guess
        for _ in range(60):
            i = self._current(v)
            slope = -math.expm1(-self.resistance_ohm * (i + self.saturation_a) / self.softness_v) / self.resistance_ohm
            step = (i + g * (v - v_dc) - i_source) / (slope + g)
            v -= step
            if abs(step) < 1e-13:
                break
        return self._current(v), v

    def _derivatives(self, y, i_drive, op, port):
        st, g_port, net = op.steady, port.conductance(), port.network(self.capacitance_f)
        c = port.shunt_f(self.capacitance_f)
        if net is not None:
            *x, n, s, t = y
            v = x[-1]
            i = self._current(v)
            head = (net.a @ (np.array(x) - net.bias(st.voltage_v, st.current_a, port.series_ohm)) + net.drive * i_drive + net.draw * (i - st.current_a)).tolist()
        elif c > 0:
            v, n, s, t = y
            i = self._current(v)
            head = [(st.current_a + i_drive - g_port * (v - st.voltage_v) - i) / c]
        else:
            n, s, t = y
            i, v = self._current_behind(st.current_a + i_drive, g_port, st.voltage_v, st.voltage_v)
            v = v if g_port else self.voltage(i)
            head = []
        gain = self._net(n, s, t)
        spent = self._recombination(max(n, 0.0))
        dn = self.injection_efficiency * max(i - self.leakage_a(t), 0.0) / _Q - spent - gain * s
        ds = (gain - 1 / self.tau_p_s) * s + self.spontaneous_fraction * spent
        p = s * self.watts_per_photon
        dt = (self.thermal_resistance_k_per_w * (v * i - p) - (t - op.ambient_c)) / self.thermal_tau_s
        return [*head, dn, ds, dt], p, v

    @property
    def follows_heat(self) -> bool:
        """Whether its light or its speed moves with the temperature: a rollover or a ``gain_scale_k`` was given."""
        return not (math.isinf(self.leak_scale_k) and math.isinf(self.gain_scale_k))

    def _ambient(self, ambient_c) -> float:
        t = super()._ambient(ambient_c)
        if t != self.reference_c and not self.follows_heat:
            warnings.warn(f"this VCSEL's figures hold at {self.reference_c:g} C and nothing in its law follows the heat (no rollover_a, no gain_scale_k): its light and speed at "
                          f"{t:g} C are those at {self.reference_c:g} C", VcselAmbientWarning, stacklevel=4)
        return t

    def _noise_blocks(self, op):
        st = op.steady
        stimulated = self._net(st.carriers, st.photons, st.temperature_c) * st.photons
        spent = self._recombination(st.carriers)
        return langevin_covariance((1 - self.spontaneous_fraction) * spent + self.injection_efficiency * min(op.leak_a, st.current_a) / _Q, stimulated,
                stimulated + 2 * self._absorption(st.photons), st.photons / self.tau_p_s, self.spontaneous_fraction * spent)

    def _absorption(self, s) -> float:
        """Stimulated absorption, 1/s: g N_tr S, its value at ``reference_c`` whatever the heat does to the gain. With it the emission is the net rate plus this, and the inversion factor at
        the clamp, n_sp = 1 + g N_tr tau_p = N_th / (N_th - N_tr), is the cool laser's at every temperature. A hotter laser needs more carriers for the same gain, so its n_sp is if anything
        higher. ``gain_scale_k`` says nothing about it: it is a fit to a bandwidth, and read as a move of the transparency it would put N_tr below 0."""
        return self.gain_per_s * self.transparency * s

    def _resistors(self, op, port):
        """The laser's own resistance lies in series with the junction: its noise voltage drives a current round the branch, out of the node's capacitance and into the
        carriers at once, of e / (dV/dI), R / (dV/dI) of the resistance's own Norton current. The port's lies at the node and reaches the junction through it."""
        slope = 1.0 / self.differential_resistance(op.steady.current_a)
        share, into = self.resistance_ohm * slope, self.injection_efficiency / _Q
        net = port.network(self.capacitance_f)
        if net is not None:
            return [(self.resistance_ohm, share * np.append(net.draw, [into, 0.0, 0.0])), *_port_resistors(net, port, 3)]
        if self._carrier_index(port):
            c = port.shunt_f(self.capacitance_f)
            out = [(self.resistance_ohm, share * np.array([-1.0 / c, into, 0.0, 0.0]))]
            return out if math.isinf(port.r_ohm) else [*out, (port.r_ohm, np.array([1.0 / c, 0.0, 0.0, 0.0]))]
        g = port.conductance()
        if g == 0.0:                                               # an ideal current source holds the current whatever the resistance does
            return []
        behind = into * g / (slope + g)                            # no capacitance: the two in one loop
        return [(self.resistance_ohm, np.array([share * behind, 0.0, 0.0])), (1.0 / g, np.array([into * slope / (slope + g), 0.0, 0.0]))]

    # in time
    draws = 2

    def _plan(self, fs_hz, op, port, substeps, alpha):
        jac, net = self._linear(op.steady.current_a, op.ambient_c, port, False)[1], port.network(self.capacitance_f)
        if net is not None:                                        # the carriers and photons alone: the network is stepped exactly
            jac = jac[len(net.names):, len(net.names):]
        rate = float(np.max(np.abs(np.linalg.eigvals(jac))))
        if net is not None:                                        # and no half step longer than the node's time through the junction, whose bend is not in it
            rate = max(rate, 0.225 / (self.resistance_ohm * port.shunt_f(self.capacitance_f)))
        n = _substeps(rate, fs_hz, 0.45) if substeps is None else substeps
        h = 1.0 / (fs_hz * n)
        steps = None if net is None else self._network_steps(net, op.steady.current_a, h)
        return _RatePlan(self, op, port.conductance(), port.shunt_f(self.capacitance_f), n, h, alpha, port.series_ohm, steps)

    def _network_steps(self, net, bias_a, h) -> dict:
        """Half a substep of a port with coils, by how many times finer: exact in the network and in the junction's slope at the bias, G_0, second order in what the
        junction's curve adds to it. Each entry the matrix of the four states (module notes, those the port lacks held at 0), the drive's column, and
        the two of the junction's rest."""
        slope = 1.0 / self.differential_resistance(bias_a)
        a = net.a.copy()
        a[:, -1] += net.draw * slope
        slots = [_SLOTS.index(name) for name in net.names]
        out = {}
        for k in range(_MOST.bit_length()):
            half = 0.5 * h / 2 ** k
            p1, p2 = (half * m for m in _phi(half * a))
            whole = np.eye(4)
            whole[np.ix_(slots, slots)] = np.eye(len(slots)) + a @ p1
            columns = np.zeros((3, 4))
            columns[:, slots] = p1 @ net.drive, p1 @ net.draw, p2 @ net.draw
            out[2 ** k] = tuple(whole.ravel().tolist()), *(tuple(c) for c in columns.tolist())
        return {"slope": slope, **out}

    def _first(self, plan):
        st = plan.op.steady
        return (st.voltage_v if plan.steps is None else (0.0,) * 4, st.carriers, st.photons, st.temperature_c)

    def _advance(self, plan, y, phase, count, drive, normals):
        """The Runge-Kutta loop over a record of drive currents; ``normals`` is None (no noise) or an iterator of pairs."""
        v, n, s, t = y
        exp, log1p, sqrt = math.exp, math.log1p, math.sqrt
        st, h, gp, cap, nsub = plan.op.steady, plan.h_s, plan.g_port, plan.c_f, plan.substeps
        i_b, v_b, r, w, v_on = st.current_a, st.voltage_v, self.resistance_ohm, self.softness_v, self.turn_on_v
        i_0 = self.saturation_a
        wr, eq = w / r, self.injection_efficiency / _Q
        g0, e0, rp, t_g = self.gain_per_s, self.compression_per_s, 1.0 / self.tau_p_s, self.gain_scale_k
        n_th, rn, order = self.threshold_carriers, self.gamma0_per_s, self.recombination_order
        r_nth, bent = rn * n_th / order, rn * n_th * (1.0 / order - 1.0)
        b, watts, i_th, scale = self.spontaneous_fraction, self.watts_per_photon, self.threshold_a, self.leak_scale_k
        r_th, ambient, t_ref = self.thermal_resistance_k_per_w, plan.op.ambient_c, self.reference_c
        cool = -math.expm1(-h * nsub / self.thermal_tau_s)
        n_b6 = 6.0 * st.carriers
        leaks = not math.isinf(scale)
        stores = cap > 0
        icap = 1.0 / cap if stores else 0.0
        soak = 2.0 * self.gain_per_s * self.transparency
        steps = plan.steps
        coils = steps is not None                                   # the port's network steps itself, and gives the carriers the junction's current
        if coils:
            stores, slope = False, steps["slope"]
            i_j = 0.0
        lam_v = 0.0 if coils else (gp + 1.0 / r) * icap
        share = 1.0 / (1.0 + gp * (r + plan.series_ohm))
        s_per_a = eq / rp
        light, turned = [], []
        h_0, n_0 = h, nsub

        def slopes(v, n, s):
            if stores:
                x = (v - v_on) / w
                i = wr * (x + log1p(exp(-x)) if x > 0 else log1p(exp(x))) - i_0
                dv = (i_n - gp * (v - v_b) - i) * icap
                pump = eq * (i - leak) if i > leak else 0.0
            else:
                dv, pump = 0.0, held
            gs = (rp + g * (n - n_th) - e * s) * s
            sp = rn * n + bent if n > n_th else (r_nth * (n / n_th) ** order if n > 0.0 else 0.0)
            return dv, pump - sp - gs, gs - rp * s + b * sp

        def half_step(x, i):
            """The network half a substep on, from its states about the bias and the junction's current there: the same two after it."""
            x0, x1, x2, x3 = x
            rest = i - i_b - slope * x3
            y0 = m00 * x0 + m01 * x1 + m02 * x2 + m03 * x3 + f0 * d + p0 * rest
            y1 = m10 * x0 + m11 * x1 + m12 * x2 + m13 * x3 + f1 * d + p1 * rest
            y2 = m20 * x0 + m21 * x1 + m22 * x2 + m23 * x3 + f2 * d + p2 * rest
            y3 = m30 * x0 + m31 * x1 + m32 * x2 + m33 * x3 + f3 * d + p3 * rest
            z = (v_b + y3 - v_on) / w
            more = wr * (z + log1p(exp(-z)) if z > 0 else log1p(exp(z))) - i_0 - i_b - slope * y3 - rest
            y3 += q3 * more
            z = (v_b + y3 - v_on) / w
            return (y0 + q0 * more, y1 + q1 * more, y2 + q2 * more, y3), wr * (z + log1p(exp(-z)) if z > 0 else log1p(exp(z))) - i_0

        for d in drive:
            i_n = i_b + d
            leak = i_th * ((t - t_ref) / scale) ** 2 if leaks else 0.0
            m = exp((t_ref - t) / t_g)
            g, e = m * g0, m * e0
            most = (i_b + d * share) * s_per_a                          # the light its settled current would hold
            split = _split(h_0 * (rn + rp + (g + e) * (s if s > most else most) + lam_v))
            if coils:
                split = 1 << (split - 1).bit_length()               # the network's steps are ready for powers of two
                (m00, m01, m02, m03, m10, m11, m12, m13, m20, m21, m22, m23, m30, m31, m32, m33), (f0, f1, f2, f3), (p0, p1, p2, p3), (q0, q1, q2, q3) = steps[split]
                z = (v_b + v[3] - v_on) / w
                i_j = wr * (z + log1p(exp(-z)) if z > 0 else log1p(exp(z))) - i_0
            nsub, h = n_0 * split, h_0 / split
            half, sixth, mid, root_h = 0.5 * h, h / 6.0, nsub // 2, sqrt(h)
            chirp = 0.5 * plan.alpha * sixth * g
            if not stores and not coils:
                i_j, v = self._current_behind(i_n, gp, v_b, v)
                held = eq * (i_j - leak) if i_j > leak else 0.0
            for k in range(nsub):
                if k == mid:
                    light.append(s)
                    turned.append(phase)
                if coils:
                    held = eq * (i_j - leak) if i_j > leak else 0.0
                    v, i_j = half_step(v, i_j)
                    pump_mid = eq * (i_j - leak) if i_j > leak else 0.0
                    v, i_j = half_step(v, i_j)
                    pump_end = eq * (i_j - leak) if i_j > leak else 0.0
                    a1, b1, c1 = slopes(0.0, n, s)
                    held = pump_mid
                    n2 = n + half * b1
                    a2, b2, c2 = slopes(0.0, n2, s + half * c1)
                    n3 = n + half * b2
                    a3, b3, c3 = slopes(0.0, n3, s + half * c2)
                    held = pump_end
                    n4 = n + h * b3
                    a4, b4, c4 = slopes(0.0, n4, s + h * c3)
                else:
                    a1, b1, c1 = slopes(v, n, s)
                    n2 = n + half * b1
                    a2, b2, c2 = slopes(v + half * a1, n2, s + half * c1)
                    n3 = n + half * b2
                    a3, b3, c3 = slopes(v + half * a2, n3, s + half * c2)
                    n4 = n + h * b3
                    a4, b4, c4 = slopes(v + h * a3, n4, s + h * c3)
                phase += chirp * (n + 2.0 * (n2 + n3) + n4 - n_b6)
                if normals is not None:                             # the Langevin forces, at the rates the substep began with
                    spent = rn * n + bent if n > n_th else r_nth * (n / n_th) ** order
                    both = (rp + g * (n - n_th) - e * s + soak) * s + b * spent
                    if both < 0.0:                                  # far below threshold with bright light inside: never in a run of a published device (tests)
                        both = 0.0
                    d_nn = (1.0 - b) * spent + eq * leak + both
                    d_ss = both + rp * s
                    x1, x2 = next(normals), next(normals)
                    f_n = root_h * sqrt(d_nn) * x1
                    cross = -both / sqrt(d_nn) if d_nn > 0 else 0.0
                    rest = d_ss - cross * cross
                    f_s = root_h * (cross * x1 + (sqrt(rest) if rest > 0 else 0.0) * x2)
                else:
                    f_n = f_s = 0.0
                if not coils:
                    v += sixth * (a1 + 2.0 * (a2 + a3) + a4)
                n += sixth * (b1 + 2.0 * (b2 + b3) + b4) + f_n
                s += sixth * (c1 + 2.0 * (c2 + c3) + c4) + f_s
                if s < 0.0:
                    s = 0.0
                if n < 0.0:
                    n = 0.0
            if stores:
                x = (v - v_on) / w
                i_j = wr * (x + log1p(exp(-x)) if x > 0 else log1p(exp(x))) - i_0
                volts = v
            elif coils:
                volts = v_b + v[3]
            else:
                x = r * (i_j + i_0) / w
                volts = v if gp else v_on + w * (x + math.log(-math.expm1(-x)))
            t += cool * (ambient + r_th * (volts * i_j - watts * s) - t)
        return np.array(light) * watts, np.array(turned), (v, n, s, t), phase


class _RatePlan(NamedTuple):
    law: RateEquationLaw
    op: _RatePoint
    g_port: float
    c_f: float
    substeps: int
    h_s: float
    alpha: float
    series_ohm: float = 0.0
    steps: dict | None = None      # a port with coils: its half steps (RateEquationLaw._network_steps)


#: a port's states in the rate-equation law's stream
_SLOTS = ("v_drv", "i_peak", "i_series", "v_laser")


def _port_resistors(net: PortNetwork, port: VcselPort, after: int) -> list:
    """The port's resistances and what one ampere of each one's noise gives its states, ``after`` more states behind them."""
    pushes = [(port.r_ohm, net.port_r), (port.series_ohm, net.series * port.series_ohm)]
    return [(r, np.append(push, [0.0] * after)) for r, push in pushes if 0 < r < math.inf]


def _substeps(rate_per_s: float, fs_hz: float, reach: float) -> int:
    """An even number of substeps, each at most ``reach`` of the fastest rate's time."""
    return 2 * max(1, math.ceil(rate_per_s / (2.0 * reach * fs_hz)))


#: the most of a rate's time one Runge-Kutta or exponential step spans before a sample is split further, and the most it is split
_REACH, _MOST = 0.6, 256


def _split(reach: float) -> int:
    """How many times finer a sample is stepped: 1 while its steps span at most ``_REACH`` of the fastest rate's time."""
    if reach <= _REACH:
        return 1
    if not reach <= _REACH * _MOST:
        raise ValueError(f"its rates outrun the step {reach:.3g} times")
    return math.ceil(reach / _REACH)


def _root(f, lo, hi, f_lo, f_hi):
    """The root between two ends; an end that is a root to rounding, on the wrong side of 0, is the root."""
    from scipy.optimize import brentq

    if f_lo == 0:
        return lo
    if f_hi == 0:
        return hi
    if (f_lo > 0) == (f_hi > 0):
        end, value = (lo, f_lo) if abs(f_lo) < abs(f_hi) else (hi, f_hi)
        if abs(value) <= 1e-9 * max(abs(f_lo), abs(f_hi), abs(lo), abs(hi)):
            return end
    return float(brentq(f, lo, hi, xtol=1e-13, rtol=8.9e-16, maxiter=200))


# ------------------------------------------------------------------ the quantum-well law


class _WellPoint(NamedTuple):
    steady: VcselSteady
    barrier: float                 # carriers above the barriers
    ambient_c: float
    x: tuple                       # vcp, v1, v2, v3, w, n_A, S


#: samples between two updates of the temperature-dependent coefficients in a quantum-well stream (its heat moves in 100 ns)
_REFRESH = 64
#: how many times finer than at the bias a sample of a quantum-well stream can be stepped
_SPLITS = (1, 2, 4, 8, 16, 32)
#: the light, in units of the bias's, that a quantum-well stream's steps are exact about: a sample takes the nearest to its own at its start. A dark laser stepped as a bright one would gain or lose more
#: photons to the step's error than it holds, and turn on at the wrong time
_LEVELS = (0.0, 1.0, 2.0)
#: the most of the wells' and photons' fastest rate's time one of its steps spans
_WELL_REACH = 0.4
#: and the most the gain's part of its rates may be off the bias's over one step
_WELL_AWAY = 0.05


@dataclass(frozen=True)
class QuantumWellLaw(VcselLaw):
    """The five coupled circuits of Grabowski et al. 2021 (module notes): the input network and the junction's voltage, the carriers above
    the barriers n_B and in the wells n_A, the photons S and the temperature T. It has no defaults of its own: every value comes from a
    device's table (:mod:`linkelf.profiles.vcsel`).

    A value that follows the temperature is a tuple ``(value, d/dT, d2/dT2, ...)`` about 25 C, the k-th term divided by k! as in a Taylor
    series. Energies in eV, everything else in SI.

    Parameters
    ----------
    wells, well_m, barrier_m, aperture_m2 : int, float, float, float
        The number of quantum wells, one's thickness, the barrier region's, and the area the current is confined to.
    pad_inductance_h, pad_capacitance_f, pad_resistance_ohm : float
        The contact pad: L_p1 in series, then C_p and R_p3 in series across the mesa.
    mesa_ohm : tuple
        The mesa's whole resistance and its three temperature derivatives.
    mesa_shares, mesa_f : tuple
        How it divides over three sections, and the capacitance across each.
    depletion_f : float
        C_dep across the junction, above 0.
    barrier_gap_ev, cladding_gap_ev, well_gap_ev : tuple
        (E_g, dE_g/dT) of the three regions.
    barrier_masses, well_masses : tuple
        (electron, heavy hole), relative.
    injection_efficiency, barrier_tau_s, capture_s : float
    barrier_ideality, leak_ideality, well_ideality, escape_ideality : float
    barrier_richardson, well_richardson : float
        A/m^2/K^2.
    linear_per_s, radiative_m3_per_s, auger_m6_per_s : tuple
        A, B and C.
    gain_per_m, transparency_per_m3 : tuple
        a_0 and N_0.
    gain_offset_per_m3, compression_m3 : float
        N_S and epsilon.
    gain_red, gain_blue : tuple
        (a_1, a_2) where the resonance lies at or below the gain's peak wavelength, and above it.
    peak_m, peak_shift : tuple
        The gain peak's wavelength at no carriers with its temperature derivative, and its two derivatives with the carriers' density.
    resonance_m : tuple
    group_velocity, confinement, spontaneous_fraction : float
    absorption_per_s, bottom_per_s, top_per_s : tuple
        The photons' three loss rates; the light that leaves is the top mirror's.
    thermal_tau_s : float
    thermal_resistance_k_per_w : tuple
    einstein_spontaneous : bool, default False
        Take the spontaneous light into the mode from Einstein's relation, n_sp G per second, as the noise paper does (Grabowski et al.
        2022), instead of beta B n_A^2 / V_A.
    ambient_c : float, default 25

    Raises
    ------
    ValueError
        A thickness, an area, a pad or depletion element or a time not above 0; mesa sections that are not three, or shares that do not add
        up to 1; and, when it is asked for a steady state, a current past the law's thermal range.

    Notes
    -----
    The depletion capacitance lies across a voltage that is a function of the carriers, not of its own charge, so the state is the two
    charges together, w = n_B + (eta C_dep / q) U(n_B, n_A, T): its rate needs no derivative of U. The step is an exponential one about the
    bias (module notes); the temperature moves once a sample, and the coefficients that follow it are renewed every 64 samples.
    """

    wells: int
    well_m: float
    barrier_m: float
    aperture_m2: float
    pad_inductance_h: float
    pad_capacitance_f: float
    pad_resistance_ohm: float
    mesa_ohm: tuple
    mesa_shares: tuple
    mesa_f: tuple
    depletion_f: float
    barrier_gap_ev: tuple
    cladding_gap_ev: tuple
    well_gap_ev: tuple
    barrier_masses: tuple
    well_masses: tuple
    injection_efficiency: float
    barrier_tau_s: float
    capture_s: float
    barrier_ideality: float
    leak_ideality: float
    well_ideality: float
    escape_ideality: float
    barrier_richardson: float
    well_richardson: float
    linear_per_s: tuple
    radiative_m3_per_s: tuple
    auger_m6_per_s: tuple
    gain_per_m: tuple
    transparency_per_m3: tuple
    gain_offset_per_m3: float
    compression_m3: float
    gain_red: tuple
    gain_blue: tuple
    peak_m: tuple
    peak_shift: tuple
    resonance_m: tuple
    group_velocity: float
    confinement: float
    spontaneous_fraction: float
    absorption_per_s: tuple
    bottom_per_s: tuple
    top_per_s: tuple
    thermal_tau_s: float
    thermal_resistance_k_per_w: tuple
    einstein_spontaneous: bool = False
    ambient_c: float = 25.0

    def __post_init__(self):
        for name in ("well_m", "barrier_m", "aperture_m2", "pad_inductance_h", "pad_capacitance_f", "pad_resistance_ohm", "depletion_f",
                     "capture_s", "barrier_tau_s", "thermal_tau_s"):
            if not (math.isfinite(getattr(self, name)) and getattr(self, name) > 0):
                raise ValueError(f"a quantum-well law's {name} is finite and above 0, not {getattr(self, name)!r}")
        if (len(self.mesa_shares) != 3 or len(self.mesa_f) != 3 or abs(sum(self.mesa_shares) - 1) > 1e-9
                or min(*self.mesa_f, *self.mesa_shares) <= 0):
            raise ValueError("the mesa takes three shares above 0 that add up to 1, and three capacitances above 0")

    @property
    def well_volume_m3(self) -> float:
        return self.wells * self.well_m * self.aperture_m2

    @property
    def barrier_volume_m3(self) -> float:
        return self.barrier_m * self.aperture_m2

    def _at(self, t_c: float) -> tuple:
        """Every coefficient that follows the temperature."""
        d, t = t_c - 25.0, t_c + _ZERO_C
        vt = _K * t / _Q
        va, vb = self.well_volume_m3, self.barrier_volume_m3
        fill = _H * _H * self.well_m / (4 * math.pi * _K * t * _M0 * va)
        states = [2.0 * (_TWO_PI * _M0 * m * _K * t / _H ** 2) ** 1.5 * vb for m in self.barrier_masses]
        eb, ec = _taylor(self.barrier_gap_ev, d), _taylor(self.cladding_gap_ev, d)
        vesc, vleak = self.escape_ideality * vt, self.leak_ideality * vt
        kesc = self.well_richardson * self.aperture_m2 * t * t / _Q * math.exp(-eb / vesc)
        kleak = self.barrier_richardson * self.aperture_m2 * t * t / _Q * math.exp(-ec / vleak)
        lam, top = _taylor(self.resonance_m, d), _taylor(self.top_per_s, d)
        loss = _taylor(self.absorption_per_s, d) + _taylor(self.bottom_per_s, d) + top
        gv = self.confinement * self.group_velocity
        a0, n0, offset = _taylor(self.gain_per_m, d), _taylor(self.transparency_per_m3, d), lam - _taylor(self.peak_m, d)
        return (self.well_ideality * vt, _taylor(self.well_gap_ev, d), fill / self.well_masses[0], fill / self.well_masses[1],
                self.barrier_ideality * vt, eb, 1 / states[0], 1 / states[1], kesc, 1 / vesc, kleak, 1 / vleak,
                _taylor(self.linear_per_s, d), _taylor(self.radiative_m3_per_s, d) / va, _taylor(self.auger_m6_per_s, d) / va ** 2,
                gv * a0, 1.0 / (va * (n0 + self.gain_offset_per_m3)), self.gain_offset_per_m3 * va, offset, loss, _H * _C / lam * top,
                _taylor(self.mesa_ohm, d), self._transparent(a0, n0, offset) * va, lam)

    def _transparent(self, a0, n0, offset) -> float:
        """The density where the unsaturated gain is 0, by Newton steps from N_0."""
        n = n0
        for _ in range(40):
            x = offset - self.peak_shift[0] * n - 0.5 * self.peak_shift[1] * n * n
            a1, a2 = self.gain_red if x <= 0 else self.gain_blue
            g = a0 * math.log((n + self.gain_offset_per_m3) / (n0 + self.gain_offset_per_m3)) - a1 * x - a2 * x * x
            slope = a0 / (n + self.gain_offset_per_m3) + (a1 + 2 * a2 * x) * (self.peak_shift[0] + self.peak_shift[1] * n)
            step = g / slope
            n = max(n - step, 0.2 * n)
            if abs(step) < 1e-12 * n:
                break
        return n

    def _gain(self, n_a: float, c: tuple) -> float:
        """Gamma v_g g with no compression, 1/s."""
        dens = n_a / self.well_volume_m3
        x = c[18] - self.peak_shift[0] * dens - 0.5 * self.peak_shift[1] * dens * dens
        a1, a2 = self.gain_red if x <= 0 else self.gain_blue
        return c[15] * math.log(max((n_a + c[17]) * c[16], 1e-6)) - self.confinement * self.group_velocity * (a1 * x + a2 * x * x)

    @staticmethod
    def _well_level(n_a, c):
        """E_f,A, eV."""
        return c[1] + c[0] * (math.log(math.expm1(c[2] * n_a)) + math.log(math.expm1(c[3] * n_a)))

    @staticmethod
    def _barrier_level(n_b, c):
        """E_f,B, eV: Nilsson's fit of the Fermi integral's inverse, its removable singularity at n = N_i taken by its series."""
        level = 0.0
        for inv in (c[6], c[7]):
            u = n_b * inv
            d = u - 1.0
            level += -(1.0 - 0.5 * d + d * d / 3.0) / (2.0 + d) if -1e-4 < d < 1e-4 else math.log(u) / (1.0 - u * u)
            v = (1.329340388179137 * u) ** (2.0 / 3.0)
            level += v / (1.0 + (0.24 + 1.08 * v) ** -2)
        return c[5] + c[4] * level

    def _flows(self, n_a, s, c):
        """(E_f,A, escape, recombination, net stimulated, spontaneous into the mode, uncompressed gain) at a point."""
        ea, g0 = self._well_level(n_a, c), self._gain(n_a, c)
        spent = n_a * (c[12] + n_a * (c[13] + n_a * c[14]))
        squeeze = 1.0 + self.compression_m3 * self.confinement / self.well_volume_m3 * s
        if self.einstein_spontaneous:                              # n_sp G, n_sp = n_A / (n_A - n_tr)
            sp = n_a * g0 / squeeze / (n_a - c[22])
        else:
            sp = self.spontaneous_fraction * c[13] * n_a * n_a
        return ea, c[8] * (math.exp(ea * c[9]) - 1.0), spent, g0 / squeeze * s, sp, g0

    def _operating_point(self, current_a, ambient_c):
        eta, sq = self.injection_efficiency, self.compression_m3 * self.confinement / self.well_volume_m3
        tb = 1 / self.barrier_tau_s + 1 / self.capture_s

        def still(n_a, c):
            """The current that holds these carriers in the wells, with the barriers' carriers and the photons."""
            _, esc, spent, _, sp, g0 = self._flows(n_a, 0.0, c)
            loss = c[19]                                            # loss sq S^2 + (loss - g0 - sp sq) S - sp = 0
            qb = loss - g0 - (0.0 if self.einstein_spontaneous else sp * sq)
            disc = math.sqrt(qb * qb + 4 * loss * sq * sp)
            s = 2 * sp / (qb + disc) if qb > 0 else (-qb + disc) / (2 * loss * sq)
            n_b = self.capture_s * (spent + esc + g0 * s / (1 + sq * s))
            leak = c[10] * (math.exp(self._barrier_level(n_b, c) * c[11]) - 1.0) if n_b > 0 else 0.0
            return (n_b * tb - esc + leak) * _Q / eta, n_b, s

        def at(t_c):
            c = self._at(t_c)
            lo = hi = 0.3 * c[22]
            while still(hi, c)[0] < current_a:
                lo, hi = hi, hi * 1.1
            while still(lo, c)[0] > current_a:
                lo *= 0.5
            n_a = _root(lambda n: still(n, c)[0] - current_a, lo, hi, still(lo, c)[0] - current_a, still(hi, c)[0] - current_a)
            _, n_b, s = still(n_a, c)
            u = (n_a * self._well_level(n_a, c) + n_b * self._barrier_level(n_b, c)) / (n_a + n_b)
            v, p = u + current_a * c[21], c[20] * s
            return ambient_c + _taylor(self.thermal_resistance_k_per_w, t_c - 25.0) * (v * current_a - p) - t_c, c, n_a, n_b, s, u, v, p

        lo, f_lo = ambient_c, at(ambient_c)[0]
        hi, f_hi = lo, f_lo
        while f_hi > 0:
            lo, f_lo, hi = hi, f_hi, hi + 10.0
            if hi > ambient_c + 300.0:
                raise ValueError(f"the quantum-well law finds no steady temperature at {current_a * 1e3:g} mA: past its thermal range")
            f_hi = at(hi)[0]
        t_c = _root(lambda t: at(t)[0], lo, hi, f_lo, f_hi)
        _, c, n_a, n_b, s, u, v, p = at(t_c)
        mesa = [share * c[21] * current_a for share in self.mesa_shares]
        w = n_b + eta * self.depletion_f / _Q * u
        return _WellPoint(VcselSteady(float(current_a), v, p, t_c, n_a, s, c[23]), n_b, ambient_c, (v, *mesa, w, n_a, s))

    # the equations with every state free: the port's states, then vcp, v1, v2, v3, w, n_A, S, T
    def _head(self, port):
        """How many states the port adds: its capacitance's voltage and the inductor's current, none behind an ideal current source; with coils its network's
        states and the inductor's current."""
        net = port.network()
        if net is not None:
            return len(net.names) + 1
        if port.conductance() == 0.0 and port.shunt_f() == 0:
            return 0
        return 2 if port.shunt_f() > 0 else 1

    def _carrier_index(self, port):
        return self._head(port) + 4

    def _state(self, op, port):
        st, net = op.steady, port.network()
        if net is not None:
            head = (*net.bias(st.voltage_v, st.current_a, port.series_ohm).tolist(), st.current_a)
        else:
            head = ((), (st.current_a,), (st.voltage_v, st.current_a))[self._head(port)]
        return [*head, *op.x, st.temperature_c]

    def _barrier_carriers(self, w, n_a, ea, guess, c):
        """n_B of w = n_B + k U, to convergence, and U."""
        k = self.injection_efficiency * self.depletion_f / _Q
        n_b = guess
        for _ in range(100):
            u = (n_a * ea + n_b * self._barrier_level(n_b, c)) / (n_a + n_b)
            new = w - k * u
            if not new > 0:
                new = 0.5 * n_b
            done = abs(new - n_b) <= 1e-15 * n_b
            n_b = new
            if done:
                break
        return n_b, (w - n_b) / k

    def _derivatives(self, y, i_drive, op, port):
        head, st, c = self._head(port), op.steady, self._at(y[-1])
        vcp, v1, v2, v3, w, n_a, s, t = y[head:]
        ea, esc, spent, stim, sp, _ = self._flows(n_a, s, c)
        n_b, u = self._barrier_carriers(w, n_a, ea, op.barrier, c)
        node = v1 + v2 + v3 + u
        i_src, gp, net = st.current_a + i_drive, port.conductance(), port.network()
        if net is not None:
            i_l, v_port = y[head - 1], y[head - 2]
            out = (net.a @ (np.array(y[:head - 1]) - net.bias(st.voltage_v, st.current_a, port.series_ohm)) + net.drive * i_drive + net.draw * (i_l - st.current_a)).tolist()
            out.append((v_port - node) / self.pad_inductance_h)
        elif head == 0:
            i_l, v_port, out = i_src, node, []
        elif head == 1:
            i_l = y[0]
            v_port = st.voltage_v + (i_src - i_l) / gp
            out = [(v_port - node) / self.pad_inductance_h]
        else:
            v_port, i_l = y[0], y[1]
            out = [(i_src - gp * (v_port - st.voltage_v) - i_l) / port.shunt_f(), (v_port - node) / self.pad_inductance_h]
        i_pad = (node - vcp) / self.pad_resistance_ohm
        i_m = i_l - i_pad
        out.append(i_pad / self.pad_capacitance_f)
        out += [(i_m - v / (share * c[21])) / cap for v, share, cap in zip((v1, v2, v3), self.mesa_shares, self.mesa_f)]
        leak, taken = c[10] * (math.exp(self._barrier_level(n_b, c) * c[11]) - 1.0), n_b / self.capture_s
        out.append(self.injection_efficiency * i_m / _Q - n_b / self.barrier_tau_s - taken + esc - leak)
        out.append(taken - spent - esc - stim)
        out.append(stim + sp - c[19] * s)
        p = c[20] * s
        heat = _taylor(self.thermal_resistance_k_per_w, t - 25.0) * (v_port * i_l - p)
        out.append((heat - (t - op.ambient_c)) / self.thermal_tau_s)
        return out, p, v_port

    def _series_impedance(self, f_hz):
        return 2j * np.pi * f_hz * self.pad_inductance_h

    def _noise_blocks(self, op):
        st, c = op.steady, self._at(op.steady.temperature_c)
        n_a, s, n_b = st.carriers, st.photons, op.barrier
        _, esc, spent, stim, _, _ = self._flows(n_a, s, c)
        leak = c[10] * (math.exp(self._barrier_level(n_b, c) * c[11]) - 1.0)
        swap = n_b / self.capture_s + esc
        cov = np.zeros((3, 3))
        cov[1:, 1:] = langevin_covariance(max(spent, 0.0), stim, stim * (n_a + c[22]) / (n_a - c[22]), c[19] * s)
        cov[0, 0] = n_b / self.barrier_tau_s + leak + swap
        cov[1, 1] += swap
        cov[0, 1] = cov[1, 0] = -swap
        return cov

    def _resistors(self, op, port):
        head, r_m = self._head(port), self._at(op.steady.temperature_c)[21]
        n = head + 8

        def push(rows):
            col = np.zeros(n)
            for row, value in rows:
                col[row] = value
            return col

        out = [(share * r_m, push([(head + 1 + k, 1.0 / cap)])) for k, (share, cap) in enumerate(zip(self.mesa_shares, self.mesa_f))]
        pad = [(head, 1.0 / self.pad_capacitance_f), *((head + 1 + k, -1.0 / cap) for k, cap in enumerate(self.mesa_f)),
               (head + 4, -self.injection_efficiency / _Q)]
        out.append((self.pad_resistance_ohm, push(pad)))
        net = port.network()
        if net is not None:
            return out + _port_resistors(net, port, n - len(net.names))
        if head and not math.isinf(port.r_ohm):
            out.append((port.r_ohm, push([(0, 1.0 / port.shunt_f() if head == 2 else port.r_ohm / self.pad_inductance_h)])))
        return out

    # in time
    draws = 5

    def _plan(self, fs_hz, op, port, substeps, alpha):
        jac = self._linear(op.steady.current_a, op.ambient_c, port, False)[1]
        k = self._carrier_index(port)
        rate = float(np.max(np.abs(np.linalg.eigvals(jac[k:, k:]))))      # the carriers and photons: the linear network is stepped exactly
        n = _substeps(rate, fs_hz, 0.25) if substeps is None else substeps
        h = 1.0 / (fs_hz * n)
        st, c = op.steady, self._at(op.steady.temperature_c)
        step = 1e-6 * st.carriers
        steeper = (self._gain(st.carriers + step, c) - self._gain(st.carriers - step, c)) / (2 * step)
        steps = []
        for level in _LEVELS:                                       # the light's pull on the carriers follows the light: the same linearization with more of it, or none
            near = jac.copy()
            near[k + 1, k + 1] -= (level - 1) * steeper * st.photons
            near[k + 2, k + 1] += (level - 1) * steeper * st.photons
            sizes = {}
            for split in _SPLITS:
                p1, p2 = (h / split * m for m in _phi(near * h / split))
                sizes[split] = (p1, np.hstack([p1 - p2 - p2 @ near @ p1, p2]))
            steps.append(sizes)
        ohm = float(self.impedance(np.array([1e6]), st.current_a, op.ambient_c, thermal=False).real[0])
        return _WellPlan(self, op, port, n, h, alpha, steps, steeper, 1.0 / (1.0 + port.conductance() * (ohm + port.series_ohm)))

    def _first(self, plan):
        y = self._state(plan.op, plan.port)
        return (*y[:-1], plan.op.barrier, y[-1], y[-1])

    def _advance(self, plan, y, phase, count, drive, normals):
        """The exponential loop over a record of drive currents (class notes)."""
        exp, expm1, log, sqrt = math.exp, math.expm1, math.log, math.sqrt
        *x, n_b, t_coef, t = y
        op, st, port, h, nsub = plan.op, plan.op.steady, plan.port, plan.h_s, plan.substeps
        head = self._head(port)
        gp, i_b, v_b = port.conductance(), st.current_a, st.voltage_v
        ig = 1.0 / gp if gp else 0.0
        il, icp, irp = 1.0 / self.pad_inductance_h, 1.0 / self.pad_capacitance_f, 1.0 / self.pad_resistance_ohm
        ic1, ic2, ic3 = (1.0 / c for c in self.mesa_f)
        sh1, sh2, sh3 = self.mesa_shares
        ic_port = 1.0 / port.shunt_f() if port.shunt_f() > 0 else 0.0
        coils = port.network()
        if coils is not None:                                       # the port's network, row by row, about its bias
            x_b = coils.bias(v_b, i_b, port.series_ohm).tolist()
            rows = [([(j, a) for j, a in enumerate(row) if a], u, q) for row, u, q in zip(coils.a.tolist(), coils.drive.tolist(), coils.draw.tolist())]
            node_at = head - 2
        kc = self.injection_efficiency * self.depletion_f / _Q
        ikc, eq = 1.0 / kc, self.injection_efficiency / _Q
        rb, rcap = 1 / self.barrier_tau_s, 1 / self.capture_s
        va = self.well_volume_m3
        iva, gv, ns = 1.0 / va, self.confinement * self.group_velocity, self.compression_m3 * self.confinement / va
        ps1, ps2 = self.peak_shift[0], 0.5 * self.peak_shift[1]
        (red1, red2), (blue1, blue2) = ((gv * a, gv * b) for a, b in (self.gain_red, self.gain_blue))
        beta, einstein = self.spontaneous_fraction, self.einstein_spontaneous
        dot, arr = np.dot, np.array
        rate_b = rcap + self._at(st.temperature_c)[19]
        light_per_a = self.injection_efficiency / _Q / self._at(st.temperature_c)[19]
        cool = -expm1(-h * nsub / self.thermal_tau_s)
        ref = self._gain(st.carriers, self._at(st.temperature_c))
        h_0, n_0 = h, nsub
        light, turned = [], []
        two3 = 2.0 / 3.0

        def renewed(t_coef):
            c = self._at(t_coef)
            return (_taylor(self.thermal_resistance_k_per_w, t_coef - 25.0), *c[:23], *(1.0 / (sh * c[21]) for sh in (sh1, sh2, sh3)))

        (r_th, va_t, ega, ca, cb, vb_t, egb, ib1, ib2, kesc, ivesc, kleak, ivleak, srh, rad, aug, a0, in0, nsv, off, loss, watts, _, ntr,
         y1, y2, y3) = renewed(t_coef)

        def slopes(z, n_b):
            """dz/dt, with n_B, the uncompressed gain and the flows the noise and the heat need. n_B takes one Newton step from the last
            one's, and U then follows from w."""
            if head == 0:
                i_l = i_src
                vcp, v1, v2, v3, w, n_a, s = z
            elif head == 1:
                i_l, vcp, v1, v2, v3, w, n_a, s = z
            elif coils is None:
                v_p, i_l, vcp, v1, v2, v3, w, n_a, s = z
            else:
                *_, i_l, vcp, v1, v2, v3, w, n_a, s = z
            ea = ega + va_t * (log(expm1(ca * n_a)) + log(expm1(cb * n_a)))
            u1, u2 = n_b * ib1, n_b * ib2
            d1 = u1 - 1.0
            part = -(1.0 - 0.5 * d1 + d1 * d1 / 3.0) / (2.0 + d1) if -1e-4 < d1 < 1e-4 else log(u1) / (1.0 - u1 * u1)
            q1, q2 = (1.329340388179137 * u1) ** two3, (1.329340388179137 * u2) ** two3
            e1, e2 = 0.24 + 1.08 * q1, 0.24 + 1.08 * q2
            eb = egb + vb_t * (part + q1 / (1.0 + 1.0 / (e1 * e1)) + log(u2) / (1.0 - u2 * u2) + q2 / (1.0 + 1.0 / (e2 * e2)))
            tot = n_a + n_b
            u = (n_a * ea + n_b * eb) / tot
            n_b = n_b - (n_b + kc * u - w) / (1.0 + kc * (eb - u + 2.0 * vb_t) / tot)
            node = v1 + v2 + v3 + (w - n_b) * ikc
            i_p = (node - vcp) * irp
            i_m = i_l - i_p
            esc, leak = kesc * (exp(ea * ivesc) - 1.0), kleak * (exp(eb * ivleak) - 1.0)
            dens = n_a * iva
            xg = off - ps1 * dens - ps2 * dens * dens
            g0 = a0 * log((n_a + nsv) * in0) - (red1 * xg + red2 * xg * xg if xg <= 0 else blue1 * xg + blue2 * xg * xg)
            net = g0 / (1.0 + ns * s)
            stim = net * s
            spent = n_a * (srh + n_a * (rad + n_a * aug))
            sp = n_a * net / (n_a - ntr) if einstein else beta * rad * n_a * n_a
            taken = n_b * rcap
            f = [i_p * icp, (i_m - v1 * y1) * ic1, (i_m - v2 * y2) * ic2, (i_m - v3 * y3) * ic3,
                 eq * i_m - n_b * rb - taken + esc - leak, taken - spent - esc - stim, stim + sp - loss * s]
            if coils is not None:
                moved = [p - q for p, q in zip(z, x_b)]
                f[:0] = [sum([a * moved[j] for j, a in row]) + u * d + q * (i_l - i_b) for row, u, q in rows]
                f.insert(head - 1, (z[node_at] - node) * il)
            elif head == 1:
                f.insert(0, (v_b + (i_src - i_l) * ig - node) * il)
            elif head == 2:
                f[:0] = ((i_src - gp * (v_p - v_b) - i_l) * ic_port, (v_p - node) * il)
            return f, n_b, g0, (n_b * rb + leak, taken + esc, spent, stim, node)

        for d in drive:
            i_src = i_b + d
            if count % _REFRESH == 0:
                t_coef = t
                (r_th, va_t, ega, ca, cb, vb_t, egb, ib1, ib2, kesc, ivesc, kleak, ivleak, srh, rad, aug, a0, in0, nsv, off, loss, watts,
                 _, ntr, y1, y2, y3) = renewed(t_coef)
            count += 1
            settled = (i_b + d * plan.share) * light_per_a
            reach = h_0 * (rate_b + plan.steeper * max(x[-1], settled)) / _WELL_REACH
            level = min(range(len(_LEVELS)), key=lambda j: abs(x[-1] - _LEVELS[j] * st.photons))
            away = h_0 * plan.steeper * (abs(x[-2] - st.carriers) + abs(x[-1] - _LEVELS[level] * st.photons)) / _WELL_AWAY      # from the point its step is exact about
            if away > reach:
                reach = away
            split = next((k for k in _SPLITS if reach <= k), 0)
            if not split:
                raise ValueError(f"its rates outrun the step {reach:.3g} times")
            first, second = plan.steps[level][split]
            nsub, h = n_0 * split, h_0 / split
            mid, chirp, root_h = nsub // 2, 0.25 * plan.alpha * h, sqrt(h)
            for k in range(nsub):
                if k == mid:
                    light.append(watts * x[-1])
                    turned.append(phase)
                f0, n_b, g0, flows = slopes(x, n_b)
                z = [p + r for p, r in zip(x, dot(first, arr(f0)).tolist())]
                f1, n_b, g1, _ = slopes(z, n_b)
                new = [p + r for p, r in zip(x, dot(second, arr(f0 + f1)).tolist())]
                phase += chirp * (g0 + g1 - 2.0 * ref)
                if normals is not None:
                    n_a, s = x[-2], x[-1]
                    f_ab = root_h * sqrt(flows[1]) * next(normals)
                    f_as = root_h * sqrt(abs(flows[3] * (n_a + ntr) / (n_a - ntr))) * next(normals)
                    new[-3] += root_h * sqrt(flows[0]) * next(normals) - f_ab
                    new[-2] += f_ab - f_as + root_h * sqrt(max(flows[2], 0.0)) * next(normals)
                    new[-1] += f_as + root_h * sqrt(loss * s) * next(normals)
                x = new
                if x[-1] < 0.0:
                    x[-1] = 0.0
            i_l = i_src if head == 0 else x[head - 1]
            volts = flows[4] if head == 0 else (x[node_at] if coils is not None else v_b + (i_src - i_l) * ig if head == 1 else x[0])
            t += cool * (op.ambient_c + r_th * (volts * i_l - watts * x[-1]) - t)
        return np.array(light), np.array(turned), (*x, n_b, t_coef, t), phase


class _WellPlan(NamedTuple):
    law: QuantumWellLaw
    op: _WellPoint
    port: VcselPort
    substeps: int
    h_s: float
    alpha: float
    steps: list                    # per brightness of _LEVELS, by how many times finer: h phi_1(h J), and the corrector's weights of the two slopes
    steeper: float                 # dG/dN at the bias, 1/s
    share: float                   # of the port's current that reaches the laser, settled


def _taylor(coefficients, d):
    total, term = 0.0, 1.0
    for k, value in enumerate(coefficients):
        if k:
            term *= d / k
        total += value * term
    return total


def _phi(m: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """phi_1(M) = M^-1 (e^M - 1) and phi_2(M) = M^-2 (e^M - 1 - M), from one exponential of a block matrix, which needs no inverse."""
    from scipy.linalg import expm

    n = m.shape[0]
    block = np.zeros((3 * n, 3 * n))
    block[:n, :n] = m
    block[:n, n:2 * n] = np.eye(n)
    block[n:2 * n, 2 * n:] = np.eye(n)
    e = expm(block)
    return e[:n, n:2 * n], e[:n, 2 * n:]


# ------------------------------------------------------------------ streams


class VcselStream(NamedTuple):
    """A VCSEL between reads (:func:`vcsel_new`, :func:`vcsel_read`): data, so reading it does not change it."""

    plan: object                   # the law, its bias, its port and the step
    y: tuple                       # the state, the temperature last
    phase_rad: float
    count: int                     # samples read
    generator: object              # (bit generator type, its state), None without noise

    @property
    def substeps(self) -> int:
        """Substeps per sample."""
        return self.plan.substeps

    @property
    def temperature_c(self) -> float:
        return self.y[-1]


def vcsel_new(law: VcselLaw, fs_hz: float, bias_a: float, *, ambient_c: float | None = None, port: VcselPort = VcselPort(),
              chirp_alpha: float = 0.0, rng: np.random.Generator | None = None, substeps: int | None = None) -> VcselStream:
    """A VCSEL at rest at its bias, ready to be driven by :func:`vcsel_read`.

    Parameters
    ----------
    law : VcselLaw
    fs_hz : float
        Sample rate.
    bias_a : float
        The bias current, above 0.
    ambient_c : float, optional
        None: the law's.
    port : VcselPort
        What drives it (default: an ideal current source).
    chirp_alpha : float, default 0
        alpha, the linewidth enhancement factor.
    rng : numpy.random.Generator, optional
        Draws the Langevin forces; None: no noise.
    substeps : int, optional
        Substeps per sample, even; None: from the fastest rate at the bias.

    Returns
    -------
    VcselStream

    Raises
    ------
    ValueError
        A rate or a bias not above 0, a port :class:`VcselPort` refuses, substeps that are not an even number of 2 or more.

    Examples
    --------
    A step from 2 to 4 mA of drive about a 3 mA bias, 0.5 W/A above 0.5 mA:

    >>> law = RateEquationLaw.from_figures(threshold_a=0.5e-3, slope_w_per_a=0.5, d_hz_per_sqrt_a=8e9 / 1e-3 ** 0.5, k_s=0.25e-9,
    ...                                    gamma0_per_s=10e9, wavelength_m=1060e-9, turn_on_v=1.6, resistance_ohm=150.0)
    >>> s = vcsel_new(law, 1e12, 3e-3)
    >>> p, phase, s = vcsel_read(s, np.repeat([-1e-3, 1e-3], 1000))
    >>> np.round(p[[999, 1999]] * 1e3, 3).tolist()                       # settled, mW
    [0.75, 1.75]
    >>> round(float(p.max() / p[-1]), 2)                                  # the overshoot
    1.28
    """
    if not (math.isfinite(fs_hz) and fs_hz > 0 and math.isfinite(bias_a) and bias_a > 0):
        raise ValueError("a VCSEL's stream takes a sample rate and a bias current above 0")
    if substeps is not None and not (int(substeps) == substeps and substeps >= 2 and substeps % 2 == 0):
        raise ValueError(f"substeps is an even number of 2 or more, not {substeps!r}")
    op = law._operating_point(float(bias_a), law._ambient(ambient_c))
    plan = law._plan(float(fs_hz), op, port, None if substeps is None else int(substeps), float(chirp_alpha))
    held = None if rng is None else (type(rng.bit_generator), rng.bit_generator.state)
    return VcselStream(plan, law._first(plan), 0.0, 0, held)


def vcsel_read(stream: VcselStream, drive_a) -> tuple[np.ndarray, np.ndarray, VcselStream]:
    """Drive a VCSEL with a record of its port's source current, about the bias, each value held over its sample.

    Parameters
    ----------
    stream : VcselStream
    drive_a : array_like
        The source's current per sample, A; the bias is the stream's.

    Returns
    -------
    (numpy.ndarray, numpy.ndarray, VcselStream)
        The light in W and the field's phase in rad at each sample's middle, and the stream after the record.

    Raises
    ------
    ValueError
        A drive that is not finite, or one that takes the laser out of its law's range: rates no split of a sample can follow, or a source that pulls the current of a quantum-well law
        backwards until no carriers are left. The message names the sample.
    """
    x = np.asarray(drive_a, dtype=float).ravel()
    if x.size == 0:
        return np.empty(0), np.empty(0), stream
    if not np.all(np.isfinite(x)):
        raise ValueError("a VCSEL's drive is finite")
    normals, held = None, stream.generator
    if held is not None:
        kind, state = held
        rng = np.random.Generator(kind())
        rng.bit_generator.state = state
        known = rng.standard_normal(stream.plan.law.draws * x.size * stream.plan.substeps).tolist()       # every sample takes this many
        normals = itertools.chain(known, iter(rng.standard_normal, None))                                 # and one stepped finer more
    law, seen = stream.plan.law, []
    try:
        p, phase, y, last = law._advance(stream.plan, stream.y, stream.phase_rad, stream.count, _counted(x.tolist(), seen), normals)
    except (ValueError, OverflowError, ZeroDivisionError) as err:
        why = str(err) if str(err).startswith("its rates") else "the source pulls the current backwards until no carriers are left"
        raise ValueError(f"the drive takes the VCSEL out of its law's range at sample {stream.count + len(seen) - 1} of the stream ({x[len(seen) - 1]:.4g} A about a bias of "
                         f"{stream.plan.op.steady.current_a:.4g} A): {why}") from err
    if held is not None:
        held = (kind, rng.bit_generator.state)
    return p, phase, stream._replace(y=y, phase_rad=last, count=stream.count + x.size, generator=held)


def _counted(values, seen):
    """The values one by one, each noted as it is handed out."""
    for v in values:
        seen.append(None)
        yield v
