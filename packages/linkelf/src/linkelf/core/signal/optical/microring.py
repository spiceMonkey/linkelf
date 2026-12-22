"""Micro-ring resonator: the all-pass ring, its coupled-mode equation in time, and the small-signal response of a ring modulator.

A ring of round-trip length L and group index n_g next to a bus waveguide (an all-pass ring: one bus, the through port
only). Convention: :mod:`linkelf.core.signal.optical.field` (the real field is Re{E exp(+j w t)}, a travelled phase is exp(-j phi)).

**The ring as a whole** (:func:`ring_all_pass_transmission`). With r the bus's self-coupling (field; the power coupled
into the ring per pass is kappa^2 = 1 - r^2) and a the round-trip field amplitude (its loss), the through-port field
transmission is

    t = (r - a exp(-j phi)) / (1 - r a exp(-j phi)),

phi the round-trip phase, a multiple of 2 pi on resonance (W. Bogaerts et al., "Silicon microring resonators", Laser
Photonics Rev. 6(1), 2012, the all-pass ring). Near a resonance at f_res, phi = 2 pi m - w0 T_rt with
w0 = 2 pi (f_res - f) and T_rt = n_g L / c the round-trip time (:func:`ring_round_trip_s`).

**The ring in time** (:func:`micro_ring_new`, :func:`micro_ring_read`). Near one resonance the ring is one mode of
amplitude a(t), |a|^2 the energy it stores, which obeys the coupled-mode equation in time

    da/dt = (j w0(t) - 1/tau) a + kappa s_in,    s_out = s_in - kappa a,    kappa = sqrt(2 / tau_e),

on the envelopes of the laser's carrier, w0 = 2 pi (f_res - f_laser) the detuning of the resonance from the laser, and
1/tau = 1/tau_e + 1/tau_l the decay rate of the stored energy's amplitude, through the coupling (tau_e) and the loss
(tau_l) (H. A. Haus, *Waves and Fields in Optoelectronics*, Prentice-Hall 1984, chapter 7; B. E. Little et al.,
"Microring resonator channel dropping filters", J. Lightwave Technol. 15(6), 1997). The amplitude decays per round trip as
the ring loses light, so 1/tau_e = -ln(r) / T_rt and 1/tau_l = -ln(a) / T_rt (:func:`ring_rates`); with these the
steady state agrees with the all-pass ring to third order in the round-trip loss, at its resonance and its width. A
modulator moves f_res with the drive (a depletion junction's carriers move the index), so w0 is a function of time.

Its steady state for a CW input (:func:`ring_through_transmission`) is the Lorentzian

    t(w0) = (1/tau_l - 1/tau_e - j w0) / (1/tau_l + 1/tau_e - j w0),

with a dip of depth |1/tau_l - 1/tau_e| / (1/tau_l + 1/tau_e) on resonance: zero at critical coupling (tau_e = tau_l),
under-coupled when tau_e > tau_l. The loaded quality factor is Q = w_res tau / 2, the resonance's full width at half
depth f_res / Q = 1 / (pi tau) (:func:`ring_rates_from_q`, :func:`ring_figures`).

**Integration** (:func:`micro_ring_read`). Over each sample the detuning, the loss and the input field are held constant
(a zero-order hold), and the equation is linear in a with constant coefficients there, so one step is exact:

    a[k+1] = exp(lambda_k dt) a[k] + kappa s_k (exp(lambda_k dt) - 1) / lambda_k,   lambda_k = j w0_k - 1/tau_k,

and the output is read at the middle of the hold, from the same exact step over half a sample:

    y_k = s_k - kappa a(t_k + dt/2),   a(t_k + dt/2) = exp(lambda_k dt/2) a[k] + kappa s_k (exp(lambda_k dt/2) - 1) / lambda_k.

The hold puts each sample's input at the middle of its interval on average, half a sample after the sample instant, and
the stored field read there lines up with it, while a sample stays the field at an instant, which a photodiode squares.
Read at the step's start, s_k - kappa a[k], the ring's path ran half a sample behind the through path, and near resonance,
where the output is a near-cancellation of the two, fluctuations near the ring's width read high (the phase-to-intensity
on a 20 GHz ring sampled at 1.6 THz 7 % high).

Against a continuous ring driven by the band-limited input whose samples are held, at a detuning held still, the ring's
path kappa^2 a / s at angular frequency w is the continuous ring's 1 / (j w - lambda) times

    ((v - u) / u) (sinh(v/2) / sinh((v - u)/2) - 1) = 1 + v (2v - u) / 24 + O(h^3),   u = lambda h,  v = j w h,

h = dt: second order in the step, and larger for a wider ring, a larger detuning and a higher frequency. For example, a
ring of 5 um radius, 5 % power coupling and 0.3 dB round-trip loss (43.5 GHz full width), its resonance 21 GHz below the
laser, at 53.125 GBd and 32 samples per UI (1.7 THz): v (2v - u) / 24 is 0.14 % at 30 GHz, and through a 30 GHz
photodiode the laser's RIN and phase noise at the decision are within 0.02 % and 0.12 % of the continuous ring's, a
drive's edge within 0.03 % of its swing (RMS). The
phase noise, the largest term, ranges wider at the same 32 samples per UI: -0.49 % on the same ring at 26.56 GBd,
-1.14 % with it 100 GHz from the laser, -0.52 % on an 80 GHz ring 60 GHz from it. Every read gives the exact steady
state. Since |exp(lambda dt)| < 1 the recursion is stable for any step. It is evaluated with cumulative sums and
products in blocks short enough that exp(sum of decays) stays far inside the floating-point range, so a long record costs
a few array operations. The amplitude carries from one read to the next, so the pieces of a record join into one read's
output up to rounding.

**Small-signal response** (:func:`ring_small_signal_response`). A small move delta of the resonance (rad/s) around a
steady state a_0, s_out0 moves the detected power by delta_P(W) = H(W) delta(W) with

    H(W) = -j kappa a_0 conj(s_out0) / (j W - lambda) + j kappa conj(a_0) s_out0 / (j W - conj(lambda)),

two poles at -1/tau +- j w0: the photon lifetime sets the width and the detuning sets a peak near |w0| (W. D. Sacher and
J. K. S. Poon, "Dynamics of microring resonator modulators", Opt. Express 16(20), 2008). A junction's electrical response
multiplies it. At a fixed loss the response is, with gamma = 1/tau and gamma_l = 1/tau_l,

    H(W) / H(0) = (1 + j W / (2 gamma_l)) (gamma^2 + w0^2) / ((j W + gamma)^2 + w0^2),

so its zero sits at -2 gamma_l whatever the detuning: an over-coupled ring (little loss beside its coupling) puts it low and
peaks, an under-coupled one puts it high. The two rings of one depth on resonance (:func:`ring_rates_from_q`) differ there.

**A loss that moves with the resonance.** A depletion junction changes the free carriers in the light's path, and with them
both the index (the resonance) and the absorption (the loss) (R. A. Soref and B. R. Bennett, "Electrooptical effects in
silicon", IEEE J. Quantum Electron. 23(1), 1987). To first order the loss moves in a fixed ratio to the resonance:

    1/tau_l(v) = 1/tau_l(bias) + q 2 pi (f_res(v) - f_res(bias)),   q = lambda d(alpha) / (4 pi d(n)),

alpha the power absorption and n the index; q > 0 when the loss falls as the resonance moves down, as it does in a depletion
junction under more reverse bias (J. Muller et al., "Optical peaking enhancement in high-speed ring modulators", Sci. Rep. 4,
6310, 2014: 0.074 measured, 0.051 from bulk coefficients near 1587 nm; Soref and Bennett's coefficients give about 0.04 for holes
to 0.12 for electrons). The steady state takes the moved loss (``loss_per_s`` of :func:`ring_through_transmission`), the recursion
takes it per sample, and the small-signal response its first-order term: the move delta of the resonance moves lambda by
(j - q) delta, so

    H(W) = -kappa [(j - q) a_0 conj(s_out0) / (j W - lambda) + (-j - q) conj(a_0) s_out0 / (j W - conj(lambda))],

whose numerator is 2 w0 (j W + 2 gamma_l) - 2 q ((gamma_e - gamma_l)(j W + gamma) + w0^2) up to a common factor: the loss's term
breaks the symmetry between the two sides of the resonance (``loss_shift_ratio`` of :func:`ring_small_signal_response`).

**Self-heating** (:func:`ring_self_heating`, :func:`ring_self_heating_states`). The light a ring absorbs heats it, and the
thermo-optic effect moves its resonance red, by K per W absorbed: f_res = f_res,cold - K P A(f_res - f_laser), A the fraction of
the bus's power absorbed (1 - |t|^2 for an all-pass ring, averaged over the drive's levels, :func:`ring_absorbed_fraction`). The
ring's thermal time constant (near 0.5 us, tens of thousands of UI at 53 GBd) is far longer than the data, so the shift follows
the mean absorbed power and is solved as a steady state: a cold detuning d_c (the heater's setting, the light off) holds the hot
detunings d with d_c = d + K P A(d). Where dd_c/dd > 0 a state is stable; where the curve d_c(d) folds the ring is bistable. For
a Lorentzian absorption A = A_max / (1 + (d / W)^2), W the half-width, the fold first appears at a peak shift K P A_max / W of
8 / (3 sqrt 3) = 1.5396 half-widths, its hot point at d = W / sqrt 3 (the resonance blue of the laser) and its cold point at
sqrt 3 W. The laser on the blue side of the hot resonance (d < 0) sits on the stable branch. Not modelled: the shift's dynamics
(a pattern's runs move the absorbed power little over the thermal time constant: for equiprobable bits over N UI the absorbed
power's rms is |A_0 - A_1| / (A_0 + A_1) / sqrt N of its mean, 0.1 % over 26,562 UI for a ring that absorbs 0.86 and 0.63 of the bus at its two levels),
and the wavelength lock's dynamics: the lock holds a set hot detuning, with a residual error as a corner.

**Self-heating in time** (:func:`micro_ring_read_thermal`). The heat the ring absorbs reaches its resonance
through one thermal pole, tau_th (about 0.5 us for a ring on a substrate, down to a few ns for a ring whose heat stays in the
waveguide): with P(t) = 2 (1/tau_l) |a|^2 the power the ring absorbs and dtheta the resonance's fall from the heater's balance,

    d(dtheta)/dt = (K (P - P_mean) - dtheta) / tau_th,    w0(t) = 2 pi (f_res,held - f_laser - dtheta),

K the shift per watt absorbed and P_mean the absorbed power the heater's setting balances (the lock holds the mean, so at the
static operating point of :func:`ring_self_heating` dtheta = 0 and the mean detuning is the set one). A still drive settles where
d + K P A(d) = d_set + K P_mean, the static solution; about it a small change settles with tau_th / (1 + G), G the static loop
gain. A run of N equal bits from the mean moves the resonance, open loop, by K P (A_bit - A_mean)(1 - exp(-N T / tau_th)), and
the loop divides it by 1 + G and speeds it up as much. The read is solved a block of samples at a time where the heat moves slowly
against a block, sample by sample where it does not: the same equations, to rounding.

**The add-drop ring** (:func:`add_drop_rates`, :func:`ring_add_drop_transmission`). A ring between two buses couples out on
the second, the drop port, at a rate 1/tau_d of its own: 1/tau = 1/tau_e + 1/tau_d + 1/tau_l. The coupled-mode equation is the
all-pass ring's with the drop coupling as one more loss, and the drop port carries s_drop = -kappa_d a, kappa_d = sqrt(2 / tau_d),
so in the steady state

    t = (1/tau_l + 1/tau_d - 1/tau_e - j w0) / (1/tau - j w0),   d = -2 sqrt(1/(tau_e tau_d)) / (1/tau - j w0),

with |t|^2 + |d|^2 + 4 / (tau_e tau_l) / (1/tau^2 + w0^2) = 1, the drop's peak 4 / (tau_e tau_d) tau^2 ((1 - Q_L/Q_i)^2 for equal
couplings) and its fall away from resonance 1 / (1 + (2 df / FWHM)^2): a demultiplexer's isolation of a neighbour df away
(Little et al. 1997). The recursion takes it exactly as the all-pass ring's (:class:`~linkelf.blocks.optical.RingFilter`).

That is one resonance. A ring's resonances repeat every free spectral range FSR = 1 / T_rt, and far from one the others add: with
an FSR given the steady state is the ring of that round trip, r_i = exp(-T_rt / tau_i) for each coupling and a = exp(-T_rt / tau_l),
phi = 2 pi (f - f_res) T_rt,

    t = (r_e - r_d a e^{-j phi}) / (1 - r_e r_d a e^{-j phi}),   d = -sqrt((1 - r_e^2)(1 - r_d^2) a) e^{-j phi / 2} / (1 - r_e r_d a e^{-j phi}),

every order at once, which near a resonance is the single resonance above to the square of T_rt / tau (the linewidth 57.24 against
57.2 GHz, the drop's peak within 0.001 dB, for 57.2 GHz and an FSR of 1.99 THz). Far from it the orders interfere: a neighbour
1,200 GHz away is isolated by 26.45 dB, where the single resonance gives 32.46 dB and the nearest order alone 28.83 dB.
"""

from __future__ import annotations

import cmath
import math
from typing import NamedTuple

import numpy as np

from linkelf.core.signal.optical.field import SPEED_OF_LIGHT_M_S

__all__ = ["RingRates", "RingFigures", "ring_round_trip_s", "ring_rates", "ring_rates_from_q", "ring_figures",
           "ring_through_transmission", "ring_all_pass_transmission", "ring_small_signal_response", "MicroRingStream",
           "micro_ring_new", "micro_ring_read", "ring_absorbed_fraction", "SelfHeating", "ring_self_heating_states",
           "ring_self_heating", "RingThermal", "micro_ring_read_thermal", "AddDropRates", "add_drop_rates",
           "ring_add_drop_transmission"]

#: the largest total decay, in units of the amplitude's e-folding, that one block of :func:`micro_ring_read` spans
_BLOCK_DECAY = 300.0


class RingRates(NamedTuple):
    """The decay rates of a ring's amplitude, 1/s: through the coupling to the bus and through its loss."""

    coupling_per_s: float      # 1 / tau_e
    loss_per_s: float          # 1 / tau_l

    @property
    def total_per_s(self) -> float:
        """1 / tau = 1 / tau_e + 1 / tau_l."""
        return self.coupling_per_s + self.loss_per_s


class RingFigures(NamedTuple):
    """What a data sheet states about a ring, from its rates and resonance frequency."""

    q_loaded: float                # w_res tau / 2
    q_intrinsic: float             # w_res tau_l / 2 (inf without loss)
    extinction_ratio_db: float     # 10 log10 of 1 / |t|^2 on resonance (inf at critical coupling)
    linewidth_hz: float            # full width at half depth, f_res / Q
    photon_lifetime_s: float       # tau / 2, the stored energy's lifetime
    coupling: str                  # "under", "critical" or "over"


def ring_round_trip_s(length_m, group_index):
    """Round-trip time of a ring, T_rt = n_g L / c.

    Parameters
    ----------
    length_m : array_like
        Round-trip length L in m (2 pi times the radius for a circle).
    group_index : float
        Group index n_g of the ring's waveguide (about 4.2 for a silicon strip waveguide at 1310 nm).

    Returns
    -------
    numpy.ndarray or float
        T_rt in s; 1 / T_rt is the free spectral range in Hz.

    Examples
    --------
    >>> round(float(ring_round_trip_s(2 * np.pi * 5e-6, 3.8)) * 1e15, 3)          # fs, a 5 um radius
    398.211
    """
    return float(group_index) * np.asarray(length_m, dtype=float) / SPEED_OF_LIGHT_M_S


def ring_rates(round_trip_s, *, power_coupling, round_trip_loss_db=0.0) -> RingRates:
    """A ring's decay rates from its round trip, coupling and loss: 1/tau_e = -ln(r) / T_rt, 1/tau_l = -ln(a) / T_rt.

    Parameters
    ----------
    round_trip_s : float
        T_rt in s (:func:`ring_round_trip_s`).
    power_coupling : float
        kappa^2, the fraction of the bus's power coupled into the ring per pass, in [0, 1); r = sqrt(1 - kappa^2).
    round_trip_loss_db : float, default 0
        Power lost per round trip in dB, 0 or more; a = 10^(-loss / 20).

    Returns
    -------
    RingRates

    Notes
    -----
    The amplitude falls by r a per round trip, so its decay rate is -ln(r a) / T_rt. The first-order form
    (1 - r^2) / (2 T_rt), common in texts, agrees to first order in 1 - r; this one matches the all-pass ring's depth
    on resonance to third order.

    Examples
    --------
    >>> r = ring_rates(4e-13, power_coupling=0.05, round_trip_loss_db=0.3)
    >>> round(r.coupling_per_s / 1e9, 3), round(r.loss_per_s / 1e9, 3)                 # 1/ns
    (64.117, 86.347)
    """
    t = float(round_trip_s)
    k2, loss = float(power_coupling), float(round_trip_loss_db)
    if not t > 0:
        raise ValueError("round_trip_s must be more than 0")
    if not 0.0 <= k2 < 1.0:
        raise ValueError("power_coupling is a fraction of the power, in [0, 1)")
    if loss < 0:
        raise ValueError("round_trip_loss_db cannot be negative")
    return RingRates(float(-0.5 * np.log1p(-k2) / t), float(loss * np.log(10.0) / 20.0 / t))


_REGIMES = ("under", "critical", "over")


#: why a finite extinction ratio needs its regime stated: the two rings of one depth respond differently
_REGIME_NEEDED = ("a loaded Q and a finite extinction ratio fit two rings, so the coupling regime must be stated: "
                 "coupling='under' (less coupling than loss: the small-signal response's zero at -2/tau_l lies high, so it "
                 "barely peaks) or coupling='over' (more coupling than loss: the zero lies low and the response peaks with the "
                 "detuning); an infinite extinction ratio (critical coupling) needs neither")


def ring_rates_from_q(q_loaded, extinction_ratio_db, resonance_hz, *, coupling=None) -> RingRates:
    """A ring's decay rates from its loaded Q and its extinction at resonance.

    1 / tau = pi f_res / Q, and the depth on resonance |t| = 10^(-ER / 20) = |1/tau_l - 1/tau_e| tau splits it: the loss
    takes (1 + |t|) / (2 tau) when the ring is under-coupled, the coupling when it is over-coupled. The two rings have one
    spectrum's depth and width but not one response: the small-signal response's zero sits at -2/tau_l (module notes), low and
    peaking for the over-coupled ring, high for the under-coupled one. A spectrum does not tell them apart, so the regime is
    stated, never assumed.

    Parameters
    ----------
    q_loaded : float
        Loaded quality factor, more than 0.
    extinction_ratio_db : float
        Off-resonance over on-resonance power, more than 0 dB; ``inf`` is critical coupling.
    resonance_hz : float
        f_res, optical frequency of the resonance.
    coupling : {"under", "over"}, optional
        Which of the two rings with this depth: less coupling than loss, or more. Needed for a finite extinction ratio; not at
        critical coupling.

    Returns
    -------
    RingRates

    Raises
    ------
    ValueError
        A Q, extinction ratio or frequency not above 0, an unknown regime, or a finite extinction ratio with no regime.

    Examples
    --------
    >>> r = ring_rates_from_q(7000.0, 10.0, 229e12, coupling="under")
    >>> f = ring_figures(r, 229e12)
    >>> round(f.q_loaded, 6), round(f.extinction_ratio_db, 9), f.coupling, round(f.linewidth_hz / 1e9, 3)
    (7000.0, 10.0, 'under', 32.714)
    """
    q, er, f0 = float(q_loaded), float(extinction_ratio_db), float(resonance_hz)
    if not q > 0 or not er > 0 or not f0 > 0:
        raise ValueError("q_loaded, extinction_ratio_db and resonance_hz must be more than 0")
    if coupling is not None and coupling not in ("under", "over"):
        raise ValueError('coupling is "under" or "over"')
    if coupling is None and not np.isinf(er):
        raise ValueError(_REGIME_NEEDED)
    total = np.pi * f0 / q
    depth = 0.0 if np.isinf(er) else 10.0 ** (-er / 20.0)
    big, small = float(0.5 * total * (1.0 + depth)), float(0.5 * total * (1.0 - depth))
    return RingRates(small, big) if coupling == "under" else RingRates(big, small)


def ring_figures(rates: RingRates, resonance_hz) -> RingFigures:
    """Q, extinction ratio, linewidth and photon lifetime of a ring.

    Parameters
    ----------
    rates : RingRates
    resonance_hz : float
        f_res, optical frequency of the resonance.

    Returns
    -------
    RingFigures

    Examples
    --------
    >>> f = ring_figures(RingRates(5e10, 1e11), 229e12)
    >>> round(f.q_loaded, 3), round(f.extinction_ratio_db, 6), f.coupling, round(f.photon_lifetime_s * 1e12, 6)
    (4796.165, 9.542425, 'under', 3.333333)
    """
    w0 = 2.0 * np.pi * float(resonance_hz)
    e, l = float(rates.coupling_per_s), float(rates.loss_per_s)
    total = e + l
    if not total > 0:
        raise ValueError("a ring with no coupling and no loss has no finite Q")
    depth = abs(l - e) / total
    with np.errstate(divide="ignore"):
        er = -20.0 * np.log10(depth) if depth > 0 else np.inf
        q_int = w0 / (2.0 * l) if l > 0 else np.inf
    regime = "critical" if np.isclose(e, l, rtol=1e-12, atol=0.0) else ("under" if e < l else "over")
    return RingFigures(w0 / (2.0 * total), q_int, float(er), total / np.pi, 0.5 / total, regime)


def ring_through_transmission(detuning_hz, rates: RingRates, *, loss_per_s=None):
    """Steady-state through-port field transmission of the coupled-mode ring, at a resonance-minus-laser detuning.

    Parameters
    ----------
    detuning_hz : array_like
        f_res - f_laser in Hz: positive when the resonance is above the laser (on the blue side).
    rates : RingRates
    loss_per_s : array_like, optional
        1/tau_l at each detuning, for a loss that moves with the drive (module notes); None: the rates'.

    Returns
    -------
    numpy.ndarray or complex
        t = (1/tau_l - 1/tau_e - j w0) / (1/tau_l + 1/tau_e - j w0), w0 = 2 pi detuning.

    Examples
    --------
    >>> r = RingRates(1e11, 1e11)                                                    # critical coupling
    >>> abs(complex(ring_through_transmission(0.0, r))), round(abs(complex(ring_through_transmission(1e12, r))), 6)
    (0.0, 0.999494)
    >>> round(abs(complex(ring_through_transmission(0.0, r, loss_per_s=0.9e11))) ** 2, 6)   # less loss: over-coupled
    0.00277
    """
    w0 = 2.0 * np.pi * np.asarray(detuning_hz, dtype=float)
    e = float(rates.coupling_per_s)
    l = float(rates.loss_per_s) if loss_per_s is None else np.asarray(loss_per_s, dtype=float)
    return (l - e - 1j * w0) / (l + e - 1j * w0)


def ring_all_pass_transmission(detuning_hz, round_trip_s, *, power_coupling, round_trip_loss_db=0.0):
    """Through-port field transmission of an all-pass ring: (r - a exp(-j phi)) / (1 - r a exp(-j phi)).

    Parameters
    ----------
    detuning_hz : array_like
        f_res - f in Hz, from the nearest resonance: phi = 2 pi m - 2 pi detuning T_rt, so the response repeats every
        free spectral range 1 / T_rt.
    round_trip_s : float
        T_rt in s.
    power_coupling : float
        kappa^2, so r = sqrt(1 - kappa^2).
    round_trip_loss_db : float, default 0
        a = 10^(-loss / 20).

    Returns
    -------
    numpy.ndarray or complex

    See Also
    --------
    ring_through_transmission : its single-resonance, coupled-mode form.

    Examples
    --------
    >>> t = ring_all_pass_transmission([0.0, 1.25e12], 4e-13, power_coupling=0.05, round_trip_loss_db=0.3)
    >>> np.round(np.abs(t), 6).tolist()                                              # on resonance, half an FSR off
    [0.147724, 0.999557]
    """
    r = np.sqrt(1.0 - float(power_coupling))
    a = 10.0 ** (-float(round_trip_loss_db) / 20.0)
    z = np.exp(2j * np.pi * np.asarray(detuning_hz, dtype=float) * float(round_trip_s))
    return (r - a * z) / (1.0 - r * a * z)


def ring_small_signal_response(f_hz, detuning_hz, rates: RingRates, *, power_w=1.0, loss_shift_ratio=0.0):
    """Small-signal response of the detected power to a move of the resonance: W per Hz of resonance shift.

    Parameters
    ----------
    f_hz : array_like
        Modulation frequencies in Hz.
    detuning_hz : float
        f_res - f_laser at the operating point, Hz.
    rates : RingRates
        The rates at the operating point.
    power_w : float, default 1
        Power of the CW input in W.
    loss_shift_ratio : float, default 0
        q: the loss rate 1/tau_l moves by q times the resonance's move in rad/s (module notes); 0 a loss held fixed.

    Returns
    -------
    numpy.ndarray
        Complex H(f): a resonance moved by delta(t) = Re{d exp(j 2 pi f t)} Hz, and its loss with it, moves the output power by
        Re{H(f) d exp(j 2 pi f t)} W. Real at f = 0, where it is d(P |t|^2)/d f_res with the loss moving.

    Examples
    --------
    >>> r = RingRates(6e10, 8e10)
    >>> h = ring_small_signal_response([0.0, 20e9], 25e9, r, power_w=1e-3)
    >>> round(float(h[0].real) * 1e15, 6), round(float(abs(h[1] / h[0])), 6)        # uW per GHz at DC; the peaking
    (19.334513, 1.2436)
    >>> hq = ring_small_signal_response([0.0, 20e9], 25e9, r, power_w=1e-3, loss_shift_ratio=0.074)
    >>> round(float(hq[0].real) * 1e15, 6), round(float(abs(hq[1] / hq[0])), 6)      # the loss's term at this side
    (18.089271, 1.281925)
    """
    w = 2.0 * np.pi * np.asarray(f_hz, dtype=float)
    e = float(rates.coupling_per_s)
    lam = 2j * np.pi * float(detuning_hz) - rates.total_per_s
    kappa = np.sqrt(2.0 * e)
    s = np.sqrt(float(power_w))
    a0 = -kappa * s / lam
    y0 = s - kappa * a0
    q = float(loss_shift_ratio)
    if not np.isfinite(q):
        raise ValueError("loss_shift_ratio must be finite")
    if q == 0.0:
        h = -1j * kappa * a0 * np.conj(y0) / (1j * w - lam) + 1j * kappa * np.conj(a0) * y0 / (1j * w - np.conj(lam))
    else:
        h = -kappa * ((1j - q) * a0 * np.conj(y0) / (1j * w - lam) + (-1j - q) * np.conj(a0) * y0 / (1j * w - np.conj(lam)))
    return 2.0 * np.pi * h


class MicroRingStream(NamedTuple):
    """State of a ring between reads (:func:`micro_ring_new`, :func:`micro_ring_read`)."""

    fs_hz: float
    coupling_per_s: float          # 1 / tau_e
    loss_per_s: float              # 1 / tau_l, unless a read gives its own
    amplitude: object              # a at the start of the next sample's hold, one per component; None before the first read


def micro_ring_new(fs_hz, rates: RingRates, *, amplitude=None) -> MicroRingStream:
    """A ring for :func:`micro_ring_read`.

    Parameters
    ----------
    fs_hz : float
        Sample rate in Hz.
    rates : RingRates
        The coupling rate is fixed; the loss rate is the default of each read.
    amplitude : complex or array_like, optional
        a at the first sample, in sqrt(J). None: the steady state for the first read's first sample (a laser that has
        been on, a drive that has been still).

    Returns
    -------
    MicroRingStream

    Examples
    --------
    >>> s = micro_ring_new(1e12, RingRates(1e11, 1e11))
    >>> s.amplitude is None, s.coupling_per_s
    (True, 100000000000.0)
    """
    fs = float(fs_hz)
    if not fs > 0:
        raise ValueError("fs_hz must be more than 0")
    if rates.coupling_per_s < 0 or rates.loss_per_s < 0 or not rates.total_per_s > 0:
        raise ValueError("a ring's rates are 0 or more, and not both 0")
    a = None if amplitude is None else np.asarray(amplitude, dtype=complex)
    return MicroRingStream(fs, float(rates.coupling_per_s), float(rates.loss_per_s), a)


def micro_ring_read(stream: MicroRingStream, field_in, detuning_hz, *, loss_per_s=None):
    """The ring's through-port field for the next samples of its input, and the ring after them.

    Parameters
    ----------
    stream : MicroRingStream
    field_in : array_like
        Input field in sqrt(W), last axis time; leading axes (polarization components) are separate rings' worth of
        light, each with its own amplitude.
    detuning_hz : float or array_like
        f_res - f_laser per sample, Hz (one value, or one per sample on the last axis).
    loss_per_s : float or array_like, optional
        1 / tau_l per sample, for a loss that moves with the drive; None: the stream's.

    Returns
    -------
    numpy.ndarray
        The through-port field, same shape as ``field_in``.
    MicroRingStream
        The ring after these samples; ``stream`` itself does not change.

    Notes
    -----
    Each sample's detuning, loss and input are held over the sample and the coupled-mode equation is stepped exactly across
    it; the output is read at the middle of the hold, y_k = s_k - kappa a(t_k + dt/2), from the same exact step:
    a sample is the field at an instant. Against a continuous ring driven by the band-limited input whose samples are
    held, the error is second order in the step: the ring's path at angular frequency w is off by the factor
    1 + v (2v - u) / 24 + O(dt^3), u = lambda dt, v = j w dt (its exact form in the module notes); on a ring 43.5 GHz wide
    with its resonance 21 GHz below the laser, sampled at 1.7 THz, 0.14 % at 30 GHz. A constant input settles to
    ``field_in * ring_through_transmission(detuning, rates)``; the stream carries the stored field at the start of the next
    sample's hold.

    Examples
    --------
    >>> r = RingRates(1e11, 2e11)
    >>> s = micro_ring_new(1e12, r)
    >>> y, s = micro_ring_read(s, np.full(5, 1.0 + 0j), 30e9)
    >>> bool(np.allclose(y, ring_through_transmission(30e9, r), rtol=1e-12, atol=0))     # started in steady state
    True
    """
    x = np.asarray(field_in, dtype=complex)
    n = x.shape[-1]
    if n == 0:
        return x.copy(), stream
    dt = 1.0 / stream.fs_hz
    w0 = 2.0 * np.pi * np.broadcast_to(np.asarray(detuning_hz, dtype=float), (n,))
    loss = np.broadcast_to(np.asarray(stream.loss_per_s if loss_per_s is None else loss_per_s, dtype=float), (n,))
    if np.any(loss < 0):
        raise ValueError("a loss rate cannot be negative")
    gamma = stream.coupling_per_s + loss
    lam = 1j * w0 - gamma
    kappa = np.sqrt(2.0 * stream.coupling_per_s)
    a = -kappa * x[..., 0] / lam[0] if stream.amplitude is None else np.broadcast_to(stream.amplitude, x.shape[:-1]).astype(complex)
    step = lam * dt
    gain = np.expm1(step) / lam                                       # (exp(lambda dt) - 1) / lambda, exact as lambda dt -> 0
    half = np.exp(0.5 * step)                                         # the same step over half a sample: the read at its middle
    half_gain = np.expm1(0.5 * step) / lam
    drive = kappa * x * gain
    m = max(1, int(_BLOCK_DECAY / max(float(np.max(gamma)) * dt, 1e-300)))
    amp = np.empty(x.shape, dtype=complex)
    for s0 in range(0, n, m):
        s1 = min(n, s0 + m)
        cum = np.cumsum(step[s0:s1])                                   # L[j+1] = sum of lambda dt up to j
        grown = np.exp(cum)
        after = grown * (a[..., None] + np.cumsum(drive[..., s0:s1] * np.exp(-cum), axis=-1))   # a[j+1]
        amp[..., s0] = a
        amp[..., s0 + 1:s1] = after[..., :-1]
        a = after[..., -1]
    middle = half * amp + kappa * x * half_gain                       # a(t_k + dt / 2), from a(t_k) by the same exact step
    return x - kappa * middle, stream._replace(amplitude=np.array(a, dtype=complex))


class RingThermal(NamedTuple):
    """A self-heated ring's one-pole thermal state between reads (:func:`micro_ring_read_thermal`)."""

    tau_s: float                   # the thermal time constant, s (inf: the state never moves)
    shift_hz_per_w: float          # how far a watt absorbed moves the resonance down (red), Hz/W, 0 or more
    mean_absorbed_w: float         # the absorbed power the heater's setting balances: no shift there
    shift_hz: float = 0.0          # the resonance's present fall from that balance, Hz (positive: red)


def micro_ring_read_thermal(stream: MicroRingStream, thermal: RingThermal, field_in, detuning_hz, *, loss_per_s=None):
    """Read a self-heated ring: :func:`micro_ring_read` with the resonance moved by its own absorbed power through a one-pole
    thermal lag (module notes, "Self-heating in time").

    The ring absorbs P(t) = 2 (1/tau_l) |a(t)|^2 of its own stored energy, and the shift from the heater's balance follows
    d(dtheta)/dt = (K (P - P_mean) - dtheta) / tau_th. Over sample n the ring's detuning is held at ``detuning_hz[n]`` less the
    shift at the sample's middle (predicted from the absorbed power at its start), and its step is :func:`micro_ring_read`'s, exact
    for a field and a detuning held over the sample, with the output read at the sample's middle from the same exact step over half
    a sample, as :func:`micro_ring_read` reads it; P[n] is the mean of P(t) over that exact step, in closed form, and
    the shift moves by dtheta[n+1] = alpha dtheta[n] + (1 - alpha) K (P[n] - P_mean), alpha = exp(-dt / tau_th), exact for P held at
    its mean.

    Where the heat moves slowly against a block of samples, the equations are solved a block at a time: the shift's
    path over the block guessed, the ring stepped across it by the exact held-sample step, the power it absorbs giving the path by
    the same update, and again until no sample's held shift moves between passes by more than 1e-13 of the ring's half-width; the
    block then meets the equations at every sample, to rounding. Each pass shrinks the path's error by about M dt / tau_th times the
    thermal loop's gain, M the block's samples, so a block spans 0.004 tau_th (and at most 300 of the ring's own decay times). A ring
    whose heat moves faster (a block under 512 samples: tau_th under about 0.13 us at 1.7 THz), or a block that has not settled in
    12 passes, is stepped sample by sample.

    Parameters
    ----------
    stream : MicroRingStream
    thermal : RingThermal
    field_in : array_like
        Complex input field per sample, in sqrt(W) (one row per polarization component).
    detuning_hz : float or array_like
        f_res - f_laser per sample, Hz, before the thermal shift (the heater holds it at the balance).
    loss_per_s : float or array_like, optional
        1/tau_l per sample, as :func:`micro_ring_read` takes it.

    Returns
    -------
    (numpy.ndarray, MicroRingStream, RingThermal, numpy.ndarray)
        The output field, the ring and its thermal state after the read, and the shift dtheta at each sample's start, Hz.

    Raises
    ------
    ValueError
        A thermal time constant not above 0, a shift coefficient or a balance power not finite and 0 or more, a negative loss.

    Examples
    --------
    A ring on the laser at 3 mW, balanced at no light (136 pm/mW near 1310 nm, 0.2 ns), heats and moves red until it settles
    where the statics put it, d + K P A(d) = 0:

    >>> r = RingRates(1.2e11, 6e10)
    >>> th = RingThermal(0.2e-9, 2.4e13, 0.0)
    >>> _, _, th, shift = micro_ring_read_thermal(micro_ring_new(2e12, r), th, np.full(8000, np.sqrt(3e-3) + 0j), 0.0)
    >>> round(th.shift_hz / 1e9, 3), round(-float(ring_self_heating_states(0.0, r, 3e-3, 2.4e13)[0][0]) / 1e9, 3)
    (30.255, 30.255)
    """
    return _micro_ring_read_thermal_blocks(stream, thermal, field_in, detuning_hz, loss_per_s=loss_per_s)


def _micro_ring_read_thermal_per_sample(stream: MicroRingStream, thermal: RingThermal, field_in, detuning_hz, *, loss_per_s=None):
    """:func:`micro_ring_read_thermal`'s equations stepped sample by sample: a ring whose heat moves fast against a block, and a
    block that does not settle. Takes and returns what :func:`micro_ring_read_thermal` takes and returns."""
    tau, k, p_ref = float(thermal.tau_s), float(thermal.shift_hz_per_w), float(thermal.mean_absorbed_w)
    if not tau > 0:
        raise ValueError(f"the thermal time constant must be above 0 (inf: held), got {thermal.tau_s!r}")
    if not (math.isfinite(k) and k >= 0 and math.isfinite(p_ref) and p_ref >= 0):
        raise ValueError("the thermal state's shift_hz_per_w and mean_absorbed_w must be finite and 0 or more")
    x = np.asarray(field_in, dtype=complex)
    n = x.shape[-1]
    if n == 0:
        return x.copy(), stream, thermal, np.empty(0)
    rows = x.reshape(-1, n)
    dt = 1.0 / stream.fs_hz
    w0 = 2.0 * np.pi * np.broadcast_to(np.asarray(detuning_hz, dtype=float), (n,))
    loss = np.broadcast_to(np.asarray(stream.loss_per_s if loss_per_s is None else loss_per_s, dtype=float), (n,))
    if np.any(loss < 0):
        raise ValueError("a loss rate cannot be negative")
    ge = float(stream.coupling_per_s)
    kappa = math.sqrt(2.0 * ge)
    alpha, beta = math.exp(-dt / tau), -math.expm1(-dt / tau)
    alpha_h, beta_h = math.exp(-0.5 * dt / tau), -math.expm1(-0.5 * dt / tau)
    dev = float(thermal.shift_hz)
    if stream.amplitude is None:
        lam0 = complex(-(ge + float(loss[0])), float(w0[0]) - 2.0 * np.pi * dev)
        amp = [-kappa * complex(v) / lam0 for v in rows[:, 0]]
    else:
        amp = [complex(v) for v in np.broadcast_to(stream.amplitude, x.shape[:-1]).reshape(-1)]
    out = np.empty(rows.shape, dtype=complex)
    shifts = np.empty(n)
    xs = rows.tolist()
    w0l, lossl = w0.tolist(), loss.tolist()
    two_pi = 2.0 * math.pi
    for i in range(n):
        shifts[i] = dev
        p0 = 0.0
        for a in amp:
            p0 += a.real * a.real + a.imag * a.imag
        held = alpha_h * dev + beta_h * (k * (2.0 * lossl[i] * p0 - p_ref))   # the shift at the sample's middle, held over it
        lam = complex(-(ge + lossl[i]), w0l[i] - two_pi * held)
        z = lam * dt
        e = cmath.exp(z)
        em1 = complex(math.expm1(z.real) * math.cos(z.imag) - 2.0 * math.sin(0.5 * z.imag) ** 2, math.exp(z.real) * math.sin(z.imag))
        gain = em1 / lam
        sig2 = 2.0 * z.real
        decay = math.expm1(sig2) / sig2 if sig2 != 0.0 else 1.0       # (e^(2 sigma dt) - 1) / (2 sigma dt)
        zh = 0.5 * z                                                    # the same step over half a sample: the read at its middle
        e_h = cmath.exp(zh)
        gain_h = complex(math.expm1(zh.real) * math.cos(zh.imag) - 2.0 * math.sin(0.5 * zh.imag) ** 2,
                         math.exp(zh.real) * math.sin(zh.imag)) / lam
        p = 0.0
        for c, a in enumerate(amp):
            xi = xs[c][i]
            out[c, i] = xi - kappa * (e_h * a + kappa * xi * gain_h)    # a(t_n + dt / 2), from a(t_n)
            rest = -kappa * xi / lam                                     # the held step's steady state; a - rest decays
            b = a - rest
            cross = rest.conjugate() * b * gain
            p += (rest.real * rest.real + rest.imag * rest.imag + 2.0 * cross.real / dt
                  + (b.real * b.real + b.imag * b.imag) * decay)
            amp[c] = e * a + kappa * xi * gain
        dev = alpha * dev + beta * (k * (2.0 * lossl[i] * p - p_ref))
    last = np.array(amp, dtype=complex).reshape(x.shape[:-1])
    return out.reshape(x.shape), stream._replace(amplitude=last), thermal._replace(shift_hz=dev), shifts


#: the share of the thermal time constant one block of :func:`micro_ring_read_thermal` spans: over a
#: block the shift moves by about this share of its distance to where the absorbed power drives it, so each pass of the block's
#: solve shrinks its error by about this share times the thermal loop's gain
_THERMAL_BLOCK_SHARE = 4e-3
#: the fewest samples a block spans; a ring whose heat moves faster than that is stepped sample by sample
_THERMAL_BLOCK_MIN = 512
#: the most passes a block's solve takes; a block that has not settled by then is stepped sample by sample
_THERMAL_PASSES = 12
#: a block's solve has settled when no sample's held shift moves between passes by more than this share of the ring's half-width
_THERMAL_TOL = 1e-13


def _thermal_block_pass(x, a0, dev0, w0, loss, held, dt, ge, kappa, alpha, beta, alpha_h, beta_h, k, p_ref):
    """One pass of a block's solve (:func:`_micro_ring_read_thermal_blocks`): the ring stepped across the block with its shift held
    at ``held`` per sample, then the shift the absorbed power gives, as :func:`micro_ring_read_thermal` takes them sample by sample.

    ``x`` is (rows, M), ``a0`` (rows,) the field at the block's start, ``dev0`` the shift there. Returns the output (rows, M), the
    field after the block, the shift after it, the shift at each sample's start and the held shift each sample's own start gives."""
    from scipy.signal import lfilter

    lam = -(ge + loss) + 1j * (w0 - 2.0 * math.pi * held)
    z = lam * dt
    # the half step's exp(z / 2) - 1 from three functions (cos b = 1 - 2 sin^2(b / 2), sin b = 2 sin(b / 2) cos(b / 2)), exact as
    # z -> 0; the whole step's from it, exp(z) - 1 = (exp(z / 2) - 1)(exp(z / 2) + 1)
    hr = np.expm1(0.5 * z.real)
    sh, ch = np.sin(0.25 * z.imag), np.cos(0.25 * z.imag)
    em1_h = (hr * (1.0 - 2.0 * sh * sh) - 2.0 * sh * sh) + 1j * ((hr + 1.0) * (2.0 * sh * ch))
    e_h = em1_h + 1.0
    gain_h = em1_h / lam
    gain = gain_h * (e_h + 1.0)
    sig2 = 2.0 * z.real
    decay = np.expm1(sig2) / np.where(sig2 != 0.0, sig2, 1.0)
    decay[sig2 == 0.0] = 1.0                                           # (e^(2 sigma dt) - 1) / (2 sigma dt)
    drive = kappa * x * gain
    grown = np.exp(np.cumsum(z))                                       # the exact step's recursion a[j+1] = e[j] a[j] + drive[j]
    after = grown * (a0[:, None] + np.cumsum(drive / grown, axis=-1))
    amp = np.empty(x.shape, dtype=complex)
    amp[:, 0] = a0
    amp[:, 1:] = after[:, :-1]
    p0 = np.sum(amp.real * amp.real + amp.imag * amp.imag, axis=0)    # the stored energy at each sample's start
    rest = -kappa * x / lam
    b = amp - rest
    cross = np.conj(rest) * b * gain
    p = np.sum(rest.real * rest.real + rest.imag * rest.imag + 2.0 * cross.real / dt + (b.real * b.real + b.imag * b.imag) * decay,
               axis=0)                                                 # its mean over each sample's exact step
    dev_next = lfilter([beta], [1.0, -alpha], k * (2.0 * loss * p - p_ref), zi=[alpha * dev0])[0]
    shifts = np.empty(x.shape[-1])
    shifts[0] = dev0
    shifts[1:] = dev_next[:-1]
    held_new = alpha_h * shifts + beta_h * (k * (2.0 * loss * p0 - p_ref))
    out = x - kappa * (e_h * amp + kappa * x * gain_h)                 # a(t_n + dt / 2), from a(t_n)
    return out, after[:, -1], float(dev_next[-1]), shifts, held_new


def _micro_ring_read_thermal_blocks(stream: MicroRingStream, thermal: RingThermal, field_in, detuning_hz, *, loss_per_s=None,
                                    block=None):
    """:func:`micro_ring_read_thermal`'s solve: the same equations, every sample's, solved a block at a time where the
    ring's heat moves slowly against a block.

    Over a block of M samples the shift's path is guessed (held at the block's start), the ring is stepped across the block with
    that path by the exact held-sample step :func:`micro_ring_read` takes, the power it absorbs gives the shift's path by the same
    one-pole update, and so on until no sample's held shift moves between passes by more than ``_THERMAL_TOL`` of the ring's
    half-width: the block then meets :func:`micro_ring_read_thermal`'s equations at every sample, to rounding. Each pass shrinks
    the path's error by about M dt / tau_th times the thermal loop's gain, so M is ``_THERMAL_BLOCK_SHARE`` of tau_th (and within
    ``_BLOCK_DECAY``); a ring whose heat moves faster (M below ``_THERMAL_BLOCK_MIN``), or a block that has not settled in
    ``_THERMAL_PASSES`` passes, is stepped sample by sample (:func:`_micro_ring_read_thermal_per_sample`). ``block`` overrides M.

    Takes and returns what :func:`micro_ring_read_thermal` takes and returns."""
    tau, k, p_ref = float(thermal.tau_s), float(thermal.shift_hz_per_w), float(thermal.mean_absorbed_w)
    if not tau > 0:
        raise ValueError(f"the thermal time constant must be above 0 (inf: held), got {thermal.tau_s!r}")
    if not (math.isfinite(k) and k >= 0 and math.isfinite(p_ref) and p_ref >= 0):
        raise ValueError("the thermal state's shift_hz_per_w and mean_absorbed_w must be finite and 0 or more")
    x = np.asarray(field_in, dtype=complex)
    n = x.shape[-1]
    if n == 0:
        return x.copy(), stream, thermal, np.empty(0)
    rows = x.reshape(-1, n)
    dt = 1.0 / stream.fs_hz
    det = np.broadcast_to(np.asarray(detuning_hz, dtype=float), (n,))
    loss = np.broadcast_to(np.asarray(stream.loss_per_s if loss_per_s is None else loss_per_s, dtype=float), (n,))
    if np.any(loss < 0):
        raise ValueError("a loss rate cannot be negative")
    ge = float(stream.coupling_per_s)
    gamma = ge + float(np.max(loss))
    m = int(block) if block is not None else min(int(_BLOCK_DECAY / max(gamma * dt, 1e-300)),
                                                 int(min(_THERMAL_BLOCK_SHARE * tau / dt, float(n))))
    if m < (1 if block is not None else _THERMAL_BLOCK_MIN):
        return _micro_ring_read_thermal_per_sample(stream, thermal, x, det, loss_per_s=loss)
    kappa = math.sqrt(2.0 * ge)
    alpha, beta = math.exp(-dt / tau), -math.expm1(-dt / tau)
    alpha_h, beta_h = math.exp(-0.5 * dt / tau), -math.expm1(-0.5 * dt / tau)
    w0 = 2.0 * math.pi * det
    dev = float(thermal.shift_hz)
    if stream.amplitude is None:
        lam0 = complex(-(ge + float(loss[0])), float(w0[0]) - 2.0 * math.pi * dev)
        a = np.array([-kappa * complex(v) / lam0 for v in rows[:, 0]], dtype=complex)
    else:
        a = np.array(np.broadcast_to(stream.amplitude, x.shape[:-1]).reshape(-1), dtype=complex)
    half_width = gamma / (2.0 * math.pi)
    out = np.empty(rows.shape, dtype=complex)
    shifts = np.empty(n)
    for s0 in range(0, n, m):
        s1 = min(n, s0 + m)
        xb, wb, lb = rows[:, s0:s1], w0[s0:s1], loss[s0:s1]
        p_start = float(np.sum(a.real * a.real + a.imag * a.imag))
        held = np.full(s1 - s0, alpha_h * dev + beta_h * (k * (2.0 * float(lb[0]) * p_start - p_ref)))
        for _ in range(_THERMAL_PASSES):
            yb, a_end, dev_end, sb, held_new = _thermal_block_pass(xb, a, dev, wb, lb, held, dt, ge, kappa, alpha, beta, alpha_h,
                                                                   beta_h, k, p_ref)
            tol = max(_THERMAL_TOL * half_width, 16.0 * np.finfo(float).eps * float(np.max(np.abs(held_new))))
            settled = float(np.max(np.abs(held_new - held))) <= tol
            held = held_new
            if settled:
                break
        else:                                                          # not settled: this block sample by sample
            yb, st, th, sb = _micro_ring_read_thermal_per_sample(stream._replace(amplitude=a), thermal._replace(shift_hz=dev), xb, det[s0:s1],
                                                     loss_per_s=lb)
            a_end, dev_end = np.asarray(st.amplitude, dtype=complex).reshape(-1), float(th.shift_hz)
        out[:, s0:s1] = yb
        shifts[s0:s1] = sb
        a, dev = np.asarray(a_end, dtype=complex), dev_end
    last = a.reshape(x.shape[:-1])
    return out.reshape(x.shape), stream._replace(amplitude=np.array(last, dtype=complex)), thermal._replace(shift_hz=dev), shifts


# ------------------------------------------------------------------ self-heating

def _levels(rates: RingRates, level_offsets_hz, loss_shift_ratio):
    """The levels' resonance offsets (Hz) and loss rates: the loss moves with the resonance by q (module notes)."""
    off = np.asarray(level_offsets_hz, dtype=float).ravel()
    q = float(loss_shift_ratio)
    if off.size == 0 or not np.all(np.isfinite(off)) or not np.isfinite(q):
        raise ValueError("level_offsets_hz takes one finite offset or more, and loss_shift_ratio a finite ratio")
    loss = float(rates.loss_per_s) + q * 2.0 * np.pi * off
    if np.any(loss < 0):
        raise ValueError(f"a level's loss rate falls below 0 ({float(np.min(loss)):.4g} 1/s): loss_shift_ratio {q:g} is too large "
                         "for these offsets")
    return off, loss


def ring_absorbed_fraction(detuning_hz, rates: RingRates, *, level_offsets_hz=(0.0,), loss_shift_ratio=0.0):
    """The fraction of the bus's power an all-pass ring absorbs, averaged over the drive's equiprobable levels.

    A level i moves f_res - f_laser by delta_i from ``detuning_hz`` and, with a loss that moves with the resonance, its loss rate to
    1/tau_l + q 2 pi delta_i (module notes); there the ring absorbs 1 - |t|^2 = 4 (1/tau_e)(1/tau_l,i) / ((1/tau_i)^2 + w_i^2),
    w_i = 2 pi (d + delta_i), 1/tau_i = 1/tau_e + 1/tau_l,i: what is not passed on the bus is lost in the ring.

    Parameters
    ----------
    detuning_hz : array_like
        d, f_res - f_laser at the bias, Hz.
    rates : RingRates
        The rates at the bias.
    level_offsets_hz : sequence of float, default (0.0,)
        delta_i, each level's move of f_res - f_laser from the bias, Hz; (0.0,) a ring held still (a CW laser and no drive).
    loss_shift_ratio : float, default 0
        q (module notes).

    Returns
    -------
    numpy.ndarray or float
        The mean absorbed fraction, of ``detuning_hz``'s shape.

    Raises
    ------
    ValueError
        No offset, one not finite, or a level whose loss rate the ratio takes below 0.

    Examples
    --------
    >>> r = RingRates(5e10, 4e10)
    >>> round(float(ring_absorbed_fraction(0.0, r)), 6), round(1 - abs(complex(ring_through_transmission(0.0, r))) ** 2, 6)
    (0.987654, 0.987654)
    >>> round(float(ring_absorbed_fraction(-5e9, r, level_offsets_hz=(-3e9, 3e9))), 6)       # two levels about the bias
    0.860797
    """
    off, loss = _levels(rates, level_offsets_hz, loss_shift_ratio)
    e = float(rates.coupling_per_s)
    w = 2.0 * np.pi * (np.asarray(detuning_hz, dtype=float)[..., None] + off)
    return np.mean(4.0 * e * loss / ((e + loss) ** 2 + w * w), axis=-1)


def _absorbed_slope(detuning_hz, rates: RingRates, off, loss):
    """dA/dd of :func:`ring_absorbed_fraction`, per Hz."""
    e = float(rates.coupling_per_s)
    w = 2.0 * np.pi * (np.asarray(detuning_hz, dtype=float)[..., None] + off)
    den = (e + loss) ** 2 + w * w
    return np.mean(-4.0 * e * loss * 2.0 * w * 2.0 * np.pi / den ** 2, axis=-1)


def _check_heating(rates: RingRates, power_w, shift_hz_per_w):
    p, k = float(power_w), float(shift_hz_per_w)
    if not (0 <= p < np.inf and 0 <= k < np.inf):
        raise ValueError("power_w and shift_hz_per_w are finite and 0 or more (silicon's thermo-optic shift is red)")
    if not rates.total_per_s > 0:
        raise ValueError("a ring with no coupling and no loss has no finite width")
    return p, k


def ring_self_heating_states(cold_detuning_hz, rates: RingRates, power_w, shift_hz_per_w, *, level_offsets_hz=(0.0,),
                             loss_shift_ratio=0.0):
    """Every steady state of a self-heated ring at one heater setting: the hot detunings d with d_c = d + K P A(d) (module notes).

    Parameters
    ----------
    cold_detuning_hz : float
        d_c, f_res - f_laser the ring would have at this heater power with the light off, Hz.
    rates : RingRates
        The ring's rates at the bias.
    power_w : float
        P, the bus's power at the ring, W.
    shift_hz_per_w : float
        K, the resonance's red shift per W absorbed, Hz/W (0 or more): k_th in m/W times c / lambda^2.
    level_offsets_hz, loss_shift_ratio
        As :func:`ring_absorbed_fraction`.

    Returns
    -------
    (numpy.ndarray, numpy.ndarray, numpy.ndarray)
        The hot detunings f_res - f_laser (Hz) in ascending order, each one's stability (d d_c / d d > 0), and each one's
        absorbed power (W). One state where the ring is not bistable at this setting, three inside its fold.

    Raises
    ------
    ValueError
        A power or shift not finite and 0 or more, and what :func:`ring_absorbed_fraction` refuses.

    Examples
    --------
    >>> r = RingRates(5e10, 4e10)
    >>> w = r.total_per_s / (2 * np.pi)                                              # the half-width, Hz
    >>> k = 3.0 * w / 1e-3                                                           # 3 half-widths per mW absorbed
    >>> d, stable, _ = ring_self_heating_states(2.7 * w, r, 1e-3, k)                 # the cold resonance 2.7 half-widths blue
    >>> np.round(d / w, 4).tolist(), stable.tolist()                                 # the hot branch, the middle, the cold
    ([-0.175, 0.6869, 2.188], [True, False, True])
    >>> np.round(ring_self_heating_states(2.0 * w, r, 1e-3, k)[0] / w, 4).tolist()      # 2 half-widths: outside the fold
    [-0.4549]
    """
    from scipy.optimize import brentq

    p, k = _check_heating(rates, power_w, shift_hz_per_w)
    off, loss = _levels(rates, level_offsets_hz, loss_shift_ratio)
    dc = float(cold_detuning_hz)
    if not np.isfinite(dc):
        raise ValueError("cold_detuning_hz must be finite")
    kp = k * p

    def absorbed(d):
        e = float(rates.coupling_per_s)
        w = 2.0 * np.pi * (np.asarray(d, dtype=float)[..., None] + off)
        return np.mean(4.0 * e * loss / ((e + loss) ** 2 + w * w), axis=-1)

    if kp == 0.0:
        roots = np.array([dc])
    else:
        half = rates.total_per_s / (2.0 * np.pi)
        n = max(4001, int(np.ceil(kp / (half / 400.0))) + 1)
        grid = np.linspace(dc - kp, dc, n)                            # A lies in [0, 1], so every state lies here
        g = grid + kp * absorbed(grid) - dc
        found = list(grid[g == 0.0])
        for i in np.flatnonzero(g[:-1] * g[1:] < 0):
            found.append(brentq(lambda d: d + kp * float(absorbed(d)) - dc, grid[i], grid[i + 1], xtol=1e-9 * half, rtol=1e-15))
        roots = np.unique(np.asarray(found, dtype=float))
    slope = 1.0 + kp * _absorbed_slope(roots, rates, off, loss)
    return roots, slope > 0, p * absorbed(roots)


class SelfHeating(NamedTuple):
    """A self-heated ring held at an operating point (:func:`ring_self_heating`). Detunings are f_res - f_laser, in Hz."""

    hot_detuning_hz: float                   # the operating point asked for, the light on
    cold_detuning_hz: float                  # d_c: where the heater leaves the resonance with the light off
    absorbed_w: float                        # P A at the operating point
    shift_hz: float                          # K P A: the light's red shift there
    heater_offset_w: float                   # the heater power the light's heating replaces there (nan with no efficiency)
    loop_gain: float                         # K P dA/dd there: d d_c / d d - 1, the light's thermal feedback
    states_hz: tuple                         # every hot detuning at d_c, ascending (the operating point among them)
    stable: tuple                            # each one's stability, d d_c / d d > 0
    peak_shift_half_widths: float            # K P A_max / W, W the ring's half-width
    onset_power_w: float                     # the power at which d_c(d) first folds
    onset_peak_shift_half_widths: float      # K P_onset A_max / W (8 / (3 sqrt 3) for a Lorentzian absorption)
    onset_hot_detuning_hz: float             # the fold's hot point at onset (W / sqrt 3 for a Lorentzian)
    onset_cold_detuning_hz: float            # its cold point (sqrt 3 W for a Lorentzian)
    bistable: bool                           # P above the onset: d_c(d) folds somewhere


def ring_self_heating(hot_detuning_hz, rates: RingRates, power_w, shift_hz_per_w, *, level_offsets_hz=(0.0,), loss_shift_ratio=0.0,
                      heater_hz_per_w=None) -> SelfHeating:
    """A self-heated ring held at a hot detuning: the heater's setting that holds it, every state at that setting, and the onset of
    bistability (module notes).

    The wavelength lock holds the ring at an operating point with the light on; with its thermal time constant far longer than the
    data, the light's heating is a static red shift K P A(d), A averaged over the drive's levels (:func:`ring_absorbed_fraction`).
    The heater then sits where the ring with the light off would be at d_c = d + K P A(d), and the heater power the light replaces
    is K P A / (the heater's shift per W). At that setting the ring has one state or three (:func:`ring_self_heating_states`); the
    operating point is stable where d d_c / d d > 0, which holds wherever the laser lies on the blue side of the hot resonance
    (d < 0, A rising with d). The fold first appears at the power where 1 + K P min(dA/dd) = 0; for a Lorentzian absorption that
    is a peak shift K P A_max / W of 8 / (3 sqrt 3) half-widths.

    Parameters
    ----------
    hot_detuning_hz : float
        d, the operating point the lock holds: f_res - f_laser with the light on, Hz (below 0: the resonance red of the laser).
    rates : RingRates
        The ring's rates at the bias.
    power_w : float
        P, the bus's power at the ring, W.
    shift_hz_per_w : float
        K, the resonance's red shift per W absorbed, Hz/W.
    level_offsets_hz, loss_shift_ratio
        As :func:`ring_absorbed_fraction`.
    heater_hz_per_w : float, optional
        The heater's red shift per W of heater power, Hz/W; None: no heater offset (nan).

    Returns
    -------
    SelfHeating

    Raises
    ------
    ValueError
        What :func:`ring_self_heating_states` refuses, or a heater efficiency not above 0.

    Examples
    --------
    >>> r = RingRates(5e10, 4e10)
    >>> w = r.total_per_s / (2 * np.pi)
    >>> sh = ring_self_heating(-0.6 * w, r, 1e-3, 2.0 * w / 1e-3)                     # 2 half-widths per mW absorbed
    >>> round(sh.cold_detuning_hz / w, 4), round(sh.loop_gain, 4), sh.stable, sh.bistable
    (0.8524, 1.2816, (True,), True)
    >>> round(sh.onset_peak_shift_half_widths, 9), round(float(8 / (3 * np.sqrt(3))), 9)      # the Lorentzian's onset
    (1.539600718, 1.539600718)
    """
    from scipy.optimize import minimize_scalar

    p, k = _check_heating(rates, power_w, shift_hz_per_w)
    off, loss = _levels(rates, level_offsets_hz, loss_shift_ratio)
    d = float(hot_detuning_hz)
    if not np.isfinite(d):
        raise ValueError("hot_detuning_hz must be finite")
    if heater_hz_per_w is not None and not 0 < float(heater_hz_per_w) < np.inf:
        raise ValueError("heater_hz_per_w must be finite and above 0")
    a_op = float(ring_absorbed_fraction(d, rates, level_offsets_hz=off, loss_shift_ratio=loss_shift_ratio))
    shift = k * p * a_op
    dc = d + shift
    states, stable, _ = ring_self_heating_states(dc, rates, p, k, level_offsets_hz=off, loss_shift_ratio=loss_shift_ratio)
    gain = k * p * float(_absorbed_slope(d, rates, off, loss))
    half = rates.total_per_s / (2.0 * np.pi)
    lo, hi = -float(np.max(off)) - 20.0 * half, -float(np.min(off)) + 20.0 * half     # level i peaks at -off_i
    grid = np.linspace(lo, hi, 8001)
    step = grid[1] - grid[0]

    def refined(fun, values):
        i = int(np.argmin(values))
        r = minimize_scalar(fun, bounds=(grid[max(i - 1, 0)], grid[min(i + 1, grid.size - 1)]), method="bounded",
                            options={"xatol": 1e-10 * step})
        return float(r.x), float(r.fun)

    absorbed = lambda x: float(ring_absorbed_fraction(x, rates, level_offsets_hz=off, loss_shift_ratio=loss_shift_ratio))
    _, a_max = refined(lambda x: -absorbed(x), -ring_absorbed_fraction(grid, rates, level_offsets_hz=off,
                                                                       loss_shift_ratio=loss_shift_ratio))
    a_max = -a_max
    d_fold, slope_min = refined(lambda x: float(_absorbed_slope(x, rates, off, loss)), _absorbed_slope(grid, rates, off, loss))
    if not slope_min < 0 or k == 0.0:
        p_on = np.inf
        on_hot = on_cold = np.nan
    else:
        p_on = -1.0 / (k * slope_min)
        on_hot, on_cold = d_fold, d_fold + k * p_on * absorbed(d_fold)
    return SelfHeating(
        hot_detuning_hz=d, cold_detuning_hz=dc, absorbed_w=p * a_op, shift_hz=shift,
        heater_offset_w=np.nan if heater_hz_per_w is None else shift / float(heater_hz_per_w), loop_gain=gain,
        states_hz=tuple(float(x) for x in states), stable=tuple(bool(s) for s in stable),
        peak_shift_half_widths=k * p * a_max / half, onset_power_w=float(p_on),
        onset_peak_shift_half_widths=float(k * p_on * a_max / half) if np.isfinite(p_on) else np.inf,
        onset_hot_detuning_hz=float(on_hot), onset_cold_detuning_hz=float(on_cold), bistable=bool(p > p_on))


# ------------------------------------------------------------------ the add-drop ring

class AddDropRates(NamedTuple):
    """The decay rates of an add-drop ring's amplitude, 1/s: to the input bus, to the drop bus, and through its loss."""

    input_per_s: float         # 1 / tau_e
    drop_per_s: float          # 1 / tau_d
    loss_per_s: float          # 1 / tau_l

    @property
    def total_per_s(self) -> float:
        """1 / tau = 1 / tau_e + 1 / tau_d + 1 / tau_l."""
        return self.input_per_s + self.drop_per_s + self.loss_per_s


def add_drop_rates(linewidth_hz, resonance_hz, *, q_intrinsic=np.inf, drop_share=0.5) -> AddDropRates:
    """An add-drop ring's rates from its linewidth and intrinsic Q: 1/tau = pi FWHM, 1/tau_l = pi f_res / Q_i, and the coupling
    left, 1/tau - 1/tau_l, shared between the drop bus (``drop_share``) and the input bus.

    Parameters
    ----------
    linewidth_hz : float
        FWHM, the resonance's full width at half maximum, Hz (f_res / Q_L).
    resonance_hz : float
        f_res, Hz.
    q_intrinsic : float, default inf
        Q_i, the ring's own loss; inf a lossless ring.
    drop_share : float, default 0.5
        The drop bus's share of the coupling, in [0, 1): 0.5 a symmetric ring, whose drop peaks at (1 - Q_L / Q_i)^2; 0 an
        all-pass ring.

    Returns
    -------
    AddDropRates

    Raises
    ------
    ValueError
        A linewidth, frequency or Q not above 0, a share outside [0, 1), or a linewidth narrower than the loss alone gives.

    Examples
    --------
    >>> r = add_drop_rates(57.2e9, 228.8e12, q_intrinsic=40000.0)
    >>> round(r.input_per_s / r.total_per_s, 4), round(4 * r.input_per_s * r.drop_per_s / r.total_per_s ** 2, 4)
    (0.45, 0.81)
    """
    fw, f0, qi, share = float(linewidth_hz), float(resonance_hz), float(q_intrinsic), float(drop_share)
    if not (0 < fw < np.inf and 0 < f0 < np.inf and qi > 0):
        raise ValueError("linewidth_hz and resonance_hz must be finite and above 0, and q_intrinsic above 0")
    if not 0.0 <= share < 1.0:
        raise ValueError("drop_share is the drop bus's share of the coupling, in [0, 1)")
    total = np.pi * fw
    loss = 0.0 if np.isinf(qi) else np.pi * f0 / qi
    coupling = total - loss
    if not coupling > 0:
        raise ValueError(f"a linewidth of {fw:.4g} Hz is no wider than the loss alone gives (f_res / Q_i = {f0 / qi:.4g} Hz)")
    return AddDropRates(float((1.0 - share) * coupling), float(share * coupling), float(loss))


def ring_add_drop_transmission(detuning_hz, rates: AddDropRates, *, fsr_hz=None):
    """Steady-state field transmissions of an add-drop ring, to its through port and its drop port (module notes).

    Parameters
    ----------
    detuning_hz : array_like
        f_res - f in Hz.
    rates : AddDropRates
    fsr_hz : float, optional
        The free spectral range, Hz: the ring of that round trip, every resonance order. None: the one resonance.

    Returns
    -------
    (numpy.ndarray, numpy.ndarray)
        t = (1/tau_l + 1/tau_d - 1/tau_e - j w0) / (1/tau - j w0) and d = -2 sqrt(1/(tau_e tau_d)) / (1/tau - j w0),
        w0 = 2 pi detuning; with ``fsr_hz``, the ring of round trip 1 / fsr_hz (module notes).

    Raises
    ------
    ValueError
        ``fsr_hz`` not finite and above 0, or not above the linewidth.

    Examples
    --------
    >>> r = add_drop_rates(57.2e9, 228.8e12, q_intrinsic=40000.0)
    >>> t, d = ring_add_drop_transmission([0.0, 400e9], r)
    >>> np.round(np.abs(d) ** 2, 6).tolist(), round(float(10 * np.log10(abs(d[0] / d[1]) ** 2)), 4)   # the peak; isolation
    ([0.81, 0.00412], 22.936)
    >>> _, d = ring_add_drop_transmission([0.0, 1200e9], r, fsr_hz=1.99e12)                      # every order, FSR 1.99 THz
    >>> round(float(10 * np.log10(abs(d[0] / d[1]) ** 2)), 2)
    26.45
    """
    e, dr, l = float(rates.input_per_s), float(rates.drop_per_s), float(rates.loss_per_s)
    if fsr_hz is not None:
        fsr = float(fsr_hz)
        if not (np.isfinite(fsr) and fsr > (e + dr + l) / np.pi):
            raise ValueError(f"fsr_hz must be finite and above the linewidth ({(e + dr + l) / np.pi:.6g} Hz), got {fsr_hz!r}")
        t_rt = 1.0 / fsr
        r_e, r_d, a = np.exp(-e * t_rt), np.exp(-dr * t_rt), np.exp(-l * t_rt)
        phi = -2.0 * np.pi * np.asarray(detuning_hz, dtype=float) * t_rt
        z = np.exp(-1j * phi)
        den = 1.0 - r_e * r_d * a * z
        return (r_e - r_d * a * z) / den, -np.sqrt((1.0 - r_e**2) * (1.0 - r_d**2) * a) * np.exp(-0.5j * phi) / den
    w0 = 2.0 * np.pi * np.asarray(detuning_hz, dtype=float)
    den = e + dr + l - 1j * w0
    return (l + dr - e - 1j * w0) / den, -2.0 * np.sqrt(e * dr) / den
