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

and the output at the sample instant is s_k - kappa a[k]. Since |exp(lambda dt)| < 1 the recursion is stable for any
step. It is evaluated with cumulative sums and products in blocks short enough that exp(sum of decays) stays far
inside the floating-point range, so a long record costs a few array operations. The amplitude carries from one read to
the next, so the pieces of a record join into one read's output up to rounding.

**Small-signal response** (:func:`ring_small_signal_response`). A small move delta of the resonance (rad/s) around a
steady state a_0, s_out0 moves the detected power by delta_P(W) = H(W) delta(W) with

    H(W) = -j kappa a_0 conj(s_out0) / (j W - lambda) + j kappa conj(a_0) s_out0 / (j W - conj(lambda)),

two poles at -1/tau +- j w0: the photon lifetime sets the width and the detuning sets a peak near |w0| (W. D. Sacher and
J. K. S. Poon, "Dynamics of microring resonator modulators", Opt. Express 16(20), 2008). A junction's electrical response
multiplies it.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.core.signal.optical.field import SPEED_OF_LIGHT_M_S

__all__ = ["RingRates", "RingFigures", "ring_round_trip_s", "ring_rates", "ring_rates_from_q", "ring_figures",
           "ring_through_transmission", "ring_all_pass_transmission", "ring_small_signal_response", "MicroRingStream",
           "micro_ring_new", "micro_ring_read"]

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


def ring_rates_from_q(q_loaded, extinction_ratio_db, resonance_hz, *, coupling="under") -> RingRates:
    """A ring's decay rates from its loaded Q and its extinction at resonance.

    1 / tau = pi f_res / Q, and the depth on resonance |t| = 10^(-ER / 20) = |1/tau_l - 1/tau_e| tau splits it: the loss
    takes (1 + |t|) / (2 tau) when the ring is under-coupled, the coupling when it is over-coupled.

    Parameters
    ----------
    q_loaded : float
        Loaded quality factor, more than 0.
    extinction_ratio_db : float
        Off-resonance over on-resonance power, more than 0 dB; ``inf`` is critical coupling.
    resonance_hz : float
        f_res, optical frequency of the resonance.
    coupling : {"under", "over"}, default "under"
        Which of the two rings with this depth: less coupling than loss, or more. Ignored at critical coupling.

    Returns
    -------
    RingRates

    Examples
    --------
    >>> r = ring_rates_from_q(7000.0, 10.0, 229e12)
    >>> f = ring_figures(r, 229e12)
    >>> round(f.q_loaded, 6), round(f.extinction_ratio_db, 9), f.coupling, round(f.linewidth_hz / 1e9, 3)
    (7000.0, 10.0, 'under', 32.714)
    """
    q, er, f0 = float(q_loaded), float(extinction_ratio_db), float(resonance_hz)
    if not q > 0 or not er > 0 or not f0 > 0:
        raise ValueError("q_loaded, extinction_ratio_db and resonance_hz must be more than 0")
    if coupling not in ("under", "over"):
        raise ValueError('coupling is "under" or "over"')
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


def ring_through_transmission(detuning_hz, rates: RingRates):
    """Steady-state through-port field transmission of the coupled-mode ring, at a resonance-minus-laser detuning.

    Parameters
    ----------
    detuning_hz : array_like
        f_res - f_laser in Hz: positive when the resonance is above the laser (on the blue side).
    rates : RingRates

    Returns
    -------
    numpy.ndarray or complex
        t = (1/tau_l - 1/tau_e - j w0) / (1/tau_l + 1/tau_e - j w0), w0 = 2 pi detuning.

    Examples
    --------
    >>> r = RingRates(1e11, 1e11)                                                    # critical coupling
    >>> abs(complex(ring_through_transmission(0.0, r))), round(abs(complex(ring_through_transmission(1e12, r))), 6)
    (0.0, 0.999494)
    """
    w0 = 2.0 * np.pi * np.asarray(detuning_hz, dtype=float)
    e, l = float(rates.coupling_per_s), float(rates.loss_per_s)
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


def ring_small_signal_response(f_hz, detuning_hz, rates: RingRates, *, power_w=1.0):
    """Small-signal response of the detected power to a move of the resonance: W per Hz of resonance shift.

    Parameters
    ----------
    f_hz : array_like
        Modulation frequencies in Hz.
    detuning_hz : float
        f_res - f_laser at the operating point, Hz.
    rates : RingRates
    power_w : float, default 1
        Power of the CW input in W.

    Returns
    -------
    numpy.ndarray
        Complex H(f): a resonance moved by delta(t) = Re{d exp(j 2 pi f t)} Hz moves the output power by
        Re{H(f) d exp(j 2 pi f t)} W. Real at f = 0, where it is d(P |t|^2)/d f_res.

    Examples
    --------
    >>> r = RingRates(6e10, 8e10)
    >>> h = ring_small_signal_response([0.0, 20e9], 25e9, r, power_w=1e-3)
    >>> round(float(h[0].real) * 1e15, 6), round(float(abs(h[1] / h[0])), 6)        # uW per GHz at DC; the peaking
    (19.334513, 1.2436)
    """
    w = 2.0 * np.pi * np.asarray(f_hz, dtype=float)
    e = float(rates.coupling_per_s)
    lam = 2j * np.pi * float(detuning_hz) - rates.total_per_s
    kappa = np.sqrt(2.0 * e)
    s = np.sqrt(float(power_w))
    a0 = -kappa * s / lam
    y0 = s - kappa * a0
    h = -1j * kappa * a0 * np.conj(y0) / (1j * w - lam) + 1j * kappa * np.conj(a0) * y0 / (1j * w - np.conj(lam))
    return 2.0 * np.pi * h


class MicroRingStream(NamedTuple):
    """State of a ring between reads (:func:`micro_ring_new`, :func:`micro_ring_read`)."""

    fs_hz: float
    coupling_per_s: float          # 1 / tau_e
    loss_per_s: float              # 1 / tau_l, unless a read gives its own
    amplitude: object              # a at the next sample instant, one per component; None before the first read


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
    Exact when the detuning, the loss and the input are constant over each sample (see the module notes); a constant
    input settles to ``field_in * ring_through_transmission(detuning, rates)``.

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
    return x - kappa * amp, stream._replace(amplitude=np.array(a, dtype=complex))
