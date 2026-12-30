"""Photodetection: the square law with responsivity and dark current.

A PIN photodiode turns the optical power |E|^2 into the current i = R |E|^2 + I_d, R the responsivity in
A/W and I_d the dark current (:func:`photocurrent_a`). The responsivity of a diode of quantum efficiency
eta is R = eta q lambda / (h c) (:func:`quantum_responsivity_a_per_w`). Both carry shot noise, the
granularity of the charge: a white current noise of one-sided density 2 q i, i the total current through
the junction, photocurrent and dark current together (:func:`~linkelf.core.noise.optical.shot.shot_noise_density_a2_per_hz`; Agrawal,
*Fiber-Optic Communication Systems*, 4th ed., chapter 4, "Receiver noise").

Shot noise follows the signal, so a modulated current has a different noise on each level. In the time
domain it is realized sample by sample from the instantaneous noiseless current (:func:`~linkelf.core.noise.optical.shot.shot_noise_a`):
a Gaussian of variance 2 q i (fs / 2) = q i fs, the density integrated over the band of the samples. The
Gaussian form holds when a sample holds many electrons, i / (q fs) >> 1 (about 1.6e4 electrons at 1 mA and
400 GS/s).

The photodiode's bandwidth (RC and transit-time poles) is an ordinary filter on the current
(:mod:`linkelf.core.operators.filters`); the TIA's noise is declared on the TIA.

**The equivalent circuit**. A PIN diode is a current source with its intrinsic response, the
carriers' transit across the intrinsic layer, and an output circuit: the junction capacitance C_PD and the shunt resistance R_sh
across the source, and the contact and spreading resistance R_PD in series (S. Palermo, "Photodetectors", lecture 3 of ECEN 689,
Optical Interconnects Circuits and Systems, Texas A&M University (2022), slides 11 and 12, after E. Säckinger, *Broadband Circuits
for Optical Fiber Communication*, chapter 3). Bond wires and a package follow as network pieces. The two time constants set the
bare diode's bandwidth; the lecture adds them, f = 1 / (2 pi (tau_tr + R C)), as an estimate. Here the transit term and the RC are
each the circuit's own response, cascaded, so a bandwidth stated for the whole diode into a load is met exactly
(:func:`transit_for_total_bandwidth`), never by adding the time constants: on the 100G pluggable's 50 GHz with 40 fF into 50 ohm
the rule would put the transit pole at 133 GHz, against the exact 75.55.

- :func:`transit_response`, the intrinsic response: the exact form for uniform generation across the layer, both carriers at one
  saturated velocity, whose current falls linearly as they leave (an impulse response that is a triangle of length tau, so H(u) =
  2 (u - 1 + exp(-u)) / u^2, u = j w tau, its -3 dB point at f tau = :data:`UNIFORM_TRANSIT_F3DB_TAU`); or its one-pole
  approximation, 1 / (1 + j f / f_t), which matches it to first order (the same mean delay, tau / 3, at f_t = 3 / (2 pi tau)) and is
  rational, so it runs as a filter in every engine. The pole is the default: a stated total is fitted with one, and above the band
  the two part only where the pulse has little energy (the uniform form has no nulls: its magnitude falls monotonically, as
  1 / (pi f tau) where f tau is a whole number and just below it between, two thirds of the pole's f_t / f).
- :func:`photodiode_output_impedance`, R_PD + (R_sh parallel C_PD), and :func:`rc_response`, the current into a resistive load.

Not modelled: the junction capacitance's dependence on bias (on the pluggables the TIA's input swing moves C_PD by 0.7 to 1.6 %, at
most 0.014 dB at the Nyquist frequency); the space charge's compression of the responsivity and its loss of
bandwidth at high photocurrent (lecture 3, slide 16: no usable law given); avalanche photodiodes (their gain M, excess noise F and
gain-bandwidth product, slides 18 to 25) and optical preamplifiers (their ASE beat noise, slide 26).
"""

from __future__ import annotations

import numpy as np

from linkelf.core import constants
from linkelf.core.signal.optical.field import ELEMENTARY_CHARGE_C, SPEED_OF_LIGHT_M_S, field_power_w

__all__ = ["quantum_responsivity_a_per_w", "photocurrent_a", "PLANCK_J_S", "TRANSIT_FORMS", "UNIFORM_TRANSIT_F3DB_TAU",
           "transit_response", "transit_bandwidth_hz", "photodiode_output_impedance", "rc_response", "transit_for_total_bandwidth"]


def quantum_responsivity_a_per_w(quantum_efficiency, wavelength_m):
    """Responsivity of a photodiode from its quantum efficiency: R = eta q lambda / (h c).

    Parameters
    ----------
    quantum_efficiency : array_like
        eta, electrons per photon, in [0, 1].
    wavelength_m : array_like
        Wavelength in m.

    Returns
    -------
    numpy.ndarray or float
        R in A/W.

    Examples
    --------
    >>> round(float(quantum_responsivity_a_per_w(1.0, 1310e-9)), 4)
    1.0566
    """
    eta = np.asarray(quantum_efficiency, dtype=float)
    if np.any((eta < 0) | (eta > 1)):
        raise ValueError("quantum_efficiency lies in [0, 1]")
    return eta * ELEMENTARY_CHARGE_C * np.asarray(wavelength_m, dtype=float) / (PLANCK_J_S * SPEED_OF_LIGHT_M_S)


def photocurrent_a(field, responsivity_a_per_w, *, dark_current_a=0.0):
    """Square-law detection: the mean current i = R |E|^2 + I_d.

    Parameters
    ----------
    field : array_like
        Complex envelope in sqrt(W), any shape.
    responsivity_a_per_w : float
        R in A/W.
    dark_current_a : float, default 0
        I_d in A.

    Returns
    -------
    numpy.ndarray
        The noiseless current in A, same shape as ``field``: the total that carries shot noise.

    See Also
    --------
    linkelf.core.noise.optical.shot.shot_noise_density_a2_per_hz, linkelf.core.noise.optical.shot.shot_noise_a

    Examples
    --------
    >>> round(float(photocurrent_a(np.sqrt(1e-3) * np.exp(0.3j), 0.8, dark_current_a=1e-8)), 12)
    0.00080001
    """
    return float(responsivity_a_per_w) * field_power_w(field) + float(dark_current_a)


#: Planck constant, J s (exact in the SI since 2019)
PLANCK_J_S = constants.PLANCK_J_S


# ------------------------------------------------------------------ the equivalent circuit

#: the forms of the transit term: ``"pole"``, one pole at f_t; ``"uniform"``, the exact response for uniform generation, a time tau
TRANSIT_FORMS = ("pole", "uniform")


def _uniform(u: np.ndarray) -> np.ndarray:
    """2 (u - 1 + exp(-u)) / u^2, the uniform-generation transit response, with its series near u = 0 (1 - u / 3 + u^2 / 12 - ...)."""
    u = np.asarray(u, dtype=complex)
    small = np.abs(u) < 1e-3
    safe = np.where(small, 1.0, u)
    exact = 2.0 * (safe - 1.0 + np.exp(-safe)) / safe ** 2
    series = 1.0 - u / 3.0 + u ** 2 / 12.0 - u ** 3 / 60.0
    return np.where(small, series, exact)


def _f3db_tau() -> float:
    """f tau where abs(2 (u - 1 + e^-u) / u^2) = 1 / sqrt(2), u = j 2 pi f tau: bisection, the magnitude falling monotonically in f tau."""
    lo, hi = 0.1, 1.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if abs(_uniform(np.array([2j * np.pi * mid]))[0]) > 2 ** -0.5:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


#: f_3dB tau of the uniform-generation transit response (a triangle of length tau): 0.5533
UNIFORM_TRANSIT_F3DB_TAU = _f3db_tau()


def transit_response(f_hz, *, form: str = "pole", transit_hz: float | None = None, transit_time_s: float | None = None) -> np.ndarray:
    """A PIN diode's intrinsic response, the carriers' transit, H(f) with H(0) = 1.

    Parameters
    ----------
    f_hz : array_like
    form : {"pole", "uniform"}, default "pole"
        ``"pole"``: 1 / (1 + j f / f_t). ``"uniform"``: the exact form for uniform generation across the intrinsic layer with both
        carriers at one saturated velocity, H(u) = 2 (u - 1 + exp(-u)) / u^2, u = j 2 pi f tau, the transform of a current that
        falls linearly to 0 over the transit time tau (module notes).
    transit_hz : float, optional
        The term's -3 dB frequency (f_t of the pole, or the uniform form's, :data:`UNIFORM_TRANSIT_F3DB_TAU` / tau).
    transit_time_s : float, optional
        Instead: the transit time tau. For the pole, f_t = 3 / (2 pi tau), the pole with the uniform form's mean delay tau / 3, which
        matches it to first order.

    Returns
    -------
    numpy.ndarray
        Complex, on ``f_hz``.

    Raises
    ------
    ValueError
        An unknown form; neither or both of ``transit_hz`` and ``transit_time_s``; a value not above 0.

    Examples
    --------
    >>> abs(transit_response(np.array([75e9]), transit_hz=75e9))[0] ** 2
    np.float64(0.5000000000000001)
    >>> h = transit_response(np.array([0.0, 50e9]), form="uniform", transit_hz=50e9)
    >>> float(h[0].real), round(float(abs(h[1]) ** 2), 9)
    (1.0, 0.5)
    """
    if form not in TRANSIT_FORMS:
        raise ValueError(f"the transit form is one of {TRANSIT_FORMS}, not {form!r}")
    if (transit_hz is None) == (transit_time_s is None):
        raise ValueError("give the transit term as transit_hz or transit_time_s, one of them")
    value = float(transit_hz if transit_hz is not None else transit_time_s)
    if not value > 0:
        raise ValueError("the transit term's frequency or time must be above 0")
    f = np.asarray(f_hz, dtype=float)
    if form == "pole":
        f_t = value if transit_hz is not None else 3.0 / (2.0 * np.pi * value)
        return 1.0 / (1.0 + 1j * f / f_t)
    tau = value if transit_time_s is not None else UNIFORM_TRANSIT_F3DB_TAU / value
    return _uniform(2j * np.pi * f * tau)


def transit_bandwidth_hz(*, form: str = "pole", transit_hz: float | None = None, transit_time_s: float | None = None) -> float:
    """The transit term's -3 dB frequency: ``transit_hz`` itself, or from a transit time (:func:`transit_response`).

    Examples
    --------
    >>> round(transit_bandwidth_hz(form="uniform", transit_time_s=8e-12) / 1e9, 3)
    69.166
    """
    if transit_hz is not None:
        return float(transit_hz)
    if transit_time_s is None:
        raise ValueError("give transit_hz or transit_time_s")
    tau = float(transit_time_s)
    return 3.0 / (2.0 * np.pi * tau) if form == "pole" else UNIFORM_TRANSIT_F3DB_TAU / tau


def photodiode_output_impedance(f_hz, *, c_pd_f: float, r_sh_ohm: float = np.inf, r_pd_ohm: float = 0.0) -> np.ndarray:
    """The diode's output impedance, Z = R_PD + (R_sh parallel C_PD), what a load sees from its terminals (lecture 3, slide 11).

    Examples
    --------
    >>> z = photodiode_output_impedance(np.array([0.0, 1e9]), c_pd_f=40e-15, r_sh_ohm=1e4, r_pd_ohm=10.0)
    >>> round(float(z[0].real), 6), round(float(abs(z[1])), 1)
    (10010.0, 3700.7)
    """
    f = np.asarray(f_hz, dtype=float)
    y = 2j * np.pi * f * float(c_pd_f) + (0.0 if np.isinf(r_sh_ohm) else 1.0 / float(r_sh_ohm))
    with np.errstate(divide="ignore"):
        return float(r_pd_ohm) + np.where(y == 0, np.inf, 1.0 / np.where(y == 0, 1.0, y))


def rc_response(f_hz, *, c_pd_f: float, r_sh_ohm: float = np.inf, r_pd_ohm: float = 0.0, load_ohm: float = 50.0) -> np.ndarray:
    """The output circuit's response into a resistive load: the share of the photocurrent that flows into ``load_ohm``, normalized to
    1 at DC, Z_sh / (Z_sh + R_PD + R_L) over its value at DC, Z_sh = R_sh parallel C_PD (the voltage across the load has the same
    shape).

    Examples
    --------
    >>> h = rc_response(np.array([0.0, 1 / (2 * np.pi * 50 * 40e-15)]), c_pd_f=40e-15)        # the RC pole into 50 ohm
    >>> float(abs(h[0])), round(float(abs(h[1]) ** 2), 12)
    (1.0, 0.5)
    """
    f = np.asarray(f_hz, dtype=float)
    r_sh, r_pd, r_l = float(r_sh_ohm), float(r_pd_ohm), float(load_ohm)
    y = 2j * np.pi * f * float(c_pd_f) + (0.0 if np.isinf(r_sh) else 1.0 / r_sh)
    share = 1.0 / (1.0 + (r_pd + r_l) * y)                           # Z_sh / (Z_sh + R_PD + R_L)
    dc = 1.0 if np.isinf(r_sh) else r_sh / (r_sh + r_pd + r_l)
    return share / dc


def transit_for_total_bandwidth(total_hz: float, *, c_pd_f: float, r_sh_ohm: float = np.inf, r_pd_ohm: float = 0.0,
                                load_ohm: float = 50.0, form: str = "pole") -> float:
    """The transit term that, with the diode's output circuit into ``load_ohm``, puts the whole diode's -3 dB point at ``total_hz``
    (a stated bandwidth is the total into its load, RC included).

    Solved exactly on the circuit: the transit term's magnitude at ``total_hz`` is what makes abs(H_tr H_RC) there 1 / sqrt(2),
    H_RC :func:`rc_response`; not by adding time constants (lecture 3's estimate) or inverse squares. The pole's frequency then
    follows in closed form, the uniform form's time by bisection (its magnitude falls monotonically in f tau, with no nulls).

    Parameters
    ----------
    total_hz : float
        The stated bandwidth of the diode, into ``load_ohm``.
    c_pd_f, r_sh_ohm, r_pd_ohm : float
        The output circuit (:func:`photodiode_output_impedance`).
    load_ohm : float, default 50
        The load the bandwidth was stated into.
    form : {"pole", "uniform"}

    Returns
    -------
    float
        ``"pole"``: f_t in Hz. ``"uniform"``: tau in s.

    Raises
    ------
    ValueError
        The output circuit alone already at or below 1 / sqrt(2) at ``total_hz``: the RC is slower than the stated total, and no
        transit term can meet it.

    Examples
    --------
    The 100G pluggable's photodiode, 50 GHz into 50 ohm with 40 fF and 10 kohm:

    >>> round(transit_for_total_bandwidth(50e9, c_pd_f=40e-15, r_sh_ohm=1e4) / 1e9, 2)
    75.55
    >>> round(transit_for_total_bandwidth(50e9, c_pd_f=40e-15, r_sh_ohm=1e4, form="uniform") * 1e12, 3)
    8.068
    """
    if form not in TRANSIT_FORMS:
        raise ValueError(f"the transit form is one of {TRANSIT_FORMS}, not {form!r}")
    g = float(abs(rc_response(np.array([float(total_hz)]), c_pd_f=c_pd_f, r_sh_ohm=r_sh_ohm, r_pd_ohm=r_pd_ohm, load_ohm=load_ohm)[0]))
    need = 2 ** -0.5 / g                                           # abs(H_tr(total_hz)) wanted
    if not need < 1.0:
        f_rc = 1.0 / (2 * np.pi * (float(r_pd_ohm) + float(load_ohm)) * float(c_pd_f)) if c_pd_f > 0 else np.inf
        raise ValueError(f"the photodiode's output circuit into {load_ohm:g} ohm is already at {20 * np.log10(g):.2f} dB at "
                         f"{total_hz / 1e9:g} GHz (its RC pole near {f_rc / 1e9:.4g} GHz), slower than the stated total: no transit "
                         "term can meet it; check the capacitance, the resistances and the load the bandwidth was stated into")
    if form == "pole":
        return float(total_hz) / float(np.sqrt(1.0 / need ** 2 - 1.0))
    lo, hi = 1e-6 / float(total_hz), UNIFORM_TRANSIT_F3DB_TAU / float(total_hz) * 0.999999   # abs(H) falls monotonically in tau
    lo = min(lo, hi * 1e-3)
    for _ in range(200):
        mid = np.sqrt(lo * hi)
        if abs(_uniform(np.array([2j * np.pi * float(total_hz) * mid]))[0]) > need:
            lo = mid
        else:
            hi = mid
    return float(np.sqrt(lo * hi))
