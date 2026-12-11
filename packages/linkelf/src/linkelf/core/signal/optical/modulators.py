"""Optical modulators as static curves on the field: Mach-Zehnder and electro-absorption.

A modulator multiplies the optical field by a complex transmission t(V) of the drive voltage V(t):
E_out(t) = t(V(t)) E_in(t). This is the static curve of the filter, curve, filter structure: the electrode's bandwidth before it and an optical
filter after it are ordinary filters (:mod:`linkelf.core.operators.filters`) applied by the block that uses the curve.
Convention for the phase and the chirp factor: :mod:`linkelf.core.signal.optical.field`.

**Mach-Zehnder** (:func:`mach_zehnder_transmission`). Two arms with phases phi_1 and phi_2 recombine as
w_1 exp(j phi_1) + w_2 exp(j phi_2). A balanced modulator has w_1 = w_2 = 1/2 and no light at its null; an
imbalance w_1 = (1 + g) / 2, w_2 = (1 - g) / 2 keeps the peak transmission at 1 and leaves g^2 at the null,
so the extinction ratio is 1 / g^2 and g = 10^(-ER / 20). With phi = pi (V + V_bias) / (2 V_pi):

- push-pull (phi_1 = phi, phi_2 = -phi): t = cos(phi) + j g sin(phi), real and so chirp-free when g = 0;
- single drive (phi_1 = 2 phi, phi_2 = 0): t = exp(j phi) (cos(phi) + j g sin(phi)), the same power with
  the common phase phi, whose small-signal chirp factor is -cot(phi) (-1 at the quadrature
  V + V_bias = V_pi / 2; F. Koyama and K. Iga, "Frequency chirping in external modulators",
  J. Lightwave Technol. 6(1), 1988).

V_pi swings the arms' phase difference by pi, from the peak to the null; the power transmission is
cos^2(phi) + g^2 sin^2(phi), times the insertion loss (Agrawal, *Fiber-Optic Communication Systems*,
4th ed., chapter 3, "External modulation").

**Electro-absorption** (:func:`electro_absorption_transmission`). The power transmission T(V) is a measured
curve (a table, interpolated in dB, or a callable), and the refractive-index change that goes with the
absorption change gives the phase (alpha / 2) ln T, alpha the chirp factor (the transient chirp
(alpha / 4 pi) d(ln P)/dt of T. L. Koch and J. E. Bowers, "Nature of wavelength chirping in directly
modulated semiconductor lasers", Electron. Lett. 20(25), 1984, as for any modulator with a constant alpha).

An EAM's alpha follows its absorption, through the Kramers-Kronig relations: positive where it absorbs little, through zero
near the steep part of the curve and negative where it absorbs most, so that across one PAM4 swing it can run from 0 to 1 (the
measured O-band CWDM EML of IEEE 802.3df contribution johnson_3df_01a_221011, October 2022). A bias-dependent alpha(V), a table
or a callable, gives the phase phi(V) = integral of (alpha(V) / 2) d(ln T) along the curve (:func:`electro_absorption_phase`):
the instantaneous chirp (alpha(V) / 4 pi) d(ln P)/dt at the alpha of the voltage the modulator is at. A constant alpha gives
(alpha / 2) ln T again, to the last bit. A phase table beside the power table, the two columns T(V) and phi(V), is this
integral tabulated: the pair holds one alpha(V) = 2 d(phi)/d(ln T), so either form is the same model.

**Temperature corners** (:func:`ea_curve_at_corner`). An uncooled EML's absorption edge drifts against its laser's line (about
0.5 nm/K against 0.1 nm/K), so a module tracks its bias with the temperature and the curve's slope changes. The simplest form
consistent with the published corners moves the curve to the tracked bias and stretches its voltage axis about it,
T_c(V) = T(V_b0 + (V - V_b) / sigma), sigma above 1 a softer curve (a cold one), below 1 a steeper one.
"""

from __future__ import annotations

import numpy as np

__all__ = ["mach_zehnder_transmission", "mach_zehnder_field", "electro_absorption_transmission",
           "electro_absorption_field", "electro_absorption_phase", "ea_curve_at_corner", "CHIRP_GRID_POINTS"]

_DRIVES = ("push-pull", "single")

#: points of the grid a callable alpha(V) is read on, over the span of a tabulated T(V)
CHIRP_GRID_POINTS = 2049
#: sub-intervals each segment of an alpha(V) table is cut into when T(V) is a callable (the integral's trapezoids)
_CHIRP_SUBSTEPS = 64


def mach_zehnder_transmission(drive_v, v_pi_v, bias_v, *, insertion_loss_db=0.0, extinction_ratio_db=np.inf,
                              drive="push-pull"):
    """Complex field transmission t(V) of a Mach-Zehnder modulator.

    Parameters
    ----------
    drive_v : array_like
        Drive voltage V in V, any shape.
    v_pi_v : float
        V_pi in V: the voltage that moves the arms' phase difference by pi (peak to null), more than 0.
    bias_v : float
        Bias in V, added to the drive. 0 is the peak; V_pi / 2 the quadrature on the falling slope (the transmission falls
        as the drive rises); -V_pi / 2 the quadrature on the rising slope; V_pi the null.
    insertion_loss_db : float, default 0
        Loss at the peak, in dB (power).
    extinction_ratio_db : float, default inf
        Peak over null power, in dB, from an arm imbalance g = 10^(-ER / 20); ``inf`` is a balanced
        modulator.
    drive : {"push-pull", "single"}, default "push-pull"
        Push-pull drives the arms in opposite directions (no chirp with a balanced modulator); single
        drives one arm, which adds the common phase pi (V + V_bias) / (2 V_pi).

    Returns
    -------
    numpy.ndarray
        Complex t, same shape as ``drive_v``: E_out = t E_in.

    See Also
    --------
    mach_zehnder_field

    Examples
    --------
    >>> t = mach_zehnder_transmission([0.0, 1.5, 3.0], 3.0, 0.0)                 # peak, quadrature, null
    >>> (np.round(np.abs(t) ** 2, 12) + 0.0).tolist()
    [1.0, 0.5, 0.0]
    >>> t = mach_zehnder_transmission([0.0, 3.0], 3.0, 0.0, extinction_ratio_db=20.0)
    >>> round(float(10 * np.log10(abs(t[0]) ** 2 / abs(t[1]) ** 2)), 9)
    20.0
    """
    if drive not in _DRIVES:
        raise ValueError(f"drive must be one of {_DRIVES}")
    if not float(v_pi_v) > 0:
        raise ValueError("v_pi_v must be more than 0")
    if not float(extinction_ratio_db) > 0:
        raise ValueError("extinction_ratio_db must be more than 0")
    g = 10.0 ** (-float(extinction_ratio_db) / 20.0)
    phi = np.pi * (np.asarray(drive_v, dtype=float) + float(bias_v)) / (2.0 * float(v_pi_v))
    t = np.cos(phi) + 1j * g * np.sin(phi)
    if drive == "single":
        t = t * np.exp(1j * phi)
    return 10.0 ** (-float(insertion_loss_db) / 20.0) * t


def mach_zehnder_field(field_in, drive_v, v_pi_v, bias_v, *, insertion_loss_db=0.0, extinction_ratio_db=np.inf,
                       drive="push-pull"):
    """Field after a Mach-Zehnder modulator: E_out = t(V) E_in (:func:`mach_zehnder_transmission`).

    Parameters
    ----------
    field_in : array_like
        Input field in sqrt(W) (a CW laser, :func:`linkelf.core.signal.optical.laser.cw_laser_field`), broadcast
        against ``drive_v``.
    drive_v : array_like
        Drive voltage in V, sample by sample.
    v_pi_v, bias_v, insertion_loss_db, extinction_ratio_db, drive
        As :func:`mach_zehnder_transmission`.

    Returns
    -------
    numpy.ndarray
        Output field in sqrt(W).

    Examples
    --------
    >>> e = mach_zehnder_field(np.sqrt(1e-3), [0.0, 1.0], 2.0, 1.0, insertion_loss_db=3.0)
    >>> np.round(np.abs(e) ** 2 * 1e3, 4).tolist()                # mW: quadrature, then the null
    [0.2506, 0.0]
    """
    return np.asarray(field_in) * mach_zehnder_transmission(drive_v, v_pi_v, bias_v,
                                                            insertion_loss_db=insertion_loss_db,
                                                            extinction_ratio_db=extinction_ratio_db, drive=drive)


def _ea_power_transmission(drive_v, curve):
    v = np.asarray(drive_v, dtype=float)
    if callable(curve):
        t = np.broadcast_to(np.asarray(curve(v), dtype=float), v.shape)
    else:
        v_tab, t_tab = (np.asarray(a, dtype=float) for a in curve)
        if np.any(t_tab <= 0):
            raise ValueError("a tabulated transmission must be more than 0 (it is interpolated in dB)")
        if np.any(np.diff(v_tab) <= 0):
            raise ValueError("the table's voltages must increase")
        t = np.exp(np.interp(v, v_tab, np.log(t_tab)))
    if np.any(t < 0) or np.any(t > 1):
        raise ValueError("a power transmission lies in [0, 1]")
    return t


def _varies(chirp_alpha) -> bool:
    """Whether ``chirp_alpha`` is alpha(V), a table or a callable, rather than a number."""
    return callable(chirp_alpha) or isinstance(chirp_alpha, (tuple, list)) or (isinstance(chirp_alpha, np.ndarray) and chirp_alpha.ndim > 0)


def _alpha_table(curve, chirp_alpha) -> tuple[np.ndarray, np.ndarray]:
    """alpha(V) as a table (v, alpha), interpolated linearly and held beyond its ends: a table as given, a callable read on
    :data:`CHIRP_GRID_POINTS` points over a tabulated curve's span."""
    if callable(chirp_alpha):
        if callable(curve):
            raise ValueError("a callable alpha(V) is read over the span of a tabulated T(V): with a callable curve give alpha(V) as "
                             "a table (v, alpha)")
        v_tab = np.asarray(curve[0], dtype=float)
        v = np.linspace(float(v_tab[0]), float(v_tab[-1]), CHIRP_GRID_POINTS)
        a = np.array(np.broadcast_to(np.asarray(chirp_alpha(v), dtype=float), v.shape))
    else:
        try:
            v, a = (np.asarray(x, dtype=float).ravel() for x in chirp_alpha)
        except (TypeError, ValueError) as err:
            raise ValueError("chirp_alpha is a number, a table (v, alpha) or a callable v -> alpha") from err
        if v.size < 1 or v.size != a.size:
            raise ValueError("an alpha(V) table holds as many alphas as voltages, at least one")
        if np.any(np.diff(v) <= 0):
            raise ValueError("the alpha(V) table's voltages must increase")
    if not (np.all(np.isfinite(v)) and np.all(np.isfinite(a))):
        raise ValueError("alpha(V) is finite")
    return v, a


def _log_t(t) -> np.ndarray:
    """ln T where T > 0, and 0 where T = 0 (where the phase is set to 0)."""
    t = np.asarray(t, dtype=float)
    with np.errstate(divide="ignore"):
        return np.where(t > 0, np.log(np.where(t > 0, t, 1.0)), 0.0)


def electro_absorption_phase(drive_v, curve, chirp_alpha) -> np.ndarray:
    """The phase of an electro-absorption modulator's field, phi(V) = integral of (alpha(V) / 2) d(ln T), in rad.

    Parameters
    ----------
    drive_v : array_like
        The voltage V at the curve, any shape.
    curve : (array_like, array_like) or callable
        T(V), as :func:`electro_absorption_transmission` takes it.
    chirp_alpha : float, (array_like, array_like) or callable
        alpha: a number, constant; or alpha(V), a table ``(v, alpha)`` with increasing voltages, interpolated linearly and held
        beyond its ends, or a callable ``v -> alpha``, read on :data:`CHIRP_GRID_POINTS` points over the span of a tabulated
        curve and held beyond it (with a callable curve, give alpha(V) as a table). Its voltages are the curve's, the bias
        included.

    Returns
    -------
    numpy.ndarray
        phi, same shape as ``drive_v``: (alpha / 2) ln T for a number; for alpha(V), by parts,
        phi = (1/2) [alpha(V) ln T(V) - integral of ln T d(alpha)], whose derivative is (alpha(V) / 2) d(ln T)/dV, the integral
        taken from the alpha table's first voltage. A phase is defined up to a constant, which no measure reads: this one is
        (alpha / 2) ln T wherever alpha has not varied, so a constant alpha(V) gives the constant's phase to the last bit.
        Where T = 0 the phase is 0.

    Raises
    ------
    ValueError
        An alpha table whose voltages do not increase or whose lengths differ, a value that is not finite, a callable alpha
        with a callable curve; and the curve's own refusals.

    Notes
    -----
    alpha(V) is linear between its table's voltages, and a tabulated ln T is linear between the curve's: on the union of the two
    grids both are linear in each interval, so the trapezoids of the integral are exact there, and the integral from an interval's
    start to a voltage inside it is the trapezoid to that voltage. A callable curve is read with each alpha segment cut into 64
    (the trapezoids' error is then of order the curve's second derivative times (segment / 64)^2), and at the drive.

    Examples
    --------
    A linear alpha(V) = a + b V on a curve with ln T = k V gives phi = (k / 2) (a V + b V^2 / 2), up to a constant:

    >>> k, a, b = 2.0, 0.5, 0.25
    >>> v = np.array([-1.5, -1.0, -0.5])
    >>> phi = electro_absorption_phase(v, ([-2.0, 0.0], np.exp(k * np.array([-2.0, 0.0]))), ([-2.0, 0.0], [a - 2 * b, a]))
    >>> exact = k / 2 * (a * v + b * v ** 2 / 2)
    >>> (np.round(phi - phi[0] - (exact - exact[0]), 12) + 0.0).tolist()
    [0.0, 0.0, 0.0]
    >>> t = ([-2.0, 0.0], [0.05, 0.8])
    >>> bool(np.array_equal(electro_absorption_phase(v, t, ([-3.0, 1.0], [0.6, 0.6])), electro_absorption_phase(v, t, 0.6)))
    True
    """
    v = np.asarray(drive_v, dtype=float)
    log_t = _log_t(_ea_power_transmission(v, curve))
    if not _varies(chirp_alpha):
        return 0.5 * float(chirp_alpha) * log_t
    v_a, a_tab = _alpha_table(curve, chirp_alpha)
    knots = v_a
    if callable(curve):                                       # a smooth curve: each alpha segment cut into trapezoids
        if v_a.size > 1:
            steps = np.linspace(0.0, 1.0, _CHIRP_SUBSTEPS + 1)[1:-1]
            knots = np.union1d(v_a, (v_a[:-1, None] + np.diff(v_a)[:, None] * steps[None, :]).ravel())
    else:                                                     # a table: alpha and ln T linear on the union of the grids
        v_t = np.asarray(curve[0], dtype=float)
        knots = np.union1d(v_a, v_t[(v_t > v_a[0]) & (v_t < v_a[-1])])
    a_k = np.interp(knots, v_a, a_tab)
    l_k = _log_t(_ea_power_transmission(knots, curve))
    big = np.r_[0.0, np.cumsum(np.diff(a_k) * (0.5 * (l_k[:-1] + l_k[1:])))]        # integral of ln T d(alpha), at each knot
    a_v = np.interp(v, v_a, a_tab)
    i = np.clip(np.searchsorted(knots, v, side="right") - 1, 0, knots.size - 1)
    inside = (v > knots[0]) & (v < knots[-1])
    part = np.where(inside, (a_v - a_k[i]) * (0.5 * (l_k[i] + log_t)), 0.0)         # from the interval's start to v
    return 0.5 * a_v * log_t - 0.5 * (big[i] + part)


def electro_absorption_transmission(drive_v, curve, *, chirp_alpha, insertion_loss_db=0.0):
    """Complex field transmission of an electro-absorption modulator: sqrt(T) exp(j phi), phi = (alpha / 2) ln T.

    Parameters
    ----------
    drive_v : array_like
        Drive voltage V in V, any shape.
    curve : (array_like, array_like) or callable
        The power transmission T(V), in [0, 1]: a table ``(v, T)`` with increasing voltages, interpolated
        linearly in dB (in ln T) and held beyond its ends; or a callable ``v -> T``.
    chirp_alpha : float, (array_like, array_like) or callable
        Chirp factor alpha (sign as in :mod:`linkelf.core.signal.optical.field`: alpha > 0 raises the frequency as the
        transmission rises): a number; or alpha(V), a table ``(v, alpha)`` or a callable, whose phase is the integral of
        (alpha(V) / 2) d(ln T) along the curve (:func:`electro_absorption_phase`).
    insertion_loss_db : float, default 0
        Extra loss in dB, on top of the curve; it adds no phase.

    Returns
    -------
    numpy.ndarray
        Complex t, same shape as ``drive_v``: |t|^2 = T(V) 10^(-IL / 10) and arg t = (alpha / 2) ln T(V), or
        :func:`electro_absorption_phase`'s phi for alpha(V). Where T = 0 the phase is set to 0.

    See Also
    --------
    electro_absorption_field, electro_absorption_phase

    Examples
    --------
    >>> t = electro_absorption_transmission([0.0, -1.0], ([-2.0, 0.0], [0.05, 0.8]), chirp_alpha=1.0)
    >>> np.round(np.abs(t) ** 2, 6).tolist(), np.round(np.angle(t), 6).tolist()
    ([0.8, 0.2], [-0.111572, -0.804719])
    """
    t = _ea_power_transmission(drive_v, curve)
    if _varies(chirp_alpha):
        phase = np.where(t > 0, electro_absorption_phase(drive_v, curve, chirp_alpha), 0.0)
    else:
        with np.errstate(divide="ignore"):
            phase = np.where(t > 0, 0.5 * float(chirp_alpha) * np.log(np.where(t > 0, t, 1.0)), 0.0)
    return 10.0 ** (-float(insertion_loss_db) / 20.0) * np.sqrt(t) * np.exp(1j * phase)


def ea_curve_at_corner(curve, *, nominal_bias_v, bias_v, stretch=1.0):
    """An electro-absorption curve moved to a temperature corner: T_c(V) = T(V_b0 + (V - V_b) / sigma).

    The curve is moved so that the corner's bias ``bias_v`` sits where the nominal bias did, and its voltage axis is stretched
    about it by ``stretch`` (module notes). The same map moves an alpha(V) table, whose alpha then follows the absorption state.

    Parameters
    ----------
    curve : (array_like, array_like) or callable
        T(V) or alpha(V) at the nominal corner: a table ``(v, y)``, or a callable.
    nominal_bias_v, bias_v : float
        V_b0, the nominal bias, and V_b, the corner's.
    stretch : float, default 1
        sigma, more than 0: above 1 the corner's curve is softer (its slope at the bias over sigma).

    Returns
    -------
    tuple of numpy.ndarray or callable
        A table ``(V_b + sigma (v - V_b0), y)``, the same points moved (a table interpolated in dB stays one, since the map is
        linear), or a callable ``V -> curve(V_b0 + (V - V_b) / sigma)``.

    Raises
    ------
    ValueError
        A stretch not above 0 or not finite.

    Examples
    --------
    >>> v, t = ea_curve_at_corner(([-2.0, -1.45, -1.0], [0.1, 0.5, 0.9]), nominal_bias_v=-1.45, bias_v=-2.35, stretch=2.0)
    >>> np.round(v, 6).tolist(), t.tolist()
    ([-3.45, -2.35, -1.45], [0.1, 0.5, 0.9])
    >>> f = ea_curve_at_corner(lambda x: np.exp(x), nominal_bias_v=-1.45, bias_v=-1.05, stretch=0.5)
    >>> round(float(f(-1.05)), 12) == round(float(np.exp(-1.45)), 12)
    True
    """
    s = float(stretch)
    if not (np.isfinite(s) and s > 0):
        raise ValueError(f"a corner's stretch is above 0 and finite, not {stretch!r}")
    b0, b = float(nominal_bias_v), float(bias_v)
    if callable(curve):
        return lambda v: curve(b0 + (np.asarray(v, dtype=float) - b) / s)
    v_tab, y_tab = (np.asarray(x, dtype=float) for x in curve)
    return b + s * (v_tab - b0), y_tab.copy()


def electro_absorption_field(field_in, drive_v, curve, *, chirp_alpha, insertion_loss_db=0.0):
    """Field after an electro-absorption modulator: E_out = t(V) E_in (:func:`electro_absorption_transmission`).

    Parameters
    ----------
    field_in : array_like
        Input field in sqrt(W), broadcast against ``drive_v``.
    drive_v : array_like
        Drive voltage in V, sample by sample.
    curve, chirp_alpha, insertion_loss_db
        As :func:`electro_absorption_transmission` (``chirp_alpha`` a number or alpha(V)).

    Returns
    -------
    numpy.ndarray
        Output field in sqrt(W).

    Examples
    --------
    >>> e = electro_absorption_field(np.sqrt(2e-3), 0.0, lambda v: np.exp(v) * 0.5, chirp_alpha=0.0)
    >>> round(float(abs(e) ** 2) * 1e3, 12)
    1.0
    """
    return np.asarray(field_in) * electro_absorption_transmission(drive_v, curve, chirp_alpha=chirp_alpha,
                                                                  insertion_loss_db=insertion_loss_db)
