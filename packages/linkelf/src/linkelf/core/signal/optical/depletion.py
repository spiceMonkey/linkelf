"""A silicon depletion phase shifter, and the Mach-Zehnder modulator built from two of them in series push-pull.

**One arm.** A silicon modulator's arm is a rib waveguide with a lateral PN junction across it, held in reverse bias. A reverse
voltage V widens the junction's depletion region, which sweeps free carriers out of the light's mode: the plasma dispersion of
silicon (R. A. Soref and B. R. Bennett, "Electrooptical effects in silicon", IEEE J. Quantum Electron. 23(1), 1987) then raises
the waveguide's index and lowers its free-carrier loss. Both changes follow the carriers removed, the junction's depletion charge
per unit length Q(V), to first order: the phase and the loss of an arm are linear in Q (G. T. Reed et al., "Silicon optical
modulators", Nature Photonics 4, 2010). The charge follows the junction's law (S. M. Sze and K. K. Ng, *Physics of Semiconductor
Devices*, 3rd ed., Wiley 2007, chapter 2):

- ``"abrupt"``: Q proportional to sqrt(V_bi + V), V_bi the built-in voltage (:func:`built_in_voltage`);
- ``"graded"``: Q proportional to (V_bi + V)^(1 - m), m the grading coefficient (1/3 for a linearly graded junction, 1/2 the
  abrupt one);
- ``"linear"``: Q proportional to V, a phase linear in the voltage (the curve of an ideal electro-optic arm);
- ``"table"``: a measured arm (:class:`PhaseTable`): its phase and loss per unit length against V, with the charge beside them or,
  where no charge is given, the charge taken proportional to the phase. Outside its voltages the arm is read at the table's end
  (its phase, loss and charge held), which a :class:`PhaseTableRangeWarning` says: a series pair's split solved on a held charge
  is not the arm's (a table over 1.5 to 3.5 V of the abrupt law's arm at 2.5 V of bias, driven by 2.5 V, puts the junctions at
  4.13 and 1.63 V where the law itself gives 3.86 and 1.36 V), so a table covers the bias and the drive's whole swing.

Every law is read through its coordinate about the junction's DC reverse bias v_b (:func:`depletion_coordinate`):
q(V) = (Q(V) - Q(v_b)) / Q'(v_b), in volts, 0 at the bias and of slope 1 there. The arm's phase retardation over its length L,
relative to the bias, and its loss are

    Phi(V) = (pi L / V_pi L) q(V),    alpha(V) = alpha_b + alpha' q(V)   (dB per unit length),

V_pi L the arm's efficiency at the bias, alpha_b its loss there and alpha' that loss's slope per volt (below 0: the depletion
removes carriers). For the abrupt law, Phi(V) = (2 pi L sqrt(V_bi + v_b) / V_pi L) (sqrt(V_bi + V) - sqrt(V_bi + v_b)): the
square-root law to which published silicon arms are fitted at their bias.

**Series push-pull.** The two arms' junctions sit back to back between the electrode's two lines, their shared node floating (or
held at the bias through a resistor that RF does not see), and the drive v is the voltage across the pair. A resistor R that holds
the node relaxes it toward the equal split below 1 / (2 pi R 2 c_j L), the node's capacitance being both junctions' (on a 2.75 mm
arm of 198 pF/m, 1.09 pF: 0.15 MHz for 1 Mohm, 1.5 MHz for 100 kohm, 15 MHz for 10 kohm); there the two splits differ by 0.005 dB
of OMA and 0.01 dB of extinction at the 200G pluggable design's drive, a slow wander that is not modelled (the split is the
charge's at every frequency). So the junctions'
voltages are V_a = v_b + d_a and V_b = v_b - d_b with d_a + d_b = v, and the floating node holds the charge: what one junction
gains the other loses, Q(V_a) - Q(v_b) = Q(v_b) - Q(V_b), or q(V_a) = -q(V_b) (:func:`series_push_pull_split`). The arms' phase
difference is then 2 Phi(V_a) and their common phase is 0, for every law in which the phase follows the charge. For the abrupt law
the split has a closed form: with s = sqrt(V_bi + v_b), sqrt(V_bi + V_a) = s + v / (4 s) and sqrt(V_bi + V_b) = s - v / (4 s), so
that the phase difference is exactly linear in v, (pi / V_pi) v with V_pi = V_pi L / L, and each junction sits v^2 / (16 (V_bi +
v_b)) above the equal split v_b +- v / 2. Splitting the drive equally instead would bend the phase difference (by 1.0022 times at
0.9 V and 1.0061 times at 1.5 V on a 2.75 mm arm of 1.5 V cm at 2.5 V of bias) and give the light a common phase the floating node
does not allow. The laws other than the abrupt and the linear one are split by a safeguarded Newton solve (the graded law in
(V_bi + V)^(1 - m), where its charge is linear and a junction at -V_bi is the solve's end: a drive beyond 2^(1 / (1 - m))
(V_bi + v_b), of either sign, is forward bias).

**The curve** (:func:`depletion_mach_zehnder_transmission`). The arms recombine through couplers whose imbalance leaves the null
the extinction ratio's g^2 (g = 10^(-ER / 20)), as in :func:`~linkelf.core.signal.optical.modulators.mach_zehnder_transmission`,
with a static phase theta between them (a heater's: the thermal bias that sets the quadrature):

    t(v) = 10^(-IL / 20) [w_2 a(V_a) exp(-j (Phi(V_a) + theta / 2)) + w_1 a(V_b) exp(-j (Phi(V_b) - theta / 2))],

w_1, w_2 = (1 +- g) / 2, a(V) = 10^(-alpha(V) L / 20) the arm's amplitude, IL the modulator's passive loss (its couplers and
routing; the phase shifters' own loss is in a). A wave gathers exp(-j beta L), so a retardation is a negative phase on the field
(:mod:`linkelf.core.signal.optical.field`). The transmission is cos^2((Phi_a - Phi_b + theta) / 2) of the arms' light: its peak
at a retardation difference of 0, its null at pi; theta = -pi / 2, the default, is the quadrature on the rising slope, where the
light rises with v. With the linear law and no loss modulation the curve is :func:`mach_zehnder_transmission
<linkelf.core.signal.optical.modulators.mach_zehnder_transmission>` at V_pi = V_pi L / L and V_bias = theta V_pi / pi, to rounding;
with the abrupt law and the split above, too, its V_pi the small-signal one at the bias. The loss's modulation (the arm that
depletes more loses less) moves the arms' amplitudes against each other: a small chirp, whose factor at the quadrature is
alpha_H = -ln(10) alpha' V_pi L / (20 pi) for balanced couplers (0.046 for -0.084 dB/mm/V at 1.5 V cm).

**The couplers' imbalance, and its side**. The weaker weight w_2 = (1 - g) / 2 is put on arm a, the arm a positive
drive depletes more. Weakening arm b instead gives the same device on the other slope with the drive inverted, exactly: with
w_1 and w_2 exchanged, t(v) at theta equals this function's t(-v) at -theta, since the split by charge exchanges the junctions
when the drive changes sign. Both sides are physical: which arm a fabricated coupler weakens is not drawn (unless an imbalance is
designed in), and the bias control picks the slope it locks to. They give the imbalance's chirp opposite signs about the loss
modulation's: on the 200G pluggable design's modulator (25 dB of extinction, -0.084 dB/mm/V), +0.160 on this side and -0.066 on
the other, 0.046 balanced. A positive alpha_H costs light under positive dispersion (:mod:`linkelf.core.signal.optical.fiber`'s
convention, checked on this curve's own field): through the 500 m compliance channels of the 800GBASE-DR4 transmitter test, this
side loses at most 0.028 dB at 53 GHz (at +0.37 ps/nm) and the other 0.02 dB (at -0.55 ps/nm), so this side is the
conservative one.

Not modelled: forward bias (a drive that takes a junction past -V_bi is refused; between 0 and -V_bi the law is read as given,
with no injected carriers), a capacitance that follows the swing (the electrode takes the junction's at the bias,
:class:`~linkelf.blocks.optical.electrodes.TravellingWaveElectrode`), the wavelength's change of the phase, heater crosstalk and
dither, and dual drive (each arm driven alone from its own line; the commercial 200G-per-lane designs surveyed drive a series
pair).
"""

from __future__ import annotations

import warnings
from typing import NamedTuple

import numpy as np

from linkelf.core import constants
from linkelf.warn import TableRangeWarning

__all__ = ["BOLTZMANN_EV_PER_K", "SILICON_INTRINSIC_PER_CM3", "LAWS", "PhaseTable", "PhaseShifter", "built_in_voltage",
           "depletion_coordinate", "arm_phase_rad", "arm_loss_db", "series_push_pull_split", "phase_shifter_v_pi",
           "depletion_mach_zehnder_transmission", "PhaseTableRangeWarning"]

#: Boltzmann's constant in eV/K (exact in the SI since 2019): k T / q in volts at T
BOLTZMANN_EV_PER_K = constants.BOLTZMANN_EV_PER_K
#: silicon's intrinsic carrier density at 300 K, per cm^3 (the value device texts round to; Sze and Ng give 9.65e9)
SILICON_INTRINSIC_PER_CM3 = 1.0e10
#: the junction laws
LAWS = ("abrupt", "graded", "linear", "table")
#: the Newton solve's iterations at most, and its step below which it stops (V)
_SPLIT_ITERATIONS, _SPLIT_TOL_V = 60, 1e-15


class PhaseTableRangeWarning(TableRangeWarning):
    """A measured arm (``law="table"``) was read at a junction voltage outside its :class:`PhaseTable`'s voltages, where its
    phase, loss and charge are held at the table's end; a series pair's split is then solved on that held charge."""


class PhaseTable(NamedTuple):
    """A measured arm: its phase retardation and loss per unit length against the junction's reverse voltage.

    Attributes
    ----------
    v : tuple of float
        Reverse voltages, increasing, V.
    phase_rad_per_m : tuple of float
        The retardation per metre at each voltage (any reference: only its changes are read), increasing with V.
    loss_db_per_m : tuple of float
        The optical loss per metre at each voltage, dB/m.
    charge : tuple of float, optional
        The junction's depletion charge per unit length at each voltage, in any unit, increasing with V: what the series split
        holds equal and opposite. Empty: taken proportional to the phase.
    """

    v: tuple
    phase_rad_per_m: tuple
    loss_db_per_m: tuple
    charge: tuple = ()


class PhaseShifter(NamedTuple):
    """One arm's depletion phase shifter per unit length, about its junction's DC reverse bias (module notes).

    Attributes
    ----------
    bias_v : float
        v_b, the junction's DC reverse bias, V (positive in reverse).
    v_pi_l_v_m : float, default nan
        V_pi L of one arm at the bias, V m (1.5 V cm = 0.015 V m): the arm's phase moves by pi over a length L at
        V = v_b + V_pi L / L. Not for a table, whose phase gives it.
    loss_db_per_m : float, default 0
        alpha_b, the arm's optical loss at the bias, dB/m. Not for a table.
    loss_slope_db_per_m_v : float, default 0
        alpha', the loss's change per volt of the law's coordinate at the bias, dB/m/V; below 0 where the depletion removes
        carriers. Not for a table.
    law : {"abrupt", "graded", "linear", "table"}, default "abrupt"
    built_in_v : float, default nan
        V_bi, for the abrupt and the graded laws (:func:`built_in_voltage`).
    grading : float, default 0.5
        m of the graded law, (V_bi + V)^(1 - m); 1/3 a linearly graded junction, 1/2 the abrupt one.
    table : PhaseTable, optional
        The measured arm, for ``law="table"``.
    """

    bias_v: float
    v_pi_l_v_m: float = np.nan
    loss_db_per_m: float = 0.0
    loss_slope_db_per_m_v: float = 0.0
    law: str = "abrupt"
    built_in_v: float = np.nan
    grading: float = 0.5
    table: PhaseTable | None = None


def built_in_voltage(n_a_per_cm3, n_d_per_cm3, *, temperature_k=300.0, n_i_per_cm3=SILICON_INTRINSIC_PER_CM3) -> float:
    """A PN junction's built-in voltage: V_bi = (k T / q) ln(N_A N_D / n_i^2) (Sze and Ng, chapter 2).

    Parameters
    ----------
    n_a_per_cm3, n_d_per_cm3 : float
        The acceptor and donor densities, per cm^3.
    temperature_k : float, default 300
    n_i_per_cm3 : float, default :data:`SILICON_INTRINSIC_PER_CM3`
        The intrinsic carrier density at that temperature.

    Returns
    -------
    float
        V_bi in V.

    Examples
    --------
    >>> round(built_in_voltage(6.7e17, 6.7e17), 4)
    0.9317
    """
    return float(BOLTZMANN_EV_PER_K * float(temperature_k) * np.log(float(n_a_per_cm3) * float(n_d_per_cm3) / float(n_i_per_cm3) ** 2))


def _check(ps: PhaseShifter) -> None:
    if ps.law not in LAWS:
        raise ValueError(f"a phase shifter's law is one of {LAWS}, not {ps.law!r}")
    if not np.isfinite(ps.bias_v):
        raise ValueError("a phase shifter's bias_v must be finite")
    if ps.law == "table":
        t = ps.table
        if not isinstance(t, PhaseTable):
            raise ValueError("law='table' takes a PhaseTable as table")
        v = np.asarray(t.v, dtype=float)
        cols = [np.asarray(t.phase_rad_per_m, dtype=float), np.asarray(t.loss_db_per_m, dtype=float)]
        if len(t.charge):
            cols.append(np.asarray(t.charge, dtype=float))
        if v.ndim != 1 or v.size < 3 or np.any(np.diff(v) <= 0) or any(c.shape != v.shape for c in cols):
            raise ValueError("a PhaseTable takes three or more increasing voltages, one phase and one loss (and one charge) each")
        if not all(np.all(np.isfinite(c)) for c in (v, *cols)):
            raise ValueError("a PhaseTable's values must be finite")
        if np.any(np.diff(cols[0]) <= 0) or (len(cols) == 3 and np.any(np.diff(cols[2]) <= 0)):
            raise ValueError("a PhaseTable's phase (and charge) must increase with the reverse voltage")
        if not v[0] <= ps.bias_v <= v[-1]:
            raise ValueError(f"the bias {ps.bias_v:g} V lies outside the PhaseTable's voltages ({v[0]:g} to {v[-1]:g} V)")
        return
    if not 0 < ps.v_pi_l_v_m < np.inf:
        raise ValueError("a phase shifter's v_pi_l_v_m must be finite and above 0")
    if not (np.isfinite(ps.loss_db_per_m) and np.isfinite(ps.loss_slope_db_per_m_v)):
        raise ValueError("a phase shifter's loss_db_per_m and loss_slope_db_per_m_v must be finite")
    if ps.law in ("abrupt", "graded"):
        if not np.isfinite(ps.built_in_v) or not ps.built_in_v + ps.bias_v > 0:
            raise ValueError(f"the {ps.law} law takes a finite built_in_v with built_in_v + bias_v above 0")
        if ps.law == "graded" and not 0 < ps.grading < 1:
            raise ValueError("the graded law's grading m lies between 0 and 1")


def _table_fits(t: PhaseTable):
    from scipy.interpolate import PchipInterpolator

    v = np.asarray(t.v, dtype=float)
    phase = PchipInterpolator(v, np.asarray(t.phase_rad_per_m, dtype=float), extrapolate=False)
    loss = PchipInterpolator(v, np.asarray(t.loss_db_per_m, dtype=float), extrapolate=False)
    charge = PchipInterpolator(v, np.asarray(t.charge if len(t.charge) else t.phase_rad_per_m, dtype=float), extrapolate=False)
    return v, phase, loss, charge


def _held(v, grid: np.ndarray) -> np.ndarray:
    """``v`` held inside the table's voltages: a measured arm is read at its ends beyond them."""
    return np.clip(np.asarray(v, dtype=float), grid[0], grid[-1])


def _table_range(ps: PhaseShifter, *v, stacklevel: int = 3) -> None:
    """Warn when a measured arm is read outside its table (it is held at the table's end there)."""
    if ps.law != "table":
        return
    lo, hi = float(ps.table.v[0]), float(ps.table.v[-1])
    if any(np.any((np.asarray(x) < lo) | (np.asarray(x) > hi)) for x in v):
        warnings.warn(f"a drive takes a measured arm outside its PhaseTable's voltages ({lo:g} to {hi:g} V): the arm is read at "
                      "the table's end there (its phase, loss and charge held), and a series pair's split is solved on the held "
                      "charge; give a table that covers the bias and the drive's swing", PhaseTableRangeWarning,
                      stacklevel=stacklevel)


def _forward_check(ps: PhaseShifter, v: np.ndarray) -> None:
    if ps.law in ("abrupt", "graded") and np.any(ps.built_in_v + v < 0):
        raise ValueError(f"a drive takes a junction to {float(np.min(v)):.4g} V, past its built-in voltage forward "
                         f"(-{ps.built_in_v:.4g} V): forward bias is not modelled")


def depletion_coordinate(ps: PhaseShifter, v_junction) -> np.ndarray:
    """The law's coordinate q(V) = (Q(V) - Q(v_b)) / Q'(v_b), in volts: 0 at the bias, slope 1 there (module notes).

    Parameters
    ----------
    ps : PhaseShifter
    v_junction : array_like
        The junction's reverse voltage V, V.

    Returns
    -------
    numpy.ndarray

    Raises
    ------
    ValueError
        A phase shifter it cannot read, or a voltage past -V_bi (forward bias, not modelled).

    Warns
    -----
    PhaseTableRangeWarning
        A voltage outside a measured arm's table, read at the table's end.

    Examples
    --------
    >>> ps = PhaseShifter(2.5, 0.015, law="abrupt", built_in_v=0.9318)
    >>> np.round(depletion_coordinate(ps, [2.5, 3.0, 2.0]), 6).tolist()        # 0 at the bias, sublinear about it
    [0.0, 0.483005, -0.519673]
    """
    _check(ps)
    v = np.asarray(v_junction, dtype=float)
    _forward_check(ps, v)
    _table_range(ps, v)
    return _coordinate(ps, v)


def _coordinate(ps: PhaseShifter, v: np.ndarray) -> np.ndarray:
    """q(V) of a checked phase shifter, with no check of ``v``: a table held at its ends, the other laws at -V_bi."""
    vb = float(ps.bias_v)
    if ps.law == "linear":
        return v - vb
    if ps.law == "table":
        grid, _, _, charge = _table_fits(ps.table)
        return (charge(_held(v, grid)) - float(charge(vb))) / float(charge.derivative()(vb))
    e = 0.5 if ps.law == "abrupt" else 1.0 - float(ps.grading)
    sb = float(ps.built_in_v) + vb
    if ps.law == "abrupt":
        s = np.sqrt(sb)
        return 2.0 * s * (np.sqrt(np.maximum(float(ps.built_in_v) + v, 0.0)) - s)
    return (np.maximum(float(ps.built_in_v) + v, 0.0) ** e - sb ** e) / (e * sb ** (e - 1.0))


def _coordinate_slope(ps: PhaseShifter, v: np.ndarray) -> np.ndarray:
    """dq/dV at ``v``."""
    vb = float(ps.bias_v)
    if ps.law == "linear":
        return np.ones_like(v)
    if ps.law == "table":
        grid, _, _, charge = _table_fits(ps.table)
        return charge.derivative()(_held(v, grid)) / float(charge.derivative()(vb))
    e = 0.5 if ps.law == "abrupt" else 1.0 - float(ps.grading)
    sb = float(ps.built_in_v) + vb
    return (np.maximum(float(ps.built_in_v) + v, 1e-300) / sb) ** (e - 1.0)


def _phase_per_m(ps: PhaseShifter) -> float:
    """The arm's retardation per metre per volt of q at the bias: pi / V_pi L, or the table's slope there."""
    if ps.law == "table":
        _, phase, _, charge = _table_fits(ps.table)
        return float(phase.derivative()(float(ps.bias_v)))
    return float(np.pi / ps.v_pi_l_v_m)


def arm_phase_rad(ps: PhaseShifter, v_junction, length_m) -> np.ndarray:
    """One arm's phase retardation over ``length_m`` at the junction's reverse voltage, relative to the bias: Phi(V) = (pi L / V_pi
    L) q(V), or a table's phase (module notes).

    Parameters
    ----------
    ps : PhaseShifter
    v_junction : array_like
        V, V.
    length_m : float
        L.

    Returns
    -------
    numpy.ndarray
        Radians; 0 at the bias, rising with V. On the field it is a negative phase (module notes).

    Warns
    -----
    PhaseTableRangeWarning
        A voltage outside a measured arm's table, read at the table's end.

    Examples
    --------
    >>> ps = PhaseShifter(2.5, 0.015, law="linear")
    >>> round(float(arm_phase_rad(ps, 2.5 + 0.015 / 2.75e-3, 2.75e-3)), 12)      # V_pi L / L above the bias: pi
    3.14159265359
    """
    _check(ps)
    v = np.asarray(v_junction, dtype=float)
    _forward_check(ps, v)
    _table_range(ps, v)
    return _arm_phase(ps, v, length_m)


def _arm_phase(ps: PhaseShifter, v: np.ndarray, length_m) -> np.ndarray:
    if ps.law == "table":
        grid, phase, _, _ = _table_fits(ps.table)
        return float(length_m) * (phase(_held(v, grid)) - float(phase(float(ps.bias_v))))
    return float(length_m) * _phase_per_m(ps) * _coordinate(ps, v)


def arm_loss_db(ps: PhaseShifter, v_junction, length_m) -> np.ndarray:
    """One arm's optical loss over ``length_m`` at the junction's reverse voltage: L (alpha_b + alpha' q(V)), or a table's loss.

    Parameters
    ----------
    ps : PhaseShifter
    v_junction : array_like
    length_m : float

    Returns
    -------
    numpy.ndarray
        dB (power).

    Warns
    -----
    PhaseTableRangeWarning
        A voltage outside a measured arm's table, read at the table's end.

    Examples
    --------
    >>> ps = PhaseShifter(2.5, 0.015, 1300.0, -93.0, law="abrupt", built_in_v=0.9318)
    >>> np.round(arm_loss_db(ps, [2.5, 3.5], 2.75e-3), 4).tolist()             # 1.3 dB/mm at the bias, less with more depletion
    [3.575, 3.3356]
    """
    _check(ps)
    v = np.asarray(v_junction, dtype=float)
    _forward_check(ps, v)
    _table_range(ps, v)
    return _arm_loss(ps, v, length_m)


def _arm_loss(ps: PhaseShifter, v: np.ndarray, length_m) -> np.ndarray:
    if ps.law == "table":
        grid, _, loss, _ = _table_fits(ps.table)
        return float(length_m) * loss(_held(v, grid))
    return float(length_m) * (float(ps.loss_db_per_m) + float(ps.loss_slope_db_per_m_v) * _coordinate(ps, v))


def series_push_pull_split(ps: PhaseShifter, drive_v) -> tuple[np.ndarray, np.ndarray]:
    """The two junctions' reverse voltages under a drive across a series push-pull pair: V_a - V_b = v with their charges moving
    equally and oppositely, q(V_a) = -q(V_b) (module notes).

    The linear law splits the drive equally; the abrupt law by its closed form, sqrt(V_bi + V_a,b) = s +- v / (4 s) with
    s = sqrt(V_bi + v_b); the graded law by a Newton solve in u = (V_bi + V)^(1 - m), in which its charge is linear, kept between
    the junctions' -V_bi; a table by a Newton solve kept inside its bracket, V_a between v_b and v_b + v.

    Parameters
    ----------
    ps : PhaseShifter
    drive_v : array_like
        v, the voltage across the pair, any shape.

    Returns
    -------
    (numpy.ndarray, numpy.ndarray)
        V_a (the junction a positive drive reverse-biases more) and V_b, each of ``drive_v``'s shape.

    Raises
    ------
    ValueError
        A phase shifter it cannot read, or a drive that takes a junction past -V_bi (forward bias, not modelled).

    Warns
    -----
    PhaseTableRangeWarning
        A drive that takes a measured arm's junction outside its table: the split is solved on the charge held at the table's
        end, so it is not the split of the arm beyond its table.

    Examples
    --------
    >>> ps = PhaseShifter(2.5, 0.015, law="abrupt", built_in_v=0.9318)
    >>> va, vb = series_push_pull_split(ps, [0.9, 1.5])
    >>> np.round(va, 4).tolist(), np.round(vb, 4).tolist()            # both above the equal split by v^2 / (16 (V_bi + v_b))
    ([2.9648, 3.291], [2.0648, 1.791])
    """
    _check(ps)
    v = np.asarray(drive_v, dtype=float)
    vb = float(ps.bias_v)
    if ps.law == "linear":
        return vb + 0.5 * v, vb - 0.5 * v
    if ps.law == "abrupt":
        s = np.sqrt(float(ps.built_in_v) + vb)
        a, b = s + v / (4.0 * s), s - v / (4.0 * s)
        if np.any(np.minimum(a, b) < 0):
            raise ValueError(f"a drive of {float(np.max(np.abs(v))):.4g} V takes a junction past its built-in voltage forward: "
                             "forward bias is not modelled")
        return a * a - float(ps.built_in_v), b * b - float(ps.built_in_v)
    if ps.law == "graded":
        return _graded_split(ps, v)
    lo, hi = np.minimum(vb, vb + v), np.maximum(vb, vb + v)
    x = vb + 0.5 * v
    for _ in range(_SPLIT_ITERATIONS):
        f = _coordinate(ps, x) + _coordinate(ps, x - v)
        lo, hi = np.where(f < 0, x, lo), np.where(f > 0, x, hi)
        step = f / (_coordinate_slope(ps, x) + _coordinate_slope(ps, x - v))
        new = x - step
        new = np.where((new <= lo) | (new >= hi), 0.5 * (lo + hi), new)
        done = np.max(np.abs(new - x), initial=0.0) <= _SPLIT_TOL_V * max(1.0, abs(vb))
        x = new
        if done:
            break
    _table_range(ps, x, x - v)
    return x, x - v


def _graded_split(ps: PhaseShifter, v: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The graded law's split in u = (V_bi + V)^(1 - m), in which the charge is linear: u_a + u_b = 2 c with c = (V_bi + v_b)^(1 - m),
    and the drive is u_a^p - (2 c - u_a)^p = v with p = 1 / (1 - m) above 1, smooth and rising over u_a from 0 to 2 c. Its ends are
    the junctions at -V_bi, so a drive beyond (2 c)^p = 2^p (V_bi + v_b) is forward bias, for either sign (4 (V_bi + v_b) at
    m = 1/2, the abrupt law's)."""
    p = 1.0 / (1.0 - float(ps.grading))
    c = (float(ps.built_in_v) + float(ps.bias_v)) ** (1.0 / p)
    if np.any(np.abs(v) > (2.0 * c) ** p):
        raise ValueError(f"a drive of {float(np.max(np.abs(v))):.4g} V takes a junction past its built-in voltage forward: "
                         "forward bias is not modelled")
    lo, hi = np.zeros(v.shape), np.full(v.shape, 2.0 * c)
    u = np.full(v.shape, c)
    for _ in range(_SPLIT_ITERATIONS):
        f = u ** p - (2.0 * c - u) ** p - v
        lo, hi = np.where(f < 0, u, lo), np.where(f > 0, u, hi)
        new = u - f / (p * (u ** (p - 1.0) + (2.0 * c - u) ** (p - 1.0)))
        new = np.where((new < lo) | (new > hi), 0.5 * (lo + hi), new)
        done = np.max(np.abs(new - u), initial=0.0) <= _SPLIT_TOL_V * max(1.0, c)
        u = new
        if done:
            break
    return u ** p - float(ps.built_in_v), (2.0 * c - u) ** p - float(ps.built_in_v)


def phase_shifter_v_pi(ps: PhaseShifter, length_m) -> float:
    """The small-signal V_pi of a series push-pull pair of arms of length ``length_m`` at the bias: V_pi L / L, or pi over the
    table's phase slope there times L.

    Examples
    --------
    >>> round(phase_shifter_v_pi(PhaseShifter(2.5, 0.015, law="abrupt", built_in_v=0.9318), 2.75e-3), 4)
    5.4545
    """
    _check(ps)
    return float(np.pi / (_phase_per_m(ps) * float(length_m)))


def depletion_mach_zehnder_transmission(drive_v, ps: PhaseShifter, length_m, *, thermal_phase_rad=-np.pi / 2,
                                        insertion_loss_db=0.0, extinction_ratio_db=np.inf):
    """Complex field transmission t(v) of a series push-pull depletion Mach-Zehnder modulator (module notes).

    t(v) = 10^(-IL / 20) [w_2 a(V_a) exp(-j (Phi(V_a) + theta / 2)) + w_1 a(V_b) exp(-j (Phi(V_b) - theta / 2))], the junctions'
    voltages from :func:`series_push_pull_split`.

    Parameters
    ----------
    drive_v : array_like
        v, the voltage across the series pair (after the electrode's response), any shape.
    ps : PhaseShifter
        Each arm's phase shifter (the two alike).
    length_m : float
        L, each arm's phase shifter.
    thermal_phase_rad : float, default -pi / 2
        theta, the static retardation of arm a over arm b (a heater's): -pi / 2 the quadrature on the rising slope, +pi / 2 on the
        falling one.
    insertion_loss_db : float, default 0
        The modulator's passive loss (couplers, routing), beside the phase shifters' own.
    extinction_ratio_db : float, default inf
        From the couplers' imbalance, as at :func:`~linkelf.core.signal.optical.modulators.mach_zehnder_transmission`: the weaker
        weight on arm a (module notes: the other side is t(-v) at -theta).

    Returns
    -------
    numpy.ndarray
        Complex t, of ``drive_v``'s shape: E_out = t E_in.

    Raises
    ------
    ValueError
        A phase shifter it cannot read, a length not above 0, an extinction ratio not above 0, a drive into forward bias.

    Warns
    -----
    PhaseTableRangeWarning
        A drive that takes a measured arm's junction outside its table (:func:`series_push_pull_split`).

    Examples
    --------
    >>> ps = PhaseShifter(2.5, 0.015, law="abrupt", built_in_v=0.9318)
    >>> t = depletion_mach_zehnder_transmission([-2.7273, 0.0, 2.7273], ps, 2.75e-3)   # -V_pi / 2, the quadrature, +V_pi / 2
    >>> np.round(np.abs(t) ** 2, 4).tolist()
    [0.0, 0.5, 1.0]
    """
    if not 0 < float(length_m) < np.inf:
        raise ValueError("length_m must be finite and above 0")
    if not float(extinction_ratio_db) > 0:
        raise ValueError("extinction_ratio_db must be more than 0")
    va, vb = series_push_pull_split(ps, drive_v)
    g = 10.0 ** (-float(extinction_ratio_db) / 20.0)
    w1, w2 = 0.5 * (1.0 + g), 0.5 * (1.0 - g)
    half = 0.5 * float(thermal_phase_rad)
    arm_a = w2 * 10.0 ** (-_arm_loss(ps, va, length_m) / 20.0) * np.exp(-1j * (_arm_phase(ps, va, length_m) + half))
    arm_b = w1 * 10.0 ** (-_arm_loss(ps, vb, length_m) / 20.0) * np.exp(-1j * (_arm_phase(ps, vb, length_m) - half))
    return 10.0 ** (-float(insertion_loss_db) / 20.0) * (arm_a + arm_b)
