"""The differential termination mismatch of an electrical port by IEEE Std 802.3-2022 86A.5.3.2, which IEEE Std 802.3ck-2022
120G.3.1.3 (and 802.3-2022 120E.3.1.4) name for the chip-to-module outputs and inputs.

86A.5.3.2 defines the mismatch as the percentage difference between a differential port's two low-frequency impedances to common,
Z_p and Z_n: Equation (86A-10), 2 |Z_p - Z_n| / (Z_p + Z_n), in percent (:func:`termination_mismatch_pct`). It measures it with a
low-frequency tone applied to both pins at once through 50 ohm each (Figure 86A-6), the port's terminations Z_p and Z_n meeting at a
node joined to AC ground through Z_s: from the two currents and the port's differential impedance Z_diff, Equation (86A-11),
2 |I_p - I_n| / (I_p + I_n) (Z_diff + 100) / Z_diff, in percent, for a 100 ohm port (:func:`termination_mismatch_from_currents`).

The two agree, and Z_s takes no part in either: in Figure 86A-6 each pin's current is the same voltage (the tone less the node's)
over its own path, 50 ohm and its termination, so the node's voltage, and with it Z_s, divides out of the currents' ratio; the
ratio is |Z_p - Z_n| / (100 + Z_p + Z_n), and Equation (86A-11)'s factor with Z_diff = Z_p + Z_n turns it into Equation
(86A-10). :func:`tone_currents` solves the figure's circuit with Z_s (and an equal coupling impedance per pin) so that the agreement
is shown, not assumed.

Inputs that cannot apply are refused: an impedance that is not finite, a termination whose resistance is not positive, and
Equation (86A-11) where the currents' sum or Z_diff is zero. The mismatch is a property of the port's low-frequency terminations:
the engines model a port as balanced (one resistance per side), so a block's model cannot answer it; the values are the device's,
declared or measured (:func:`~linkelf.system.port_checks.check_termination_mismatch`).
"""

from __future__ import annotations

import math
from typing import NamedTuple

__all__ = ["TEST_SOURCE_OHM", "ToneCurrents", "termination_mismatch_pct", "differential_impedance", "tone_currents",
           "termination_mismatch_from_currents"]

#: each pin's series resistance from the test tone in Figure 86A-6, ohm (Equation (86A-11)'s 100 ohm is the two together)
TEST_SOURCE_OHM = 50.0


class ToneCurrents(NamedTuple):
    """The currents into the port's two pins in Figure 86A-6 (:func:`tone_currents`), complex, for a tone of 1 V unless given, and
    the voltage of the terminations' common node."""

    i_p: complex
    i_n: complex
    v_node: complex


def _termination(z, name):
    z = complex(z)
    if not (math.isfinite(z.real) and math.isfinite(z.imag)):
        raise ValueError(f"{name} is finite, not {z!r}")
    if not z.real > 0:
        raise ValueError(f"{name} is a termination with a positive resistance, not {z!r}")
    return z


def termination_mismatch_pct(z_p, z_n) -> float:
    """Equation (86A-10): 2 |Z_p - Z_n| / |Z_p + Z_n| in percent (the low-frequency impedances, normally real).

    Raises
    ------
    ValueError
        An impedance that is not finite or whose resistance is not positive.

    Examples
    --------
    >>> termination_mismatch_pct(50.0, 50.0), round(termination_mismatch_pct(55.0, 45.0), 12), termination_mismatch_pct(45.0, 55.0)
    (0.0, 20.0, 20.0)
    """
    zp, zn = _termination(z_p, "Z_p"), _termination(z_n, "Z_n")
    return float(200.0 * abs(zp - zn) / abs(zp + zn))


def differential_impedance(z_p, z_n) -> complex:
    """The port's differential impedance seen by a floating source across its pins: Z_p + Z_n (no current through Z_s).

    Examples
    --------
    >>> differential_impedance(51.0, 49.0)
    (100+0j)
    """
    return _termination(z_p, "Z_p") + _termination(z_n, "Z_n")


def tone_currents(z_p, z_n, z_s, *, v_tone=1.0, r_source_ohm=TEST_SOURCE_OHM, z_coupling=0.0) -> ToneCurrents:
    """The currents of Figure 86A-6: a tone of ``v_tone`` applied to both pins, each through ``r_source_ohm`` and a coupling
    impedance ``z_coupling`` (the figure's capacitor; 0 at a tone above its corner), into the terminations Z_p and Z_n, which meet at
    a node joined to AC ground through Z_s.

    The node's voltage is v_n = (I_p + I_n) Z_s with I_x = (v_tone - v_n) / (r + z_c + Z_x), so v_n = v_tone Z_s Y / (1 + Z_s Y),
    Y = 1 / (r + z_c + Z_p) + 1 / (r + z_c + Z_n).

    Raises
    ------
    ValueError
        As :func:`termination_mismatch_pct`; a Z_s or coupling impedance that is not finite, or a negative source resistance.

    Examples
    --------
    >>> c = tone_currents(55.0, 45.0, 10.0)
    >>> round(abs(c.i_p - c.i_n) / abs(c.i_p + c.i_n), 12), round(10 / 200, 12)
    (0.05, 0.05)
    """
    zp, zn = _termination(z_p, "Z_p"), _termination(z_n, "Z_n")
    zs, zc = complex(z_s), complex(z_coupling)
    if not all(math.isfinite(x) for x in (zs.real, zs.imag, zc.real, zc.imag)):
        raise ValueError(f"Z_s and the coupling impedance are finite, not {z_s!r}, {z_coupling!r}")
    r = float(r_source_ohm)
    if not r >= 0:
        raise ValueError(f"the source resistance is at least 0, not {r_source_ohm!r}")
    yp, yn = 1.0 / (r + zc + zp), 1.0 / (r + zc + zn)
    y = yp + yn
    v = complex(v_tone)
    vn = v * zs * y / (1.0 + zs * y)
    return ToneCurrents(complex((v - vn) * yp), complex((v - vn) * yn), complex(vn))


def termination_mismatch_from_currents(i_p, i_n, z_diff) -> float:
    """Equation (86A-11), for a 100 ohm port: 2 |I_p - I_n| / |I_p + I_n| (|Z_diff| + 100) / |Z_diff|, in percent.

    Raises
    ------
    ValueError
        Currents or Z_diff not finite; currents whose sum is zero; Z_diff zero.

    Examples
    --------
    Figure 86A-6 solved for Z_p = 55 ohm, Z_n = 45 ohm and any Z_s gives Equation (86A-10)'s 20 %:

    >>> c = tone_currents(55.0, 45.0, 1000.0)
    >>> round(termination_mismatch_from_currents(c.i_p, c.i_n, differential_impedance(55.0, 45.0)), 9)
    20.0
    """
    ip, i_n_, zd = complex(i_p), complex(i_n), complex(z_diff)
    if not all(math.isfinite(x) for x in (ip.real, ip.imag, i_n_.real, i_n_.imag, zd.real, zd.imag)):
        raise ValueError("the currents and Z_diff are finite")
    if abs(ip + i_n_) == 0:
        raise ValueError("the currents sum to zero: no tone reached the port")
    if abs(zd) == 0:
        raise ValueError("Z_diff is not zero")
    return float(200.0 * abs(ip - i_n_) / abs(ip + i_n_) * (abs(zd) + 100.0) / abs(zd))

