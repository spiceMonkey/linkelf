"""
Dispersion fading of a detected field, and a Mach-Zehnder curve
===============================================================

A CW field carries a small intensity modulation on every frequency of the record, put on by an
electro-absorption curve with chirp factor alpha (:func:`linkelf.core.signal.optical.modulators.electro_absorption_field`).
It goes through 10 km of standard single-mode fiber at 1271 nm, an O-band CWDM edge lane, whose dispersion
comes from the usual fit with lambda_0 = 1312 nm and S_0 = 0.092 ps/nm^2/km
(:func:`linkelf.core.signal.optical.fiber.smf_dispersion_ps_per_nm_km`, not a standard's
worst case). :func:`linkelf.core.signal.optical.fiber.apply_fiber` disperses the field and a photodiode squares it
(:func:`linkelf.core.signal.optical.photodetector.photocurrent_a`). The detected response, output over input modulation,
fades to notches. The closed form cos(theta) - alpha sin(theta)
(:func:`linkelf.core.signal.optical.fiber.dispersion_intensity_response`) is drawn as the wide grey band under it, and the
notches it predicts as dotted lines (:func:`linkelf.core.signal.optical.fiber.dispersion_notch_frequencies_hz`). Below
lambda_0 the dispersion is normal (D < 0), so a positive alpha moves the notches up.

The second panel is the power transmission of a push-pull Mach-Zehnder against its drive
(:func:`linkelf.core.signal.optical.modulators.mach_zehnder_transmission`): balanced, and with a 20 dB extinction ratio
from an arm imbalance, with the quadrature point marked.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.signal.optical.fiber import (apply_fiber, dispersion_intensity_response,
                                               dispersion_notch_frequencies_hz, smf_dispersion_ps_per_nm_km,
                                               smf_dispersion_slope_ps_per_nm2_km)
from linkelf.core.signal.optical.modulators import electro_absorption_field, mach_zehnder_transmission
from linkelf.core.signal.optical.field import field_frequencies_hz
from linkelf.core.signal.optical.photodetector import photocurrent_a
from linkelf.viz.theme import PALETTE, REFERENCE_COLOR, style

lam, length = 1271e-9, 10e3
d = float(smf_dispersion_ps_per_nm_km(lam, 1312e-9, 0.092))
s = float(smf_dispersion_slope_ps_per_nm2_km(lam, 1312e-9, 0.092))
print(f"D = {d:.3f} ps/nm/km, S = {s:.4f} ps/nm^2/km at {lam * 1e9:.0f} nm")

n, fs, m = 4096, 256e9, 1e-6
x = np.random.default_rng(1).standard_normal(n)
x -= x.mean()
f = field_frequencies_hz(n, fs)
band = (f > 0) & (f <= 120e9)
fb = f[band]


def detected_response(alpha):
    """Detected modulation over transmitted modulation, each relative to its average, on every bin."""
    e_in = electro_absorption_field(np.sqrt(1e-3), m * x, lambda v: 0.5 * np.exp(v), chirp_alpha=alpha)
    e_out = apply_fiber(e_in, fs, length, lam, dispersion_ps_per_nm_km=d, slope_ps_per_nm2_km=s,
                        attenuation_db_per_km=0.4)
    p_in, i_out = np.abs(e_in) ** 2, photocurrent_a(e_out, 0.8)
    return (np.fft.fft(i_out) / i_out.mean() / (np.fft.fft(p_in) / p_in.mean()))[band]


def zero_crossings(h):
    """Where the real part changes sign, by linear interpolation between bins."""
    r = h.real
    k = np.nonzero(np.sign(r[:-1]) != np.sign(r[1:]))[0]
    return fb[k] - r[k] * (fb[k + 1] - fb[k]) / (r[k + 1] - r[k])


def db(h):
    return 20 * np.log10(np.maximum(np.abs(h), 1e-2))


alphas = (0.0, 1.0)
results = {}
for alpha in alphas:
    sim = detected_response(alpha)
    ana = dispersion_intensity_response(fb, length, lam, dispersion_ps_per_nm_km=d, chirp_alpha=alpha,
                                        slope_ps_per_nm2_km=s)
    notches = dispersion_notch_frequencies_hz(2, length, lam, dispersion_ps_per_nm_km=d, chirp_alpha=alpha)
    found = zero_crossings(sim)[:2]
    results[alpha] = (sim, ana, notches)
    print(f"alpha = {alpha:+.1f}: worst |simulated - closed form| = {np.max(np.abs(sim - ana)):.1e}; notches "
          + ", ".join(f"{a / 1e9:.2f} GHz (closed form {b / 1e9:.2f})" for a, b in zip(found, notches)))

v_pi = 2.0
v = np.linspace(0.0, 2.0 * v_pi, 401)
with style():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.0, 3.6), gridspec_kw={"width_ratios": [1.6, 1.0]})
    for k, alpha in enumerate(alphas):
        sim, ana, notches = results[alpha]
        a1.plot(fb / 1e9, db(ana), color=REFERENCE_COLOR, lw=4.0, alpha=0.75, zorder=2,
                label="closed form" if k == 0 else None)
        a1.plot(fb / 1e9, db(sim), color=PALETTE[k], lw=1.3, zorder=3, label=f"simulated, alpha = {alpha:+.0f}")
        for fn in notches:
            a1.axvline(fn / 1e9, color=PALETTE[k], ls=":", lw=1.0)
    a1.set_xlim(0, 120)
    a1.set_ylim(-40, 8)
    a1.set_xlabel("Modulation frequency (GHz)")
    a1.set_ylabel("Detected response (dB)")
    a1.set_title(f"1271 nm, 10 km, D = {d:.2f} ps/nm/km")
    a1.legend(loc="lower left")

    for k, (label, er) in enumerate((("balanced", np.inf), ("ER 20 dB", 20.0))):
        t = mach_zehnder_transmission(v, v_pi, 0.0, extinction_ratio_db=er)
        a2.plot(v / v_pi, 10 * np.log10(np.maximum(np.abs(t) ** 2, 1e-4)), color=PALETTE[k], lw=1.5, label=label)
    q = np.abs(mach_zehnder_transmission(v_pi / 2, v_pi, 0.0)) ** 2
    a2.plot([0.5], [10 * np.log10(q)], "o", ms=8, color=PALETTE[0], mec="white", mew=2, zorder=5)
    a2.annotate("quadrature", (0.5, 10 * np.log10(q)), xytext=(8, 6), textcoords="offset points", fontsize=8.5)
    a2.set_xlabel("Drive + bias (V / V_pi)")
    a2.set_ylabel("Power transmission (dB)")
    a2.set_ylim(-35, 3)
    a2.set_title("Push-pull Mach-Zehnder")
    a2.legend(loc="lower left")
    fig.tight_layout()
    plt.show()
