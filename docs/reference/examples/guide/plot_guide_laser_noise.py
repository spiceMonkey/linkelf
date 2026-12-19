"""
A laser's noise as a number or a spectrum
=========================================

The guide's laser-noise page (:doc:`/guide/laser_noise`) in one run. Two lasers at 1310 nm on the grid of a 53.125 GBd link at 32
samples per UI: one given numbers (a flat RIN of -145 dB/Hz and a 2 MHz linewidth), one given spectra
(:mod:`linkelf.profiles.laser_noise`'s illustrative DFB: a RIN with a relaxation-oscillation peak at 15 GHz, a
:class:`~linkelf.core.noise.optical.laser.RinProfile`, and a frequency noise with the same peak and flicker below 1 MHz, a
:class:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile` on the optical carrier). Each field is drawn, and its RIN and its
frequency noise are read back from it against what was given. Then a RIN table that ends inside the run's band, and a design
profile given the spectra's name in place of its numbers.

Every number is illustrative: the DFB's spectra are a stated form at assumed values, cited in their data file.
"""

import warnings

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import CwLaser
from linkelf.core.noise.optical.laser import RinProfile, RinTableRangeWarning, rin_density_per_hz, rin_variance
from linkelf.core.noise.phase_noise import PhaseNoiseProfile
from linkelf.core.noise.streams import psd_estimate
from linkelf.core.signal.optical.laser import cw_laser_read
from linkelf.core.types import TimeBase
from linkelf.profiles.laser_noise import laser_phase_noise, rin_profile
from linkelf.profiles.pam4_pluggable import pam4_pluggable_profile
from linkelf.system import build_link

tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)
fs = 1 / tb.dt_s                                         # 1.7 THz

# %%
# Numbers and spectra. A number is a flat RIN in dB/Hz and a linewidth in Hz; a spectrum is a RIN profile (dB/Hz against
# frequency, straight in dB against log frequency between its points) and a phase-noise profile on the carrier, built here from
# the named DFB's frequency noise in Hz^2/Hz. ``PhaseNoiseProfile.from_linewidth`` turns a linewidth into the same kind of
# profile: L(f) = (Delta_nu / pi) / (2 f^2), -68.0 dBc/Hz at 1 MHz for 1 MHz.

numbers = CwLaser("numbers", tb, power_dbm=3.0, wavelength_nm=1310.0, rin_db_per_hz=-145.0, linewidth_hz=2e6)
spectra = CwLaser("spectra", tb, power_dbm=3.0, wavelength_nm=1310.0, rin_db_per_hz=rin_profile("dfb_1310_ro15ghz"),
                  phase_noise=laser_phase_noise("dfb_1310_ro15ghz"), phase_noise_f_min_hz=1e3)
r = spectra.rin_db_per_hz
print(f"RIN peak {float(r.rin_db(15e9)):.1f} dB/Hz at 15 GHz over {float(r.rin_db(1e6)):.1f} dB/Hz at 1 MHz")
for band in ((0.0, 50e9), (0.0, fs / 2)):
    print(f"integrated RIN {band[0] / 1e9:.0f} to {band[1] / 1e9:.0f} GHz: spectrum {r.integrated_db(*band):.1f} dB, "
          f"-145 dB/Hz flat {10 * np.log10(10 ** -14.5 * (band[1] - band[0])):.1f} dB")
print(f"L(1 MHz) of a 1 MHz linewidth: {float(PhaseNoiseProfile.from_linewidth(1e6, 228.85e12).l_dbc_hz(1e6)):.2f} dBc/Hz")

# %%
# Each laser's field, drawn as a run draws it, and its noise read back: the RIN from the power, the frequency noise from the
# phase's steps, delta_nu = (phi[k] - phi[k - 1]) fs / (2 pi). The profile's frequency noise is drawn from 1 kHz
# (``phase_noise_f_min_hz``; by default fs / 2^24, 101 kHz, which would leave out 18 % of the phase's change over the line's
# 46 ns coherence delay, and the laser would warn) to fs / 2 and summed into the phase; a linewidth draws the Wiener phase.

n, seg = 1 << 20, 1 << 13
read = {}
for laser in (numbers, spectra):
    e, _ = cw_laser_read(laser.init_state(tb, np.random.default_rng(1)), n)
    p = np.abs(e) ** 2
    f, rin = psd_estimate(p / p.mean() - 1.0, fs, seg)
    _, fm = psd_estimate(np.angle(e[1:] * np.conj(e[:-1])) * fs / (2 * np.pi), fs, seg)
    read[laser.name] = (f, rin, fm)
    print(f"{laser.name}: variance of n {np.var(p / p.mean() - 1):.3e}, given {rin_variance(laser.rin_db_per_hz, fs):.3e}")

# %%
# A table that ends inside the run's band is held flat at its last level up to fs / 2: the laser warns, with the share of the
# RIN's variance that comes from that held part.

short = RinProfile.from_points([(1e9, -155.0), (15e9, -140.0), (50e9, -160.0)])
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always", RinTableRangeWarning)
    CwLaser("short", tb, rin_db_per_hz=short).init_state(tb, np.random.default_rng(0))
print(caught[0].category.__name__, ":", caught[0].message)

# %%
# A design profile's RIN and linewidth take a number or a spectrum's name: the 100G pluggable's EML given the DFB's spectra.

tx = build_link(pam4_pluggable_profile(eml_rin_db_per_hz="dfb_1310_ro15ghz", eml_linewidth_hz="dfb_1310_ro15ghz"), part="transmitter")
eml = tx.blocks["eml"]
print(f"EML: RIN {type(eml.rin_db_per_hz).__name__}, linewidth {eml.linewidth_hz}, phase noise on "
      f"{eml.phase_noise.carrier_hz / 1e12:.2f} THz ({eml.wavelength_nm} nm)")

# %%
# What was given, and what each field shows. Below 1 kHz the profile's frequency noise is not drawn (a carrier offset a run of
# fs / f_min samples cannot tell from a fixed one); the readings here start at 0.2 GHz, the Welch bins' width.

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4.2))
fg = np.geomspace(2e8, fs / 2, 600)
for laser, color in ((numbers, "#2a78d6"), (spectra, "#eb6834")):
    f, rin, fm = read[laser.name]
    k = f > 1.5e8
    ax1.semilogx(f[k], 10 * np.log10(rin[k]), color=color, alpha=0.35, linewidth=0.8)
    ax1.semilogx(fg, 10 * np.log10(rin_density_per_hz(laser.rin_db_per_hz, fg)), color=color, linewidth=1.8,
                 label=f"{laser.name}: given")
    ax2.loglog(f[k], fm[k], color=color, alpha=0.35, linewidth=0.8)
    given = np.full(fg.shape, laser.linewidth_hz / np.pi) if laser.phase_noise is None else laser.phase_noise.frequency_noise(fg)
    ax2.loglog(fg, given, color=color, linewidth=1.8, label=f"{laser.name}: given")
ax1.set(xlabel="frequency (Hz)", ylabel="RIN (dB/Hz)", title="RIN, given and read from the power", ylim=(-190, -130))
ax2.set(xlabel="frequency (Hz)", ylabel="frequency noise (Hz²/Hz)", title="Frequency noise, given and read from the phase")
for ax in (ax1, ax2):
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
fig.tight_layout()
plt.show()
