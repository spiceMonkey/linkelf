"""
A driver into a travelling-wave Mach-Zehnder through a package: the network, the walk-off and the eye
=====================================================================================================

The driver is a Thevenin :class:`~linkelf.blocks.network.TxPort` (50 ohm per leg) into a network section, a bond wire
(:func:`~linkelf.blocks.network.series_l`) and a short :class:`~linkelf.blocks.network.PackageNetwork`, that ends in the modulator's
electrical port: a :class:`~linkelf.blocks.optical.TravellingWaveElectrode`, a 3 mm line of 40 ohm with a skin loss of 0.8 dB/cm at
1 GHz, given to the :class:`~linkelf.blocks.optical.MachZehnder` as its ``input_port``. The section's one transfer function takes the
driver's waveform to the voltage at the port, with every reflection between the driver, the package and the line's input impedance;
the modulator then runs the electrode's own response, the voltage the light sees along the line, averaged
(:func:`~linkelf.core.signal.optical.electrodes.travelling_wave_eo_response`).

The left panel is the driver's waveform to the curve's voltage, the product of the two, relative to DC. With the light and the
microwave at the same speed and a matched termination, the line passes the port's voltage with its skin loss, and the rest is the
package (grey: the package into a flat 40 ohm load); a velocity mismatch (n_m 3.3 against n_o 3.9 for the light, a walk-off of 6 ps,
whose sinc alone would fall 3 dB at 74 GHz) takes more off the top; and a termination of 25 ohm on the 40 ohm line leaves a standing
wave whose ripple repeats every c / (2 n_m L), 15.1 GHz (the dotted lines mark its period). Normalized to DC, where the 25 ohm end
pulls the port down, the mismatched case rises above 0 dB. The dots are the time-domain engine's small-signal response for the
mismatched case, measured by cross-spectra from the transmitter's waveform to the modulator's output power: the engine runs the
section's FIR and the electrode's FIR as the closed forms say.

The right panel is the eye at the TIA's output, through the time-domain engine, for the walk-off case with the matched termination,
over 1 km of fiber.
"""

import matplotlib.pyplot as plt
import numpy as np
from scipy import signal

from linkelf.blocks import (Coupler, CwLaser, Link, MachZehnder, PackageNetwork, PamTransmitter, Photodetector, SingleModeFiber, Tia,
                            TravellingWaveElectrode, TxPort, network_section, series_l)
from linkelf.core.noise import declarations as NS
from linkelf.core.types import Stimulus, TimeBase
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.design import design_profile
from linkelf.system import configure
from linkelf.viz.eye import eye_density
from linkelf.viz.theme import PALETTE, REFERENCE_COLOR, style

tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
fs = 1 / tb.dt_s
engine = TimeDomainEngine()


def network():
    return [series_l("bond", 0.2e-9), PackageNetwork("pkg", 2.0, 90.0, [0.0, 1e-3, 1e-4], 0.006, c_pad_f=50e-15)]


def electrode(n_m, termination_ohm):
    return TravellingWaveElectrode("tw", length_m=3e-3, z_line_ohm=40.0, microwave_index=n_m, optical_group_index=3.9,
                                   loss_db_per_cm_sqrt_ghz=0.8, termination_ohm=termination_ohm)


def link_of(tw, *, amplitude_v, tail=()):
    laser = CwLaser("laser", tb, power_dbm=12.0, wavelength_nm=1311.0)
    return Link.chain(PamTransmitter("tx", tb, amplitude_v=amplitude_v), TxPort("drv", r_ohm=50.0), *network(),
                      MachZehnder("mzm", tb, v_pi_v=2.5, insertion_loss_db=5.0, input_port=tw), *tail,
                      feeds={"mzm.carrier": [laser, Coupler("cpl", loss_db=1.5)]})


cases = {"no walk-off, matched": electrode(3.9, 40.0), "walk-off, matched": electrode(3.3, 40.0),
         "walk-off, 25 ohm end": electrode(3.3, 25.0)}
f = np.linspace(0.05e9, 80e9, 400)
curves = {}
for name, tw in cases.items():
    h = network_section(network(), TxPort("drv", r_ohm=50.0), tw, f).h * tw.response(f)
    curves[name] = h / abs(h[0])
flat = TravellingWaveElectrode("flat", length_m=1e-6, z_line_ohm=40.0, microwave_index=3.9, optical_group_index=3.9)
package_only = network_section(network(), TxPort("drv", r_ohm=50.0), flat, f).h
package_only = package_only / abs(package_only[0])

# the engine's small-signal response, mismatched case: a 1 % drive at the quadrature, detected power against the waveform
tw = cases["walk-off, 25 ohm end"]
run = engine.run(configure(link_of(tw, amplitude_v=0.02), design_profile("o7", values={"n_levels": 4})), Stimulus("random"),
                 1 << 15, seed=2, record=("tx", "mzm"))
x = run.values["outputs"]["tx"][1]
p = np.abs(run.values["outputs"]["mzm"][1]) ** 2
fe, sxy = signal.csd(x, p, fs, nperseg=8192)
_, sxx = signal.welch(x, fs, nperseg=8192)
measured = sxy / sxx
keep = (fe > 1e9) & (fe < 80e9)
measured = measured / np.interp(1e9, fe, np.abs(measured))
period = tw.round_trip_hz
fir = tw.electrical_filter(tb, "fir")
print(f"walk-off 3 dB, matched and lossless: {tw.walk_off_bandwidth_hz / 1e9:.1f} GHz; round trip {period / 1e9:.2f} GHz; "
      f"the electrode's FIR {fir.taps.size} taps, starting {fir.delay_samples} samples early")
model = np.interp(fe[keep], f, np.abs(curves["walk-off, 25 ohm end"]))
print(f"engine against the closed forms, 1 to 80 GHz: largest difference {np.max(np.abs(np.abs(measured[keep]) - model)):.3f} "
      "(estimation and the section FIR's tail)")

# ------------------------------------------------------------------ the eye through 1 km
tia = Tia("tia", tb, z_t_ohm=1e3, bandwidth_hz=40e9, noise_a_per_rthz=12e-12)
eye_link = link_of(cases["walk-off, matched"], amplitude_v=0.45,
                   tail=(SingleModeFiber("smf", tb, length_m=1e3, attenuation_db_per_km=0.35),
                         Photodetector("pd", tb, responsivity_a_per_w=0.8, bandwidth_hz=45e9, dark_current_a=1e-8), tia))
conf = configure(eye_link, design_profile("o7", values={"n_levels": 4}), noise=NS.NoiseSet(blocks=(tia.block_noise(),)),
                 noise_options={"transfers": {tia.name: tia.transfer}})
eye = engine.run(conf, Stimulus("PRBS13Q"), 6000, seed=1)
v = eye.values["outputs"][conf.link.through[-1]][1][2000 * tb.samples_per_ui:]
m = tb.samples_per_ui


def spread(phase):
    return sum(np.var(g) for g in np.array_split(np.sort(v[phase::m]), 4))


centre = min(range(m), key=spread)
t_ui = ((np.arange(v.size) - centre) / m + 1.0) % 2.0 - 1.0

with style():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.8, 3.9), gridspec_kw={"width_ratios": [1.3, 1.0]})
    a1.plot(f / 1e9, 20 * np.log10(np.abs(package_only)), color=REFERENCE_COLOR, lw=3.0, alpha=0.6, label="the package alone")
    for i, (name, h) in enumerate(curves.items()):
        a1.plot(f / 1e9, 20 * np.log10(np.abs(h)), color=PALETTE[i], lw=1.3, label=name)
    a1.plot(fe[keep][::3] / 1e9, 20 * np.log10(np.abs(measured[keep][::3])), "o", ms=2.5, color=PALETTE[2], label="engine, 25 ohm end")
    for k in range(1, 6):
        a1.axvline(k * period / 1e9, color=PALETTE[2], ls=":", lw=0.8)
    a1.set_xlim(0, 80)
    a1.set_ylim(-7, 4)
    a1.set_xlabel("Frequency (GHz)")
    a1.set_ylabel("Driver's waveform to the curve's voltage (dB)")
    a1.set_title("3 mm travelling-wave electrode behind a package")
    a1.legend(loc="lower left", fontsize=7)
    eye_density(a2, t_ui, v, bins=(2 * m, 240), range=((-1.0 - 0.5 / m, 1.0 - 0.5 / m), (v.min(), v.max())), cmap="Blues", alpha=0.9,
                unit="V")
    a2.set_title("PAM4, 53.125 GBd, 1 km at 1311 nm")
    fig.tight_layout()
    plt.show()
