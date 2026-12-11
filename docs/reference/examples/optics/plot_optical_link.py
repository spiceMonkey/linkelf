"""
An optical link through the time-domain engine: the eye, and the dispersion notch
=================================================================================

The external-laser architecture, run by :class:`~linkelf.engines.timedomain.engine.TimeDomainEngine`:
a PAM4 transmitter at 53.125 GBd drives a push-pull :class:`~linkelf.blocks.optical.MachZehnder` at its quadrature, whose
carrier comes from a side chain, a :class:`~linkelf.blocks.optical.CwLaser` at 1271 nm with a 1 MHz linewidth and
-150 dB/Hz of RIN, then a :class:`~linkelf.blocks.optical.Coupler` (:meth:`Link.add_feed <linkelf.blocks.link.Link.add_feed>`).
The field goes through 2 km of :class:`~linkelf.blocks.optical.SingleModeFiber` into a
:class:`~linkelf.blocks.optical.Photodetector` with shot noise, and its current into a :class:`~linkelf.blocks.analog.Tia`
whose input noise is placed by :func:`~linkelf.system.config.configure`. The left panel is the eye at the TIA's
output. The Mach-Zehnder's cosine curve squeezes the outer levels together.

The right panel measures the dispersion notch through the engine: a 3 % NRZ modulation at 106.25 GBd, through 10 km and
through none, the detected current's response to the drive estimated by cross-spectra, and their ratio. Its first notch
falls where :func:`~linkelf.core.signal.optical.fiber.dispersion_notch_frequencies_hz` puts it, and its shape follows
:func:`~linkelf.core.signal.optical.fiber.dispersion_intensity_response` (the wide grey band). A single-drive Mach-Zehnder, with chirp
factor -1 at its quadrature, moves the notch down: below the zero-dispersion wavelength D < 0, so a negative alpha lowers it.
"""

import matplotlib.pyplot as plt
import numpy as np
from scipy import signal

from linkelf.blocks import Coupler, CwLaser, Link, MachZehnder, PamTransmitter, Photodetector, SingleModeFiber, Tia
from linkelf.core.noise import declarations as NS
from linkelf.core.signal.optical.fiber import dispersion_intensity_response, dispersion_notch_frequencies_hz
from linkelf.core.types import Stimulus, TimeBase
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.design import design_profile
from linkelf.system import configure
from linkelf.viz.eye import eye_density
from linkelf.viz.theme import PALETTE, REFERENCE_COLOR, style

LAM = 1271e-9
engine = TimeDomainEngine()

# ------------------------------------------------------------------ the eye: PAM4 through 2 km
tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
tia = Tia("tia", tb, z_t_ohm=1e3, bandwidth_hz=35e9, noise_a_per_rthz=15e-12)
link = Link.chain(PamTransmitter("tx", tb, n_levels=4, amplitude_v=0.6),
                  MachZehnder("mzm", tb, v_pi_v=2.0, insertion_loss_db=4.0, bandwidth_hz=45e9),
                  SingleModeFiber("smf", tb, length_m=2e3, attenuation_db_per_km=0.35),
                  Photodetector("pd", tb, responsivity_a_per_w=0.8, bandwidth_hz=40e9, dark_current_a=1e-8), tia,
                  feeds={"mzm.carrier": [CwLaser("laser", tb, power_dbm=13.0, wavelength_nm=LAM * 1e9, linewidth_hz=1e6,
                                                 rin_db_per_hz=-150.0), Coupler("cpl", loss_db=1.5)]})
conf = configure(link, design_profile("eml-free", values={"n_levels": 4}), noise=NS.NoiseSet(blocks=(tia.block_noise(),)),
                 noise_options={"transfers": {tia.name: tia.transfer}})
run = engine.run(conf, Stimulus("PRBS13Q"), 6000, seed=1, record=("laser", "pd"))
start, v = run.values["outputs"][conf.link.through[-1]]             # the TIA's output with its noise, placed after it
m = tb.samples_per_ui
v = v[2000 * m:]                                                   # past the start-up
k = np.arange(v.size)


def spread(p):
    """How far the samples at phase ``p`` stray from their own level: sorted into four equal groups, one per level."""
    return sum(np.var(g) for g in np.array_split(np.sort(v[p::m]), 4))


centre = min(range(m), key=spread)                                 # the eye's centre: where the four levels are cleanest
t_ui = ((k - centre) / m + 1.0) % 2.0 - 1.0                        # two UI, one bin per sample
p_laser = np.mean(np.abs(run.values["outputs"]["laser"][1]) ** 2)
print(f"laser {10 * np.log10(p_laser / 1e-3):.2f} dBm, mean photocurrent {np.mean(run.values['outputs']['pd'][1]) * 1e3:.3f} mA, "
      f"the fiber's FIR {conf.link.blocks['smf'].n_taps_at(LAM)} taps; {conf.record.changes[0]}")


# ------------------------------------------------------------------ the notch: a small modulation through 10 km
def response(length_m, drive):
    tb2 = TimeBase(ui_s=1 / 106.25e9, samples_per_ui=4)
    small = Link.chain(PamTransmitter("tx", tb2, n_levels=2, amplitude_v=0.02), MachZehnder("mzm", tb2, v_pi_v=2.0, drive=drive),
                       SingleModeFiber("smf", tb2, length_m=length_m), Photodetector("pd", tb2, shot_noise=False),
                       feeds={"mzm.carrier": [CwLaser("laser", tb2, power_dbm=10.0, wavelength_nm=LAM * 1e9)]})
    r = engine.run(configure(small, design_profile("small", values={"n_levels": 2})), Stimulus("random"), 1 << 15, seed=2,
                   record=("tx",))
    fs = 1 / tb2.dt_s
    f, sxy = signal.csd(r.values["outputs"]["tx"][1], r.values["outputs"]["pd"][1], fs, nperseg=4096)
    _, sxx = signal.welch(r.values["outputs"]["tx"][1], fs, nperseg=4096)
    return f, sxy / sxx


d = SingleModeFiber("smf", tb).dispersion_at(LAM)[0]
notch = {}
with style():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.6, 3.8), gridspec_kw={"width_ratios": [1.0, 1.25]})
    eye_density(a1, t_ui, v, bins=(2 * m, 240), range=((-1.0 - 0.5 / m, 1.0 - 0.5 / m), (v.min(), v.max())), cmap="Blues",
                alpha=0.9, unit="V")
    a1.set_title("PAM4, 53.125 GBd, MZM, 2 km at 1271 nm")
    for i, (drive, alpha) in enumerate((("push-pull", 0.0), ("single", -1.0))):
        f, far = response(10e3, drive)
        _, through = response(0.0, drive)
        band = (f > 1e9) & (f < 80e9)
        fb, ratio = f[band], np.abs(far / through)[band]
        model = np.abs(dispersion_intensity_response(fb, 10e3, LAM, dispersion_ps_per_nm_km=d, chirp_alpha=alpha))
        want = float(dispersion_notch_frequencies_hz(1, 10e3, LAM, dispersion_ps_per_nm_km=d, chirp_alpha=alpha)[0])
        near = (fb > 0.6 * want) & (fb < 1.4 * want)
        notch[drive] = (fb[near][np.argmin(ratio[near])], want)
        a2.plot(fb / 1e9, 20 * np.log10(np.maximum(model, 1e-2)), color=REFERENCE_COLOR, lw=4.0, alpha=0.75, zorder=2,
                label="closed form" if i == 0 else None)
        a2.plot(fb / 1e9, 20 * np.log10(np.maximum(ratio, 1e-2)), color=PALETTE[i], lw=1.2, zorder=3,
                label=f"engine, {drive} (alpha {alpha:+.0f})")
        a2.axvline(want / 1e9, color=PALETTE[i], ls=":", lw=1.0)
    a2.set_xlim(0, 80)
    a2.set_ylim(-40, 6)
    a2.set_xlabel("Modulation frequency (GHz)")
    a2.set_ylabel("Detected response, 10 km over 0 km (dB)")
    a2.set_title(f"1271 nm, 10 km, D = {d:.2f} ps/nm/km")
    a2.legend(loc="lower left")
    fig.tight_layout()
    plt.show()

for drive, (got, want) in notch.items():
    print(f"{drive}: notch measured at {got / 1e9:.2f} GHz, closed form {want / 1e9:.2f} GHz")
