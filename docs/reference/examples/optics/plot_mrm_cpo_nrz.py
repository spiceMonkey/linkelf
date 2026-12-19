"""
The micro-ring co-packaged NRZ link: its ring's operating point and its transmitter's TDEC
==========================================================================================

The micro-ring co-packaged NRZ reference design (:func:`~linkelf.profiles.mrm_cpo_nrz.mrm_cpo_nrz_profile`), one lane of an OCI-type
co-packaged optical interface: NRZ at 53.125 GBd, an external laser source at 1310.28 nm shared by four lanes, a micro-ring modulator
driven at 2 Vpp from a CMOS driver through a 2.5D interposer, 500 m of single-mode fiber, a drop ring that takes the lane out of its
group of four wavelengths, a photodiode and a TIA, a CTLE, a slicer and a digital bang-bang clock recovery. The group's other three
lanes are built too, each its own laser, ring and transmitter, and reach the photodiode through the drop ring's leak.

The ring's curve and the photodiode's square law are not linear, so the link runs in the time-domain engine and the statistical
engine refuses it. The link's bit error ratio, sensitivity and power margin are counted by
:func:`~linkelf.system.link_analysis.optical_sensitivity` (some minutes); this example shows what builds in seconds.

Left: the ring's through transmission against the laser's frequency less the resonance's at the drive's two levels, the junction
at 0 V and at 2 V of reverse bias, and where the laser sits (the dots): more reverse bias moves the resonance away from the laser,
so the symbol 1 passes more light. Right: the transmitter's eye at TP2 through the OCI's reference receiver
(a fourth-order Bessel-Thomson response at 26.5625 GHz), from one period of PRBS13, and its TDEC by the OCI's method.
"""

import dataclasses

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.analysis.optical.tdec import tdec
from linkelf.core.analysis.optical.tdecq import capture
from linkelf.core.operators.filters import bessel_thomson_3db_zpk
from linkelf.core.signal.optical.field import SPEED_OF_LIGHT_M_S
from linkelf.core.types import Stimulus
from linkelf.blocks import Photodetector, RationalFilter, Tia
from linkelf.engines.statistical import StatisticalEngine
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.mrm_cpo_nrz import mrm_cpo_nrz_profile
from linkelf.profiles.tdec import tdec_method, tdec_profile
from linkelf.system import build_link, configure
from linkelf.viz.theme import PALETTE, REFERENCE_COLOR, style

profile = mrm_cpo_nrz_profile()
link = build_link(profile)
print("through:", " > ".join(link.through))
print("neighbours:", ", ".join(f"{a.name} joins before {a.join_before}" for a in link.aggressors))
ring = link.blocks["ring"]
carrier = SPEED_OF_LIGHT_M_S / (float(profile.value("els_wavelength_nm")) * 1e-9)
fig_ring = ring.figures(carrier)
print(f"ring: Q_L {ring.q_loaded:g}, linewidth {fig_ring.linewidth_hz / 1e9:.1f} GHz, extinction {fig_ring.extinction_ratio_db:.2f} "
      f"dB; at the bias the resonance {-ring.detuning_at(0.0) / 1e9:.1f} GHz below the laser's frequency (red of it)")
t = np.abs(ring.steady_transmission(np.array([-1.0, 1.0]), carrier_hz=carrier)) ** 2
print(f"levels: transmission {t[0]:.4f} and {t[1]:.4f}, extinction {10 * np.log10(t[1] / t[0]):.2f} dB")
try:
    StatisticalEngine().run(configure(link, profile))
except NotImplementedError as refused:
    print("statistical engine:", str(refused)[:120], "...")

# %%
# The transmitter alone to TP2, on the profile's TDEC grid of 64 samples per UI, then the OCI's reference receiver: an O/E of
# 1 A/W into 1 ohm and the fourth-order Bessel-Thomson response.
oci = tdec_profile("OCI-1.0-200G-NRZ")
tx = build_link(profile, part="transmitter")
tb = tx.blocks["tx"].timebase
m = tb.samples_per_ui
ref = [Photodetector("ref_pd", tb, responsivity_a_per_w=1.0, shot_noise=False), Tia("ref_oe", tb, z_t_ohm=1.0),
       RationalFilter("ref_bt4", bessel_thomson_3db_zpk(float(oci.value("receiver_bt4_ghz")) * 1e9, 4), tb)]
scope = dataclasses.replace(tx, blocks={**tx.blocks, **{b.name: b for b in ref}}, through=(*tx.through, *(b.name for b in ref)))
n = 8191
r = TimeDomainEngine().run(configure(scope), Stimulus("PRBS13"), 2 * n, record=("ref_bt4",), seed=0, skip_ui=0)
x0, y = r.values["outputs"]["ref_bt4"]
k0 = -(-(int(x0) + n * m) // (n * m)) * n                      # the first whole period after one that settles the run
y = np.asarray(y, dtype=float)[k0 * m - int(x0): (k0 + n) * m - int(x0)]
bits = np.asarray(r.values["symbols"], dtype=int)[k0: k0 + n]
c = capture(y, m, bits)
res = tdec(c, tdec_method(oci))
oma = float(res.oma)
print(f"TP2: TDEC {res.tdec_db:.2f} dB on PRBS13 (the OCI's limit {3.4:g} dB on SSPR), OMA {10 * np.log10(oma * 1e3):.2f} dBm, "
      f"average {10 * np.log10(float(res.p_ave) * 1e3):.2f} dBm")

# %%
# The plots.
offsets = np.linspace(-120e9, 60e9, 721)
with style():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10, 4.0))
    for v, colour, label in ((-1.0, PALETTE[0], "symbol 0 (0 V)"), (1.0, PALETTE[1], "symbol 1 (2 V reverse)")):
        d0 = float(ring.detuning_at(v))
        curve = [float(np.abs(dataclasses.replace(ring, detuning_hz=ring.detuning_hz - d0 + x).steady_transmission(
            np.array([v]), carrier_hz=carrier)[0]) ** 2) for x in offsets]
        ax.plot(-offsets / 1e9, curve, color=colour, label=label)
        ax.plot([-d0 / 1e9], [float(np.abs(ring.steady_transmission(np.array([v]), carrier_hz=carrier)[0]) ** 2)], "o", color=colour)
    ax.set_xlabel("laser frequency less the resonance's at the drive, GHz")
    ax.set_ylabel("through transmission")
    ax.legend(loc="lower right")
    span = np.arange(2 * m) / m - 0.5
    rolled = np.roll(c.waveform, -(c.offset - m // 2))            # sample 0 starts a UI: its centre at m / 2
    traces = rolled[: (n - 1) * m].reshape(-1, m)
    for a, b in zip(traces[:-1][:1500], traces[1:][:1500]):
        bx.plot(span, 1e3 * np.r_[a, b], color=PALETTE[0], lw=0.3, alpha=0.08)
    bx.axhline(1e3 * float(res.p_ave), color=REFERENCE_COLOR, lw=0.8, ls="--", label="average power")
    bx.set_xlabel("UI")
    bx.set_ylabel("power at TP2, mW (reference receiver)")
    bx.set_title(f"TDEC {res.tdec_db:.2f} dB (PRBS13)")
    bx.legend(loc="lower right")
    fig.tight_layout()
    plt.show()
