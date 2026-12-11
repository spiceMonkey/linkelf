"""
A 200GBASE-DR4 fiber optic cabling channel at its table's limits: checked, built from blocks and budgeted
=========================================================================================================

The single-mode PAM4 PMD clauses bound the fiber optic cabling between the two MDIs (IEEE 802.3-2022 121.10 and 121.11 for
200GBASE-DR4): its operating distance, its insertion loss over the lane's wavelength range, its positive and negative dispersion,
DGD, its optical return loss, and each discrete reflectance by their number (Table 121-15).
:func:`~linkelf.system.optical_channel.run_cabling_check` judges a channel description against them
(:mod:`linkelf.profiles.optical_cabling` holds the tables), :func:`~linkelf.system.optical_channel.attach_channel` builds the same
channel from optical blocks after a transmitter, and :func:`~linkelf.system.optical_channel.run_link_budget` sets the transmitter's
OMA at its limit, the channel's loss and the stressed receiver sensitivity side by side (informative, as the clause's illustrative
budget is).

The channel here is at the table's limits: 500 m of cable at the table's largest attenuation (0.5 dB/km), two connections that
take the rest of the 3 dB, each reflecting at -42 dB (the largest Table 121-15 allows for two), a zero-dispersion wavelength
anywhere in the cable table's 1300 nm to 1324 nm and the largest slope, and DGD at 2.24 ps. A PAM4 transmitter and a Mach-Zehnder
at 1311 nm drive it through the time-domain engine; the loss read from the average power and the dispersion read from the field's
group delay are the check's. The left plot shows the channel's dispersion over the lane's range for the two ends of the cable's
zero-dispersion range against the table's limits; the right one the link budget. The numbers are the table's, not a product's.
"""

import dataclasses

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import Coupler, CwLaser, Link, MachZehnder, PamTransmitter, Photodetector, SingleModeFiber, Tia
from linkelf.core.signal.optical.field import SPEED_OF_LIGHT_M_S
from linkelf.core.types import Stimulus, TimeBase
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.design import design_profile
from linkelf.system import configure
from linkelf.system.optical_channel import (Connection, FiberSection, OpticalChannel, attach_channel, channel_dispersion_ps_per_nm,
                                            insertion_loss_db, run_cabling_check, run_link_budget)
from linkelf.viz.theme import PALETTE, style

PROFILE = "802.3-2022-121-200GBASE-DR4"
channel = OpticalChannel((Connection(1.375, -42.0), FiberSection(500.0, "B1.1", attenuation_db_per_km=0.5,
                                                                 zero_dispersion_wavelength_nm=(1300.0, 1324.0),
                                                                 zero_dispersion_slope_ps_per_nm2_km=0.093),
                          Connection(1.375, -42.0)), dgd_max_ps=2.24)
check = run_cabling_check(PROFILE, channel)
print(f"{PROFILE}, column {check.column.label}: {check.verdict.upper()}")
for q, measured, bound, limit, margin, passed, proven in check.table():
    print(f"  {q:32s} {measured:9.3f}  {bound:>3s} {limit:8.3f}  margin {margin:+7.3f}  {'pass' if passed else 'FAIL'}")

# the same channel from blocks, after a PAM4 transmitter at 1311 nm, through the time-domain engine
LAM, BAUD, M = 1311.0, 26.5625e9, 8
tb = TimeBase(ui_s=1 / BAUD, samples_per_ui=M)
tx = Link.chain(PamTransmitter("tx", tb, n_levels=4, amplitude_v=0.4), MachZehnder("mzm", tb, v_pi_v=2.0),
                feeds={"mzm.carrier": [CwLaser("laser", tb, power_dbm=3.0, wavelength_nm=LAM), Coupler("cpl")]})
link = attach_channel(tx, channel, PROFILE, corner="max")
last = link.through[-1]
link = dataclasses.replace(link, blocks={**link.blocks, "pd": Photodetector("pd", tb, shot_noise=False), "tia": Tia("tia", tb, z_t_ohm=1.0)},
                           through=link.through + ("pd", "tia"))
print("\nthe built channel:", " -> ".join(b for b in link.through if b.startswith("ch_")))
period = 2048
run = TimeDomainEngine().run(configure(link, design_profile("optical", values={"n_levels": 4})),
                             Stimulus("symbols", symbols=np.random.default_rng(5).integers(0, 4, period)), 4 * period, seed=1,
                             record=("mzm", last))
n = period * M
x, y = run.values["outputs"]["mzm"][1][-n:], run.values["outputs"][last][1][-n:]
loss = 10 * np.log10(np.mean(np.abs(x) ** 2) / np.mean(np.abs(y) ** 2))
f = np.fft.fftfreq(n, tb.dt_s)
X, Y = np.fft.fft(x), np.fft.fft(y)
band = (np.abs(f) < 0.4 * BAUD) & (np.abs(X) > 1e-3 * np.abs(X).max())
delay = sum(b.delay_samples_at(LAM * 1e-9) for b in link.blocks.values() if isinstance(b, SingleModeFiber))
order = np.argsort(f[band])
phase = np.unwrap(np.angle(Y[band] / X[band] * np.exp(2j * np.pi * f[band] * delay * tb.dt_s))[order])
beta2_l = -np.polyfit(f[band][order], phase, 3)[1] / (2 * np.pi ** 2)
dl = -2 * np.pi * SPEED_OF_LIGHT_M_S * beta2_l / (LAM * 1e-9) ** 2 * 1e3
want = channel_dispersion_ps_per_nm(channel, PROFILE, LAM)[1]
print(f"measured through the engine at {LAM:g} nm: loss {loss:.6f} dB (check {insertion_loss_db(channel, PROFILE, LAM):.6f}), "
      f"dispersion {dl:.6f} ps/nm (check {want:.6f})")

budget = run_link_budget(PROFILE, channel)
print(f"\nlink budget (informative): OMA {budget.oma_dbm:+.2f} dBm - channel {budget.channel_insertion_loss_db:.2f} dB = "
      f"{budget.received_oma_dbm:+.2f} dBm against {budget.receiver_oma_dbm:+.2f} dBm: margin {budget.margin_db:+.2f} dB "
      f"(the illustrative budget sets aside {budget.illustrative_other_penalties_db:.2f} dB beyond TDECQ)")

with style():
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.5, 4.0))
    lam = np.linspace(*check.column.wavelength_range_nm, 60)
    lo, hi = np.array([channel_dispersion_ps_per_nm(channel, PROFILE, w) for w in lam]).T
    a.plot(lam, hi, color=PALETTE[0], label="lambda_0 = 1300 nm (the largest)")
    a.plot(lam, lo, color=PALETTE[1], label="lambda_0 = 1324 nm (the least)")
    for v in (check.column.dispersion_max_ps_per_nm, check.column.dispersion_min_ps_per_nm):
        a.axhline(v, color=PALETTE[3], lw=0.8, ls="--")
    a.plot([LAM], [dl], "o", color=PALETTE[2], label=f"measured through the engine at {LAM:g} nm")
    a.set_xlabel("Wavelength (nm)")
    a.set_ylabel("Total dispersion (ps/nm)")
    a.set_title("500 m at the cable table's slope, against Table 121-13")
    a.legend(loc="upper left", fontsize=8)
    steps = [("Tx OMA (limit)", budget.oma_dbm), ("after the channel", budget.received_oma_dbm),
             ("stressed sensitivity", budget.receiver_oma_dbm)]
    b.bar(range(3), [v for _, v in steps], color=[PALETTE[0], PALETTE[1], PALETTE[3]])
    b.set_xticks(range(3), [s for s, _ in steps])
    for k, (_, v) in enumerate(steps):
        b.annotate(f"{v:+.2f} dBm", (k, v), ha="center", va="bottom" if v > 0 else "top", fontsize=8)
    b.set_ylabel("OMA_outer (dBm)")
    b.set_title(f"Link budget (informative): margin {budget.margin_db:+.2f} dB")
    fig.tight_layout()
    plt.show()
