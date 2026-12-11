"""
A standard's sheet as a link
============================

The user guide's first workflow (:doc:`/guide/sheet_link`). A standard's config sheet, the COM sheet a task force publishes, holds a
clause's reference values, and with the channel's files it describes the standard's reference link. Four steps build and run it:

#. :func:`~linkelf.profiles.catalog.catalog_profile` reads the sheet into a standard profile of the catalog (here ``802.3ck-KR``,
   IEEE Std 802.3ck-2022 Clause 163), every value with its cell as its source;
#. :func:`~linkelf.system.reference.reference_link` builds the link the sheet describes on the channel files
   (:class:`~linkelf.system.reference.ChannelFiles`): a transmitter, a :doc:`PackagedChannel </blocks/packaged_channel>` with its boards and
   packages, a crosstalk path per crosstalk file, the CTLE, a sampler and a DFE;
#. :func:`~linkelf.system.config.configure` combines the link and the profile into a configured link;
#. :func:`~linkelf.system.run.run_system` runs it. With :class:`~linkelf.engines.base.GridSearch` and no knobs listed, the search
   runs every point the sheet permits and keeps the best by its figure of merit, which is the search of IEEE 802.3 93A.1.6; with no
   optimizer the run evaluates the neutral settings the link holds, which is not the standard's figure.

The run's figure is ``margin_db``, the slicer margin at the detector error ratio, by the method of Annex 93A. A user who holds a COM
figure for the same sheet and channel compares the two themselves. The link at the settings found, walked with the sheet's
parameters, gives the same figure from its distribution at the slicer.

The sheet here is a cut-down sheet for Clause 163: its mandatory entries and the package of Table 163-11, with the Tx FFE and the
CTLE sweeps narrowed so that the example runs in a second, written to a temporary ``.csv``. The channel is made up: a 250 mm board
trace and one far-end crosstalk path, two-port networks written as the four-port Touchstone files a sheet's run reads by
:func:`~linkelf.system.rx_interference.write_channel_s4p` (:func:`~linkelf.io.touchstone.write_touchstone` writes any N-port network).
Neither is a product's.
"""

import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks.network import S2pNetwork
from linkelf.core.signal.analog.channel import board_s2p
from linkelf.core.signal.analog.sparams import S2p
from linkelf.engines.base import GridSearch
from linkelf.engines.statistical.engine import StatisticalEngine
from linkelf.engines.statistical.setup import sheet_setup
from linkelf.engines.statistical.walk import walk
from linkelf.profiles.catalog import catalog_profile
from linkelf.system import ChannelFiles, configure, reference_link, run_system
from linkelf.system.lower import lower
from linkelf.system.rx_interference import write_channel_s4p

ROWS = [("f_b", 53.125), ("f_min", 0.05), ("Delta_f", 0.01), ("L", 4), ("M", 32), ("R_0", 50), ("R_d", "[50 50]"),
        ("C_d", "[1.2e-4 1.2e-4]"), ("L_s", "[0.12 0.12]"), ("C_b", "[3e-5 3e-5]"), ("C_p", "[8.7e-5 8.7e-5]"),
        ("z_p (TX)", "[12; 1.8]"), ("z_p (NEXT)", "[12; 1.8]"), ("z_p (FEXT)", "[12; 1.8]"), ("z_p (RX)", "[12; 1.8]"),
        ("package_Z_c", "[87.5 87.5; 92.5 92.5]"), ("package_tl_gamma0_a1_a2", "[0 0.0009909 0.0002772]"), ("package_tl_tau", 0.006141),
        ("c(0)", 0.54), ("c(-1)", "[-0.1:0.05:0]"), ("c(1)", "[-0.1:0.05:0]"), ("N_b", 12), ("b_max(1)", 0.85), ("b_max(2..N_b)", 0.3),
        ("g_DC", "[-12:2:0]"), ("g_DC_HP", "[-4:2:0]"), ("f_z", 21.25), ("f_p1", 21.25), ("f_p2", 53.125), ("f_HP_PZ", 0.6640625),
        ("A_v", 0.413), ("A_fe", 0.413), ("A_ne", 0.608), ("f_r", 0.75), ("DER_0", 1e-4), ("sigma_RJ", 0.01), ("A_DD", 0.02),
        ("eta_0", 8.2e-9), ("SNR_TX", 33), ("R_LM", 0.95), ("T_r", 0.0075), ("T_r_filter_type", 1), ("Include PCB", 0),
        ("RESULT_DIR", "./results/")]
work = Path(tempfile.mkdtemp())
sheet = work / "kr_cut_down.csv"
sheet.write_text("\n".join(f"{k},{v}" for k, v in ROWS) + "\n", encoding="utf-8")

f = np.arange(0, 6001) * 10e6                                                    # 0 to 60 GHz
trace = S2pNetwork("trace", f, board_s2p(f, 250.0, 0.0, 0.0, 100.0, 50.0, [0.0, 3.8206e-4, 9.5909e-5], 5.79e-3))
coupled = 0.01 * (f / 26.5625e9) * np.abs(trace.two_port(f).s21) * np.exp(-2j * np.pi * f * 1.5e-9)
none = np.zeros_like(coupled)
thru = write_channel_s4p(trace, work / "thru.s4p", 60e9)
fext = write_channel_s4p(S2pNetwork("fext", f, S2p(none, coupled, coupled, none)), work / "fext.s4p", 60e9)

# %%
# The four steps, then the run.
profile = catalog_profile("802.3ck-KR", sheet)
link = reference_link(profile, ChannelFiles(thru, fext=[fext]))
conf = configure(link, profile)
print("through path:", " -> ".join(link.through), "; crosstalk:", [p.name for p in link.aggressors])

res = run_system(conf, StatisticalEngine(), optimizer=GridSearch(), workers=1)
print(f"slicer margin {res.values['margin_db'][0]:.3f} dB from {res.provenance.search.evaluated} settings; "
      f"Tx FFE {np.round(res.settings['tx.ffe_taps'], 3).tolist()}, CTLE index {res.settings['ctle.index']}")
neutral = run_system(conf, StatisticalEngine(), workers=1)
print(f"no search: {neutral.values['margin_db'][0]:.3f} dB at the neutral settings, which is not the standard's figure")

# %%
# The link at the settings the run found, walked with the sheet's parameters: the distribution at the slicer the figure is read
# from, the signal A_s and the noise and interference A_ni at the target, and the same figure to the bit.
chosen = res.link
w = walk(chosen, par=lower(chosen, workers=1).par)
assert w.margin_db == res.values["margin_db"][0]
print(f"walk at the settings found: A_s {w.A_s * 1e3:.2f} mV, A_ni {w.A_ni * 1e3:.2f} mV at DER_0, "
      f"20 log10(A_s / A_ni) = {20 * np.log10(w.A_s / w.A_ni):.3f} dB")

# %%
# The direct way in, with no link: the sheet and the files as the sheet's command line gives them (the sheet, the counts of far-end
# and near-end files, the files). A setup holds ranges, not settings, so its run needs an optimizer. It gives the same figure.
setup = sheet_setup(str(sheet), 1, 0, str(thru), str(fext), workers=1)
direct = StatisticalEngine().run(setup, optimizer=GridSearch())
assert direct.values["margin_db"] == res.values["margin_db"]
print(f"sheet_setup: slicer margin {direct.values['margin_db'][0]:.3f} dB")

# %%
# The noise budget at the slicer (RMS, mV), from ``SystemResult.budget``.
budget = res.budget
names = sorted(budget, key=budget.get)
fig, ax = plt.subplots(figsize=(6.4, 2.8))
ax.barh(names, [budget[n] * 1e3 for n in names], color="#2a78d6", height=0.6)
ax.set_xlabel("RMS at the slicer (mV)")
ax.set_title(f"802.3ck-KR, cut-down sheet: slicer margin {res.values['margin_db'][0]:.2f} dB")
fig.tight_layout()
plt.show()
