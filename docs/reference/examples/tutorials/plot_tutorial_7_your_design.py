"""
Tutorial 7: your own design
===========================

A standard says what a channel or a device must meet; a design says what a circuit is. In LinkElf both are profiles: data, not
code. A *design profile* holds a circuit's own values, each with its unit and its source (a datasheet, a design review), the limits
of what it can reach, and its noise. Applied over a standard's profile it replaces values and narrows limits, and the standard's
reference link then runs with that circuit's values. A profile names parameters, never a block's knobs: a mapping table takes each
name to where it goes.

This lesson writes a receiver's design as a profile over lesson 1's standard profile (Clause 163), checks what it changed, and
sweeps one of its values, the receiver's noise density, to find the most noise the design can carry on three channels and still
keep a margin of 3 dB at the target, the margin Clause 163 asks of a channel, taken here as the design's own criterion.
"""

# %%
# A design profile
# ----------------
#
# :func:`~linkelf.profiles.design.design_profile` takes values (bare, or as ``(value, unit, source)``) and limits (closed ranges).
# This design's transmitter has a signal-to-noise ratio of 31 dB, its receiver a noise density eta_0 of 2e-8 V^2/GHz, and its CTLE
# reaches DC gains from -8 dB to 0 dB only.

import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import BoardNetwork
from linkelf.engines.base import GridSearch
from linkelf.engines.statistical.engine import StatisticalEngine
from linkelf.profiles.base import ProfileConflict
from linkelf.profiles.catalog import catalog_profile
from linkelf.profiles.com_tables import com_verdict
from linkelf.profiles.design import design_profile
from linkelf.system import ChannelFiles, build_link, configure, run_system
from linkelf.system.rx_interference import write_channel_s4p
from linkelf.system.table import SHEET_BINDINGS

design = design_profile("my-serdes", values={"SNR_TX": (31.0, "dB", "transmitter characterization, rev A"),
                                             "eta_0": (2e-8, "V^2/GHz", "receiver noise simulation, rev A")},
                        limits={"g_DC": (-8.0, 0.0)}, source="design review")
for name, p in design.parameters.items():
    print(f"{name:7s} {p.value!s:8s} {p.unit:8s} from {p.source}")
print("limits:", design.limits)

# %%
# Names, not knobs
# ----------------
#
# The mapping table (:data:`~linkelf.system.table.SHEET_BINDINGS`) says where each name goes and what it is to a run: a value a block
# holds, an axis a search may vary, declared noise, an input of a solver. A knob set directly is ``configure(..., settings=...)``,
# which is not a profile.

for b in SHEET_BINDINGS:
    if b.parameter in ("SNR_TX", "eta_0", "g_DC", "A_v", "N_b"):
        print(f"  {b.parameter:7s} role {b.role:10s} target {b.target or '-':22s} engine field {b.engine_field}")

# %%
# Over the standard
# -----------------
#
# The standard profile is lesson 1's, read from the same cut-down sheet of Clause 163. :meth:`Profile.apply
# <linkelf.profiles.base.Profile.apply>` puts the design over it: the design's values replace the standard's, and the limits narrow
# to their overlap (the sheet's CTLE sweep, -12 dB to 0 dB, becomes the design's reach). A limit with no overlap is refused: no
# circuit can meet both.

work = Path(tempfile.mkdtemp())
ROWS = [("f_b", 53.125), ("f_min", 0.05), ("Delta_f", 0.01), ("L", 4), ("M", 32), ("R_0", 50), ("R_d", "[50 50]"),
        ("C_d", "[1.2e-4 1.2e-4]"), ("L_s", "[0.12 0.12]"), ("C_b", "[3e-5 3e-5]"), ("C_p", "[8.7e-5 8.7e-5]"),
        ("z_p (TX)", "[12; 1.8]"), ("z_p (NEXT)", "[12; 1.8]"), ("z_p (FEXT)", "[12; 1.8]"), ("z_p (RX)", "[12; 1.8]"),
        ("package_Z_c", "[87.5 87.5; 92.5 92.5]"), ("package_tl_gamma0_a1_a2", "[0 0.0009909 0.0002772]"), ("package_tl_tau", 0.006141),
        ("c(0)", 0.54), ("c(-1)", "[-0.1:0.05:0]"), ("c(1)", "[-0.1:0.05:0]"), ("N_b", 12), ("b_max(1)", 0.85), ("b_max(2..N_b)", 0.3),
        ("g_DC", "[-12:2:0]"), ("g_DC_HP", "[-4:2:0]"), ("f_z", 21.25), ("f_p1", 21.25), ("f_p2", 53.125), ("f_HP_PZ", 0.6640625),
        ("A_v", 0.413), ("A_fe", 0.413), ("A_ne", 0.608), ("f_r", 0.75), ("DER_0", 1e-4), ("sigma_RJ", 0.01), ("A_DD", 0.02),
        ("eta_0", 8.2e-9), ("SNR_TX", 33), ("R_LM", 0.95), ("T_r", 0.0075), ("T_r_filter_type", 1), ("Include PCB", 0),
        ("RESULT_DIR", "./results/")]
sheet = work / "kr_cut_down.csv"
sheet.write_text("\n".join(f"{k},{v}" for k, v in ROWS) + "\n", encoding="utf-8")
standard = catalog_profile("802.3ck-KR", sheet)
mine = standard.apply(design)
print(f"{mine.name}: g_DC {standard.limits['g_DC']} -> {mine.limits['g_DC']}")
for line in mine.replaced:
    print("  replaced:", line)
try:
    standard.apply(design).apply(design_profile("too peaky", limits={"g_DC": (-12.0, -10.0)}))
except ProfileConflict as refused:
    print("refused:", refused)

# %%
# The design's margin
# -------------------
#
# The same steps as lesson 1, on three channels, traces of 500, 600 and 700 mm, with the standard alone and with the design over
# it: the search of the reference receiver's settings, then the margin the distribution at the slicer leaves at the target, the
# signal over the noise and interference at DER_0 in dB (lesson 1's closing figure). The configured link's record names the profile
# it ran with, the standard's and the design's combined. The design's noisier transmitter and receiver, and its CTLE that reaches
# less, cost margin, the more the longer the channel: the CTLE stops at -8 dB, and what it cannot take out of the loss stays as
# interference. :func:`~linkelf.profiles.com_tables.com_verdict` reads each margin against Clause 163's 3 dB.

LINE = dict(z_c_ohm=100.0, gamma_coeffs_per_mm=[0.0, 3.8206e-4, 9.5909e-5], tau_ns_per_mm=5.79e-3)
channels = {length: ChannelFiles(write_channel_s4p(BoardNetwork("trace", float(length), **LINE), work / f"thru_{length}mm.s4p", 60e9))
            for length in (500, 600, 700)}


def margin(profile, files):
    """The margin at the target of the reference link on a channel, configured with a profile, at the settings the sheet's search
    finds, and the run."""
    run = run_system(configure(build_link(profile, channels=files), profile), StatisticalEngine(), optimizer=GridSearch(), workers=1)
    return run.values["margin_db"][0], run


for length, files in channels.items():
    m_std, _ = margin(standard, files)
    m_mine, run = margin(mine, files)
    gain = run.link.link.blocks["ctle"].main.dc_gain_db[run.settings["ctle.index"]]
    print(f"{length} mm: the standard alone {m_std:.2f} dB; with the design {m_mine:.2f} dB (CTLE {gain:g} dB), "
          f"{com_verdict('802.3ck-2022-163', m_mine).verdict} against 3 dB; configured with {run.provenance.config.names}")

# %%
# A sweep of one setting
# ----------------------
#
# How much receiver noise can this design carry? Sweep eta_0, each point a design profile of its own over the standard, and read
# where the margin crosses 3 dB on each channel (by interpolation between the points): that is the receiver's noise budget on that
# channel. Where the margin stays below 3 dB at every point, no receiver noise is small enough, and the limit is elsewhere, here the
# CTLE's reach. A sweep is a loop over profiles: each point is data, and each result records the profile it ran with.

eta = np.geomspace(5e-9, 2e-7, 13)
sweep = {}
for length, files in channels.items():
    sweep[length] = [margin(standard.apply(design).apply(design_profile("eta", values={"eta_0": float(e)})), files)[0] for e in eta]
    above = np.asarray(sweep[length]) >= 3.0
    if above.all() or not above.any():
        print(f"{length} mm: the margin stays {'above' if above.all() else 'below'} 3 dB over the sweep")
    else:
        k = int(np.argmin(above))                                                # the first point below 3 dB
        x = np.interp(3.0, [sweep[length][k], sweep[length][k - 1]], np.log10([eta[k], eta[k - 1]]))
        print(f"{length} mm: the margin reaches 3 dB at eta_0 = {10 ** x:.2g} V^2/GHz")

fig, ax = plt.subplots(figsize=(6.4, 3.2))
for (length, margins), color in zip(sweep.items(), ("#2a78d6", "#1baf7a", "#eb6834")):
    ax.semilogx(eta, margins, "o-", color=color, label=f"{length} mm")
ax.axhline(3.0, color="#9aa4b1", ls="--", lw=1, label="3 dB (Clause 163's channel requirement)")
ax.axvline(design.value("eta_0"), color="#9aa4b1", ls=":", lw=1, label="the design's eta_0")
ax.set(xlabel="receiver noise density eta_0 (V²/GHz)", ylabel="margin at DER_0 (dB)", title="my-serdes over Clause 163")
ax.legend(fontsize=7, frameon=False)
fig.tight_layout()
plt.show()

# %%
# Where next
# ----------
#
# - :doc:`/guide/objects`: profiles, ``build_link`` (the link a profile describes, a sheet's here), ``configure`` and its record,
#   the mapping table, and the generic analyses.
# - :doc:`/api/profiles.design`, :doc:`/api/profiles.base`, :doc:`/api/system.table`, :doc:`/api/system.config`.
# - The gallery's :ref:`sphx_glr_auto_examples_profiles_plot_standard_and_design_profile.py` (a draft's sheet with a design over
#   it) and :ref:`sphx_glr_auto_examples_profiles_plot_run_system.py` (searches).
# - The rest of this manual is reference: :doc:`/blocks/index` for every block and the function pages for every function.
