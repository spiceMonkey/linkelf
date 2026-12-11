"""
Tutorial 1: a standard's reference link
=======================================

A standard judges a channel on a reference link it describes: a reference transmitter with its equalizer, the channel between two
device packages, a reference receiver with a CTLE and a DFE, and the noise and jitter each adds. This lesson builds that link for a
backplane lane of Clause 163 (100GBASE-KR1, 200GBASE-KR2 and 400GBASE-KR4) around a channel made in the script, and reads it with
the statistical engine: the pulse at the slicer, the distribution of the noise and interference there, its bathtub and the eye, at
any error ratio. It ends with the slicer margin at the detector error ratio, read from the same distribution, which is the figure the
clause judges a channel by.

The next lesson builds a link of one's own from blocks; :doc:`/guide/sheet_link` is the task page for a whole config sheet and
channel files.
"""

# %%
# A channel
# ---------
#
# A channel is an S-parameter network. Here it is a made-up board trace of 500 mm, a
# :class:`~linkelf.blocks.network.BoardNetwork` with the trace model of Annex 93A (its loss grows with the square root of frequency
# and with frequency), written as the four-port Touchstone file a standard's reference link reads by
# :func:`~linkelf.system.rx_interference.write_channel_s4p`. Its insertion loss at half the signalling rate, the Nyquist frequency,
# is the first thing to know about a channel.

import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from linkelf import viz
from linkelf.blocks import BoardNetwork
from linkelf.engines.base import GridSearch
from linkelf.engines.statistical.engine import StatisticalEngine
from linkelf.engines.statistical.eye import eye_width
from linkelf.engines.statistical.walk import walk
from linkelf.profiles.catalog import catalog_profile
from linkelf.profiles.com_tables import com_verdict
from linkelf.profiles.design import design_profile
from linkelf.system import ChannelFiles, build_link, configure, run_system
from linkelf.system.lower import lower
from linkelf.system.rx_interference import write_channel_s4p

work = Path(tempfile.mkdtemp())
LINE = dict(z_c_ohm=100.0, gamma_coeffs_per_mm=[0.0, 3.8206e-4, 9.5909e-5], tau_ns_per_mm=5.79e-3)
F_NYQUIST = 53.125e9 / 2

channel = BoardNetwork("trace", 500.0, **LINE)
thru = write_channel_s4p(channel, work / "thru_500mm.s4p", 60e9)
loss_db = -20 * np.log10(np.abs(channel.two_port(np.array([F_NYQUIST])).s21[0]))
print(f"{thru.name}: insertion loss {loss_db:.1f} dB at {F_NYQUIST / 1e9:.4g} GHz")

# %%
# A standard's values: a profile
# ------------------------------
#
# A *standard profile* holds a standard's values, each with its source. :func:`~linkelf.profiles.catalog.catalog_profile` reads a
# COM config sheet, one source of a clause's reference values, into the catalog's profile of a clause,
# here ``802.3ck-KR`` (IEEE Std 802.3ck-2022, Clause 163). The sheet below is cut down to its mandatory entries, with the Tx FFE and
# CTLE sweeps narrowed so the lesson runs in a second; written to a temporary ``.csv`` it is read like any sheet. Every value keeps
# the cell it came from, and the catalog adds what the sheet does not say, such as the annex the clause invokes.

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

profile = catalog_profile("802.3ck-KR", sheet)
for name in ("f_b", "L", "DER_0", "SNR_TX", "annex"):
    p = profile.parameters[name]
    print(f"{name:7s} = {p.value!s:8s} from {p.source}")

# %%
# The reference link at the standard's settings
# ---------------------------------------------
#
# :func:`~linkelf.system.build.build_link` builds the link the profile describes around the channel file (a standard's sheet builds
# its reference link, :func:`~linkelf.system.reference.reference_link`): the transmitter with its FFE, the channel with the
# standard's device packages at both ends, the CTLE, the sampler and the DFE.
# :func:`~linkelf.system.config.configure` puts the profile's values on it. The reference receiver is not one fixed setting: Annex
# 93A chooses its Tx FFE, its CTLE's gains and its DFE for each channel, by a search over what the sheet permits (93A.1.6).
# :func:`~linkelf.system.run.run_system` on the statistical engine with :class:`~linkelf.engines.base.GridSearch`, and no settings
# listed, is that search: it tries every point the sheet permits, solves the DFE at each and keeps the best by the annex's figure
# of merit. The result's ``link`` is the configured link at the settings it chose; the rest of the lesson reads that link.

link = build_link(profile, channels=ChannelFiles(thru))
conf = configure(link, profile)
result = run_system(conf, StatisticalEngine(), optimizer=GridSearch(), workers=1)
chosen = result.link
gain_db = chosen.link.blocks["ctle"].main.dc_gain_db[result.settings["ctle.index"]]
print(f"through path: {' -> '.join(link.through)}; {result.provenance.search.evaluated} settings tried")
print(f"chosen: Tx FFE {np.round(result.settings['tx.ffe_taps'], 2).tolist()}, CTLE {gain_db:g} dB, "
      f"first DFE taps {np.round(result.settings['dfe.taps'][:3], 3).tolist()}")

# %%
# The pulse at the slicer
# -----------------------
#
# The statistical engine takes a link through its blocks' stages, at the settings they hold
# (:func:`~linkelf.engines.statistical.walk.walk`): the pulse of one symbol from the transmitter to the slicer, the spectra of the
# noise sources carried to the slicer, and the jitter. What no block holds, the sheet's own noise entries and its target, comes
# from the sheet's parameters, which :func:`~linkelf.system.lower.lower` reads off the configured link. At the sampling instant
# the pulse gives the cursor, the sample the decision is made on; the samples one UI apart after it are the post-cursors, which
# the DFE cancels within its taps' limits, and what it leaves is residual intersymbol interference.

par = lower(chosen, workers=1).par
w = walk(chosen, par=par)
M = int(par.signal.samples_per_ui)
h, c = w.pulses["through"], w.cursor
n_dfe = len(result.settings["dfe.taps"])
print(f"cursor {h[c] * 1e3:.2f} mV; the next three post-cursors {np.round(h[c + M * np.arange(1, 4)] * 1e3, 2).tolist()} mV, "
      f"which the DFE's {n_dfe} taps cancel")

fig, ax = plt.subplots(figsize=(6.4, 2.8))
ui = (np.arange(h.size) - c) / M
keep = (ui > -3) & (ui < n_dfe + 4)
ax.plot(ui[keep], h[keep] * 1e3, color="#2a78d6")
ax.plot([0.0], [h[c] * 1e3], "o", color="#eb6834", label="the cursor")
ax.plot(np.arange(1, n_dfe + 1), h[c + M * np.arange(1, n_dfe + 1)] * 1e3, "o", mfc="none", color="#eb6834",
        label="post-cursors in the DFE's reach")
ax.set(xlabel="UI from the cursor", ylabel="mV", title="The pulse at the slicer")
ax.legend(fontsize=7, frameon=False)
fig.tight_layout()
plt.show()

# %%
# The distribution at the slicer
# ------------------------------
#
# A sample at the slicer is the cursor times the symbol sent, plus everything else: each other cursor, less what the DFE cancels,
# times its own random symbol (the residual intersymbol interference), the crosstalk (none on this channel), and the noise and
# jitter. The transmitter's noise, the receiver's noise and the random jitter through the pulse's slope are Gaussian; the
# dual-Dirac jitter through the slopes is a sum of impulse pairs. The walk convolves them into one distribution of the noise and
# interference at the slicer (``w.pdf``), the answer the rest is read from. The result's ``budget`` gives each term as an RMS
# voltage.

budget = result.budget
for term, rms in sorted(budget.items(), key=lambda kv: -kv[1]):
    print(f"  {term:18s} {rms * 1e3:6.3f} mV RMS")
parts = {"residual ISI": w.budget["sci_pdf"], "noise and jitter": w.budget["noise_pdf"], "all of it": w.pdf}

# %%
# Its bathtub
# -----------
#
# The bathtub is the distribution's tail: at each voltage, the probability that the noise and interference reach that far. Read at a
# target error ratio it gives the amplitude of the noise and interference at that ratio, A_ni; the sheet's target is DER_0, 1e-4.
# Read at any other ratio, it gives that ratio's amplitude from the same distribution. Beside it is the signal, A_s: half the step
# between neighbouring levels at the slicer (with the sheet's level mismatch, R_LM). Read at the signal itself, the bathtub gives
# the probability that the noise and interference reach the decision threshold: the detector error ratio at the sampling instant,
# read on the same side of the eye as the target.

low = w.pdf.x_v <= 0                                       # the lower tail, where the distribution's CDF rises
x_v, log_cdf = w.pdf.x_v[low], np.log10(np.maximum(w.cdf[low], 1e-300))
print(f"signal A_s {w.A_s * 1e3:.2f} mV")
for target in (1e-4, 1e-8, 1e-12):
    print(f"  noise and interference at {target:g}: {-np.interp(np.log10(target), log_cdf, x_v) * 1e3:.2f} mV")
print(f"detector error ratio at the sampling instant: {10 ** np.interp(-w.A_s, x_v, log_cdf):.1e}")

fig, ax = plt.subplots(1, 2, figsize=(8.6, 3.2))
viz.distribution(ax[0], parts, decades=20, legend="lower center")
ax[0].set_title("The distribution at the slicer")
viz.bathtub(ax[1], {"all of it": w.pdf}, legend=None)
ax[1].axhline(par.signal.der_target, color="#9aa4b1", ls="--", lw=1)
for s in (-1, 1):
    ax[1].axvline(s * w.A_ni * 1e3, color="#9aa4b1", ls=":", lw=1)
    ax[1].axvline(s * w.A_s * 1e3, color="#eb6834", lw=1)
ax[1].set(ylim=(1e-24, 2.0), xlim=(-1.4 * w.A_s * 1e3, 1.4 * w.A_s * 1e3))
ax[1].set_title("Its bathtub: A_ni at DER_0 dotted, A_s in orange", fontsize=9)
fig.tight_layout()
plt.show()

# %%
# The eye
# -------
#
# At each phase across the UI the pulse is read there, with the DFE's taps held, and the distribution of each level's samples gives
# where they reach a given probability; joined across the UI these contours are the eye at that probability
# (:func:`~linkelf.engines.statistical.eye.eye_width`). The probability is the profile's target, so a design profile over the
# standard's that sets only ``DER_0`` gives the eye at another one: the lower the error ratio, the smaller the eye.


def walked(target):
    """The chosen link walked with the standard's values and the target DER_0 = target, and the parameters it read."""
    at = profile.apply(design_profile("target", values={"DER_0": target}))
    linked = configure(chosen.link, at)
    p = lower(linked, workers=1).par
    return walk(linked, par=p), p


eyes = {}
for target in (1e-4, 1e-8, 1e-12):
    wt, pt = walked(target)
    e = eye_width(wt.chans[0], wt.pdf.bin_v, wt.cursor + 1, pt, wt.budget)
    eyes[target] = e.contour
    S = e.contour.shape[0]
    print(f"middle eye at {target:g}: {(e.contour[S // 2, 2] - e.contour[S // 2, 3]) * 1e3:.2f} mV high, "
          f"{(e.left[1] + e.right[1]) / S:.3f} UI wide")

fig, ax = plt.subplots(figsize=(6.4, 3.4))
viz.eye_contour_levels(ax, eyes, target=1e-4)
ax.legend(fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(1.0, 1.0), title="error ratio", title_fontsize=7)
ax.set(xlabel="UI from the eye's centre", ylabel="mV", title="The eye at 1e-4, 1e-8 and 1e-12")
fig.tight_layout()
plt.show()

# %%
# Reading a result
# ----------------
#
# A result holds more than these readings. ``values`` holds the run's report per package case (one here), ``settings`` what the
# search chose, ready to run again, ``link`` the configured link at those settings, ready for the time-domain engine, and
# ``budget`` the noise terms printed above. ``provenance`` is what the run records of itself, enough to reproduce it and to judge
# it: the engine, the annex and the methods it used where standards differ, what the search did, how the link was configured (and
# which of the profile's values acted on nothing in the configuration, those the run reads from the sheet's parameters instead)
# and the warnings. A warning there is part of the answer and is not raised as a Python warning, so read it.

pv = result.provenance
print(f"engine {pv.engine}; annex {pv.annex}; methods {dict(pv.methods)}")
print(f"search: {pv.search.optimizer}, {pv.search.evaluated} points evaluated, estimate {pv.search.estimate}")
print(f"configured with {pv.config.names}; values that acted on nothing in the configuration: {len(pv.config.unused)}")
print(f"warnings: {list(pv.warnings) or 'none'}")

# %%
# The slicer margin, and the clause's requirement
# -----------------------------------------------
#
# The signal over the noise and interference at the target, 20 log10(A_s / A_ni) dB, is the slicer margin at the detector error
# ratio, by the method of Annex 93A (Equation (93A-1)); the result holds it as ``values["margin_db"]``. It is a reading of the
# distribution above, at one probability, beside the detector error ratio at the sampling instant read above. Clause 163 sets its
# requirement on a channel in that figure, which the clause calls COM, at least 3 dB (163.10.1), and
# :func:`~linkelf.profiles.com_tables.com_verdict` judges it so, as a compliance report judges a channel's row.

a_ni = w.A_ni
verdict = com_verdict("802.3ck-2022-163", result.values["margin_db"])
print(f"20 log10(A_s / A_ni) = 20 log10({w.A_s * 1e3:.2f} / {a_ni * 1e3:.2f}) = {20 * np.log10(w.A_s / a_ni):.2f} dB; "
      f"the run's figure {result.values['margin_db'][0]:.2f} dB")
print(f"Clause 163: {verdict.verdict} against {verdict.threshold_db:g} dB, margin {verdict.margin_db:+.2f} dB ({verdict.source})")
print(f"detector error ratio at the sampling instant {10 ** np.interp(-w.A_s, x_v, log_cdf):.1e}; "
      f"slicer margin at DER_0 {result.values['margin_db'][0]:.2f} dB")

# %%
# Where next
# ----------
#
# - :doc:`/guide/sheet_link`: a whole sheet and channel files with crosstalk, run as a link.
# - :doc:`/api/profiles.catalog`, :doc:`/api/system.reference`, :doc:`/api/system.run`, :doc:`/api/engines.statistical.walk`,
#   :doc:`/api/engines.statistical.eye`, :doc:`/api/viz.curves`, :doc:`/api/profiles.com_tables`: the functions used here.
# - The next lesson, :ref:`sphx_glr_auto_examples_tutorials_plot_tutorial_2_blocks_two_engines.py`, builds a link from blocks and
#   runs it on both engines.
