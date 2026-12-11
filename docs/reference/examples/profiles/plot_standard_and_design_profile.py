"""
A standard profile and a design profile
=======================================

A **standard profile** is read from a COM config sheet
(:func:`linkelf.profiles.catalog.catalog_profile`): every parameter of the sheet becomes a named value
whose source is the sheet and cell; the catalog adds the annex the standard invokes, which selects the
named methods where the standards differ, and the modulation and noise set. A **design
profile** (:func:`linkelf.profiles.design.design_profile`) holds a circuit's own values, limits and
noise sources; :meth:`~linkelf.profiles.base.Profile.apply` combines the two (values replaced, limits
overlapped, conflicts raised). :func:`linkelf.system.reference.sheet_cells` is what a sheet's run reads of
the result (:func:`linkelf.system.lower.lower`): changed values replace the sheet's, and limits narrow the
swept settings.

The sheet here is a cut-down copy of the IEEE P802.3dj 200G KR config template (its mandatory entries,
the Rx FFE and the CTLE sweeps, values as in the template), written to a temporary .csv so the example
runs anywhere. The design profile is :func:`linkelf.profiles.design.illustrative_design`, whose
numbers are made up.
"""

import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.parameters import to_records
from linkelf.io.com_params import parameters_from_sheet
from linkelf.profiles import ProcedureOverride, catalog_profile, illustrative_design, profile_methods
from linkelf.system.reference import sheet_cells

ROWS = [("f_b", 106.25), ("f_min", 0.05), ("Delta_f", 0.01), ("L", 4), ("M", 32), ("R_0", 46.25),
        ("c(0)", 0.54), ("c(-1)", 0), ("N_b", 1), ("b_max(1)", 0.85), ("g_DC", "[-20:1:0]"),
        ("g_DC_HP", "[-6:1:0]"), ("f_HP_PZ", 1.328125), ("ffe_pre_tap_len", 6), ("ffe_post_tap_len", 8),
        ("N_bg", 2), ("N_bf", 4), ("N_f", 80), ("bmaxg", 0.05), ("DER_0", 2e-4), ("sigma_RJ", 0.01),
        ("A_DD", 0.02), ("eta_0", 7.5e-9), ("SNR_TX", 33.5), ("R_LM", 0.95), ("N_qb", 0), ("P_qc", 1e-7),
        ("Include PCB", 0), ("RESULT_DIR", "./results/")]
sheet_file = Path(tempfile.mkdtemp()) / "dj_kr_cut_down.csv"
sheet_file.write_text("\n".join(f"{k},{v}" for k, v in ROWS) + "\n", encoding="utf-8")

# %%
# The standard profile: values with their cells, the annex and its methods.
std = catalog_profile("802.3dj-200G-KR", sheet_file)
for key in ("f_b", "g_DC", "ffe_pre_tap_len", "annex", "modulation"):
    p = std.parameters[key]
    print(f"{key:16s} {p.value!s:12s} source: {p.source}")
print("limits:", std.limits)
print("methods:", profile_methods(std).as_dict())

# %%
# A mixed case is explicit: the same 178A profile with a non-MMSE receiver keeps the Annex 93A noise
# definitions, named per procedure and recorded in every result.
mixed = catalog_profile("802.3dj-200G-KR", sheet_file, procedures=(
    ProcedureOverride("noise_placement", "FV-LMS Rx FFE: 178A defines the noise for MMSE only",
                      "example", method="slicer"),))
print("mixed methods:", profile_methods(mixed).as_dict())

# %%
# The design profile on top: a 6-bit ADC, the CTLE's reachable gains, the Tx FFE range, and noise
# declared where it is (used by the time-domain engine).
design = illustrative_design()
both = std.apply(design)
print(both.name)
print("limits:", both.limits)
for line in both.replaced:
    print(" ", line)
param, _ = to_records(parameters_from_sheet(sheet_cells(both)))
print("N_qb:", param["N_qb"], " g_DC swept:", np.ravel(param["ctle_gdc_values"]).tolist())

# %%
# Ranges of the two CTLE settings: the standard's sweep, the design's limit, and the sweep the engine
# runs after the profiles are combined.
fig, ax = plt.subplots(figsize=(7.2, 2.6))
names = ["g_DC", "g_DC_HP"]
fields = {"g_DC": "ctle_gdc_values", "g_DC_HP": "g_DC_HP_values"}
for i, key in enumerate(names):
    lo, hi = std.limits[key]
    ax.plot([lo, hi], [i + 0.2] * 2, color="#9aa4b1", lw=6, solid_capstyle="butt",
            label="standard sweep (sheet)" if i == 0 else None)
    lo, hi = design.limits[key]
    ax.plot([lo, hi], [i] * 2, color="#eb6834", lw=6, solid_capstyle="butt",
            label="design limit" if i == 0 else None)
    pts = np.ravel(param[fields[key]])
    ax.plot(pts, [i - 0.2] * pts.size, "o", ms=4, color="#2a78d6", label="swept after apply" if i == 0 else None)
ax.set_yticks(range(len(names)), names)
ax.set_ylim(-0.6, len(names) - 0.4)
ax.set_xlabel("Gain (dB)")
ax.legend(fontsize=7, loc="lower left", frameon=False)
fig.tight_layout()
plt.show()
