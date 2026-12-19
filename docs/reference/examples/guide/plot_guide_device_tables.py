"""
Device tables: the figures a technology gives its circuits
==========================================================

The user guide's page on device tables (:doc:`/guide/device_tables`). A circuit built from its response needs a few numbers from
the technology it is drawn in. :mod:`linkelf.devices` holds them as one table per technology, each figure by the vocabulary's name,
in SI, with the condition it was read at and its source. This example loads the two example tables, reads figures from them, compares
a switch's two resistances, and writes, checks and loads a table of its own, as a tool outside LinkElf would.
"""

import json
import math
import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from linkelf.devices import DeviceTableError, MissingFigureError, device_tables, load_device_table, table_schema

# %%
# The shipped tables, by name. Two are examples: figures from published sources where any were found and stated guesses
# otherwise, not any process's data. The others hold one reference design's own working figures, those its circuits read only.

print("shipped:", device_tables())
finfet = load_device_table("example_finfet")
print("classes:", finfet.class_names())
print(finfet.description[:180] + " ...")

# %%
# A figure in SI, for the n-channel device or the p-channel one, with the condition it was read at and its source. The source's
# first word says where it comes from: ``public``, ``guess``, ``project`` or ``extracted``.

f = finfet.figure("core", "omega_T")
print(f"omega_T: {f.at('n'):.4g} {f.unit} (n), {f.at('p'):.4g} (p): f_T {f.at('n') / 2 / math.pi / 1e9:.0f} and "
      f"{f.at('p') / 2 / math.pi / 1e9:.0f} GHz")
print("its source is", f.source_kind + ":", f.source[len(f.source_kind) + 2:][:110], "...")
print("core v_dd", finfet.value("core", "v_dd"), "V; thick v_dd", finfet.value("thick", "v_dd"), "V")

# %%
# A figure the table does not hold names the table, the class and the figure.

try:
    finfet.value("io", "v_dd")
except MissingFigureError as missing:
    print(missing)

# %%
# A switch's two resistances. ``r_on_w`` is the triode figure, near V_DS = 0: what a switch passing a small signal shows. ``r_sw_w``
# is the switching figure, the mean of V/I while the switch pulls its node from the rail to mid-swing, (3/4) V_DD / I_dsat to first
# order: what an edge's delay follows. On every class of both example tables the second is 1.8 to 2.7 times the first.

examples = ("example_finfet", "example_planar")
groups = [(t, c) for t in examples for c in ("core", "thick")]
tables = {t: load_device_table(t) for t in examples}
on = np.array([tables[t].value(c, "r_on_w") for t, c in groups]) * 1e3          # ohm m to kohm um
sw = np.array([tables[t].value(c, "r_sw_w") for t, c in groups]) * 1e3
for (t, c), a, b in zip(groups, on, sw):
    print(f"{t:15s} {c:6s} r_on_w {a:.2f}  r_sw_w {b:.2f} kohm um  ({b / a:.1f} times)")

fig, ax = plt.subplots(figsize=(7.0, 3.4), layout="constrained")
x = np.arange(len(groups))
w = 0.38
ax.bar(x - w / 2 - 0.01, on, w, color="#2a78d6", label="r_on_w, triode")
ax.bar(x + w / 2 + 0.01, sw, w, color="#eb6834", label="r_sw_w, switching")
for xi, b in zip(x, sw):
    ax.annotate(f"{b:.1f}", (xi + w / 2 + 0.01, b), textcoords="offset points", xytext=(0, 3), ha="center", fontsize=8)
ax.set_xticks(x, [f"{t.removeprefix('example_')}\n{c}" for t, c in groups])
ax.set_ylabel("resistance times width, kohm um")
ax.set_title("A switch's two resistances in the example tables")
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="y", color="#e6e6e6", linewidth=0.8)
ax.set_axisbelow(True)
ax.legend(frameon=False, loc="upper left")
plt.show()

# %%
# A table of one's own. Any tool can write one: JSON, by the schema the package ships (``table_schema()``, the file
# ``linkelf/devices/schema/device_table.schema.json``), which holds the vocabulary's names, units and broad ranges. Here a
# two-figure table, written to a file and loaded by its path.

schema = table_schema()
print(schema["title"], "-", len(schema["$defs"]["device_class"]["properties"]), "figures in the vocabulary")
mine = {
    "format": 1,
    "name": "my_process",
    "description": "a sketch: two figures of one class, read in a test bench of a process's own models",
    "classes": {"core": {
        "v_dd": {"value": 0.75, "unit": "V", "condition": "the core supply", "source": "extracted: the kit's nominal corner"},
        "r_sw_w": {"value": 0.55e-3, "unit": "ohm m", "condition": "inverter discharge at 0.75 V, n and p averaged",
                   "source": "extracted: an inverter-discharge test bench, the mean of V/I from the rail to mid-swing"}}},
}
folder = Path(tempfile.mkdtemp())
(folder / "my_process.json").write_text(json.dumps(mine, indent=1), encoding="utf-8")
table = load_device_table(folder / "my_process.json")
print(table.name, table.class_names(), table.value("core", "r_sw_w"), "ohm m")

# %%
# Where its figures were read. An extraction tool fills the optional ``provenance`` block as it writes the table: the kit and its
# version, the corner, the temperature and supply its benches ran at, itself and the day. Every field is optional, and the two
# numbers are checked against broad ranges. The digest names the figures and the block, whatever file they came from.

mine["provenance"] = {"process": "my process", "pdk_version": "0.9", "corner": "TT", "temperature_k": 300.0, "supply_v": 0.75,
                      "extracted_by": "my extraction bench 1.0", "date": "2026-12-15"}
(folder / "my_process.json").write_text(json.dumps(mine, indent=1), encoding="utf-8")
table = load_device_table(folder / "my_process.json")
print(dict(table.provenance), table.digest())

# %%
# A design names its tables by rows: here the 100G pluggable's CTLE as a circuit, its receive side on ``example_finfet``.
# ``configure`` records each table a circuit read, with its digest, the row that named it, the temperature and its provenance.

from linkelf.profiles.pam4_pluggable import pam4_pluggable_profile  # noqa: E402
from linkelf.system import build_link, configure  # noqa: E402

design = pam4_pluggable_profile(ctle_topology="source_degenerated", rx_device_table="example_finfet")
record = configure(build_link(design), design).record
for use in record.device_tables:
    print(use.block, use.side, use.table, use.digest, use.named_by, use.temperature_k, dict(use.provenance)["corner"][:7])

# %%
# A slip is refused, every problem named by where it is: here a capacitance in fF/um where the vocabulary's unit is F/m, and a
# p-channel value on the supply, which is one figure for both devices.

mine["classes"]["core"]["c_g_per_w"] = {"value": 1.0, "unit": "fF/um", "condition": "a gate at 0.75 V", "source": "guess: usual"}
mine["classes"]["core"]["v_dd"]["value_p"] = 0.75
(folder / "my_process.json").write_text(json.dumps(mine, indent=1), encoding="utf-8")
try:
    load_device_table(folder / "my_process.json")
except DeviceTableError as refused:
    for problem in refused.problems:
        print("-", problem)
