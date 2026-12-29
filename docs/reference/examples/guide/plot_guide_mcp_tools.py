"""
The MCP server's tools, called from Python
==========================================

The user guide's page on AI assistants (:doc:`/guide/mcp_server`). An assistant reaches LinkElf through the MCP server's tools; each
tool is also a Python call, :func:`~linkelf.mcp_server.tools.call_tool`, which needs no MCP SDK, so this example runs on a plain
install. It walks the order an assistant uses them in: the profiles, a reference design's link, its blocks, an edit (a new link, the
old one unchanged), and the check of whether each engine would run it and whether a run of it is a compliance claim.

The workspace is a temporary folder here; the server's own is a per-user folder, or the one ``--workspace`` names. Every answer is
plain JSON (``structured``) with a few lines of text beside it (``text``), as the server gives them.
"""

import json
import tempfile
from pathlib import Path

from linkelf.mcp_server import Workspace, call_tool

folder = tempfile.TemporaryDirectory()
ws = Workspace(Path(folder.name) / "workspace")

# %%
# Discover: the profiles, by family. A link takes a standard's sheet profile (with its config sheet) or a design profile.

print(call_tool(ws, "list_profiles", {"family": "design"}).text)

# %%
# A profile's values come with their units and sources (clauses and tables, cited; never their text). A design also says what it is
# judged by, the figures its field reads first.

d = call_tool(ws, "describe_profile", {"profile": "design/nrz-optical-reference", "parameters": ["DER_0", "fiber_length_m"]})
print(json.dumps(d.structured["parameters"], indent=1))
print(*d.structured["judged_by"], sep="\n")

# %%
# Build: the optical NRZ reference link, kept as a handle. The handle is the hash of the link's canonical record, so the same link
# has the same handle in any session, and a restart of the server keeps it.

made = call_tool(ws, "create_link", {"from": "profile", "profile": "design/nrz-optical-reference"})
print(made.text)
handle = made.structured["link"]
again = call_tool(Workspace(Path(folder.name) / "workspace"), "create_link", {"from": "profile", "profile": "design/nrz-optical-reference"})
print("the same handle after a restart:", again.structured["link"] == handle)

# %%
# Its blocks, narrowed to two: each with its type, its settings and its stages.

for b in call_tool(ws, "describe_link", {"link": handle, "blocks": ["ctle", "dfe"]}).structured["blocks"]:
    print(b["name"], b["type"], {k: v for k, v in b["settings"].items() if k in ("index", "taps")}, [s["kind"] for s in b["stages"]])

# %%
# A block's circuit: every type a Tx FFE's driver can be, sized on one loading and one device table. The server picks none; the user does, and
# the chosen one goes in the block's ``circuit`` or in ``edit_link``'s ``circuit`` edit.

driver = {"type": "DriverFfe", "name": "drv_ffe", "fields": {"taps": [0.75, -0.25], "segments": 16, "swing_v": 0.2}}
on = {"loading": {"c_pad_f": 100e-15}, "device_table": "example_finfet"}
sized = call_tool(ws, "compare_circuits", {"spec": driver, "timebase": {"baud_gbd": 53.125, "samples_per_ui": 32}, **on})
for c in sized.structured["candidates"]:
    f = {r["name"]: r["value"] for r in c["figures"]}
    print(f"{c['topology']}: {f['signal_power_w'] * 1e3:.2f} mW of signalling, a {f['pole_hz'] / 1e9:.0f} GHz pole. {c['choose']}")

# %%
# An edit gives a new link and leaves the one it came from as it was. A setting is a setting; a bypass, an insertion, a removal or a
# replacement changes the link's structure and is recorded in its edits.

edited = call_tool(ws, "edit_link", {"link": handle, "edits": [{"op": "set", "settings": {"ctle.index": 3}}]})
print(edited.text)
old = call_tool(ws, "describe_link", {"link": handle, "blocks": ["ctle"]}).structured["blocks"][0]["settings"]["index"]
new = call_tool(ws, "describe_link", {"link": edited.structured["link"], "blocks": ["ctle"]}).structured["blocks"][0]["settings"]["index"]
print("the CTLE's index, before and after:", old, new)

# %%
# Check: whether each engine would run it, read before any run, and whether a run of it is a compliance claim. A reference design is
# judged against its target bit error ratio, not a clause's compliance.

print(call_tool(ws, "check_link", {"link": edited.structured["link"]}).text)
folder.cleanup()
