"""
The MCP server's runs, called from Python
=========================================

The user guide's page on AI assistants (:doc:`/guide/mcp_server`). After building a link (the example before,
:ref:`sphx_glr_auto_examples_guide_plot_guide_mcp_tools.py`), an assistant runs it: ``run`` returns a job at once with its estimate
and its memory class, ``job_status`` follows it, ``get_result`` gives its figures in the terms the field reads, ``compare_results``
puts two side by side, ``sweep`` runs one analysis at a list of values and ``plot`` gives an image. Each tool is also a Python call, :func:`~linkelf.mcp_server.tools.call_tool`, which
needs no MCP SDK, so this example runs on a plain install with matplotlib.

The link is the electrical NRZ reference link (25.78125 Gb/s, a CTLE, a DFE and a bang-bang clock recovery): its statistical run
searches the receiver's settings, some minutes, and a short time-domain count then runs at the settings it found. Each job is a
worker process of its own, started by the "spawn" method: a script that starts jobs keeps its code under
``if __name__ == "__main__":``, since a worker imports the script that started it.
"""

import base64
import io
import tempfile
from pathlib import Path

from linkelf.mcp_server import Workspace, call_tool

folder = tempfile.TemporaryDirectory()
ws = Workspace(Path(folder.name) / "workspace")


def finished(job: str) -> dict:
    """Wait for the job with ``job_status``, as an assistant does: each call answers when the job ends or after ``wait_s``."""
    while True:
        status = call_tool(ws, "job_status", {"job": job, "wait_s": 30}).structured
        if status["state"] in ("finished", "failed", "cancelled"):
            return status


# %%
# The link, and the estimate before anything runs: what the run will take, from what, and how much memory. A run above the server's
# threshold (ten minutes by default) would start only with ``accept_cost=true``; this one is below it.

if __name__ == "__main__":
    link = call_tool(ws, "create_link", {"from": "profile", "profile": "design/nrz-25g-reference"}).structured["link"]
    print(call_tool(ws, "run", {"link": link, "analysis": "ber", "estimate_only": True}).text)

# %%
# The statistical engine's bit error ratio, as a job: the call returns at once, and the job's result comes when it has finished. Its
# summary leads with the figures the field reads, each simulated, then the run's warnings word for word, its CTLE by its peaking and the
# Python that reruns it without the server.

if __name__ == "__main__":
    stat = call_tool(ws, "run", {"link": link, "analysis": "ber"}).structured["job"]
    print(finished(stat)["state"])
    result = call_tool(ws, "get_result", {"job": stat})
    print(result.text)
    print(result.structured["snippet"].replace(str(ws.root), "<workspace>"))

# %%
# The time domain at the settings the statistical run found (``settings_from``): 200,000 bits counted, with their 99 % interval, so
# the two engines are read at one point. ``compare_results`` puts the two side by side and says what differs in their links (here
# nothing: one link, two engines).

if __name__ == "__main__":
    count = call_tool(ws, "run", {"link": link, "analysis": "ber", "engine": "time_domain", "n_symbols": 200_000,
                                  "settings_from": stat}).structured["job"]
    print(finished(count)["state"])
    print(call_tool(ws, "compare_results", {"jobs": [stat, count]}).text)

# %%
# A plot of the statistical result, as the image the run's worker drew: the bathtub of the distribution at the slicer against the
# target.

if __name__ == "__main__":
    import matplotlib.image as mpimg
    import matplotlib.pyplot as plt

    image = call_tool(ws, "plot", {"job": stat, "kind": "bathtub"}).images[0][0]
    fig, ax = plt.subplots(figsize=(6.5, 4.0))
    ax.imshow(mpimg.imread(io.BytesIO(image), format="png"))
    ax.set_axis_off()
    plt.show()
    print(len(base64.b64encode(image)), "characters of PNG, as the server sends it")

# %%
# A sweep: the bit error ratio against the CTLE's setting, about the one the statistical run found. Every other setting stays where the
# search left it (``settings_from``), the DFE's taps among them, so the sweep shows how sharply the link depends on this one; each value's
# link is kept, and the points run one at a time in one job.

if __name__ == "__main__":
    index = result.structured["settings"]["ctle.index"]
    swept = call_tool(ws, "sweep", {"link": link, "vary": "setting", "name": "ctle.index", "analysis": "ber",
                                    "values": [i for i in range(index - 2, index + 3) if i >= 0], "settings_from": stat}).structured
    print(finished(swept["job"])["state"])
    print(call_tool(ws, "get_result", {"job": swept["job"]}).text)
    image = call_tool(ws, "plot", {"job": swept["job"], "kind": "sweep"}).images[0][0]
    fig, ax = plt.subplots(figsize=(6.5, 4.0))
    ax.imshow(mpimg.imread(io.BytesIO(image), format="png"))
    ax.set_axis_off()
    plt.show()

    from linkelf.mcp_server.jobs import queue_for

    queue_for(ws).shutdown()                          # as the server does when its client closes it
    folder.cleanup()
