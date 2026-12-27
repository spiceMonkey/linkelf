"""LinkElf's MCP server: the package's profiles, blocks, channels, links and runs for an AI assistant.

A link engineer with LinkElf installed asks an assistant (Claude Code, Claude Desktop or any client of the Model Context Protocol)
to read a standard's values, load a channel, build a link or change one, run it in either engine and read the result; the assistant
calls this server's tools, and every value in an answer is the package's, every figure simulated. The server runs on the user's own
machine over stdio (``linkelf-mcp``), reads files only in the folders it is started with, writes only in its workspace, reaches no
network, runs no code it is given and holds no physics. It is the package's extra: installing ``linkelf[mcp]`` adds the MCP SDK it
serves the protocol with, and matplotlib for its plots; ``import linkelf`` never imports it.

- :mod:`~linkelf.mcp_server.store`: durable handles, links by their content and channels by their files, kept in a workspace folder;
  the guard that holds what a tool reads and writes;
- :mod:`~linkelf.mcp_server.library`: what the tools read from the package (the profile families, the reference designs) and how a
  kept link is built, edited, configured and checked;
- :mod:`~linkelf.mcp_server.jobs`: runs as jobs, each in a worker process of its own, a queue that knows each run's memory, the cost
  gate, and records that outlive a restart;
- :mod:`~linkelf.mcp_server.analyses`: what each analysis calls in the package, its memory class, its estimate and the Python that
  reruns it;
- :mod:`~linkelf.mcp_server.sweeps`, :mod:`~linkelf.mcp_server.searches` and :mod:`~linkelf.mcp_server.judging`: one thing varied over a
  list of values, a search of a link's settings, and a PMD's compliance report, each as one job;
- :mod:`~linkelf.mcp_server.results`: a run's summary, its arrays, its settings and its digest on disk;
- :mod:`~linkelf.mcp_server.plots`: a run's plots, drawn by its worker with :mod:`linkelf.viz`;
- :mod:`~linkelf.mcp_server.tools`: the tools, their JSON schemas and :func:`~linkelf.mcp_server.tools.call_tool`, which runs one
  without the protocol;
- :mod:`~linkelf.mcp_server.resources`: the server's instructions and its resources (a profile's table, a block type's page, a page of the
  user guide, a job's result, arrays and plots);
- :mod:`~linkelf.mcp_server.prompts`: the workflows a user starts by name;
- :mod:`~linkelf.mcp_server.views`: values as small plain JSON, and a result in the terms its field reads;
- :mod:`~linkelf.mcp_server.server`: the tools and resources on the SDK's server, over stdio;
- :mod:`~linkelf.mcp_server.cli`: the command ``linkelf-mcp``.

What a client sees (every tool's name, description, schemas and annotations, the resource templates, the prompts and the instructions' digest) is
recorded and held to the record by a test, as the engines' API is. The
manual's guide page "Using LinkElf from an AI assistant" says how to set it up.
"""

from linkelf.mcp_server.store import Workspace
from linkelf.mcp_server.tools import TOOL_NAMES, ToolResult, call_tool

__all__ = ["Workspace", "TOOL_NAMES", "ToolResult", "call_tool"]
