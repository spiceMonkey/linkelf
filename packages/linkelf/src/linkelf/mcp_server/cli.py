"""The console command ``linkelf-mcp``: LinkElf's MCP server over stdio.

``linkelf-mcp [--workspace FOLDER] [--allow FOLDER ...] [--memory-gb GB] [--cost-gate-minutes MIN] [--processes N] [--results-gb GB]``.
An MCP client starts it and talks to it over its stdin and stdout; it serves until the client closes them. ``--workspace`` is where
its handles, link specs and jobs are kept (default: a per-user folder, :func:`~linkelf.mcp_server.store.default_workspace`);
``--allow``, given once per folder, the folders a tool may read channel files and config sheets from (none by default). The job queue
(:mod:`~linkelf.mcp_server.jobs`) takes ``--memory-gb``, the memory budget of the running jobs (default 60 % of the machine's memory),
``--cost-gate-minutes``, above which a run starts only with ``accept_cost`` (default 10), ``--processes``, the worker count of the
engines' pools inside a job (default half the machine's processors, at most 4), and ``--results-gb``, the results' size cap, past
which the oldest ended jobs are removed (default 2). Without the MCP SDK it says, in one line, how to install it, and exits with status
1.
"""

from __future__ import annotations

import argparse
import sys

__all__ = ["main"]


def _parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="linkelf-mcp", description="LinkElf's MCP server, over stdio: an MCP client starts it.")
    ap.add_argument("--workspace", metavar="FOLDER", help="where handles, link specs and jobs are kept (default: a per-user folder)")
    ap.add_argument("--allow", metavar="FOLDER", action="append", default=[],
                    help="a folder the tools may read files from (channel files, config sheets); give it once per folder")
    ap.add_argument("--memory-gb", metavar="GB", type=float, default=None,
                    help="the memory budget of the running jobs (default: 60%% of the machine's memory)")
    ap.add_argument("--cost-gate-minutes", metavar="MIN", type=float, default=None,
                    help="a run estimated above this starts only with accept_cost (default: 10)")
    ap.add_argument("--processes", metavar="N", type=int, default=None,
                    help="the worker count of the engines' pools inside a job (default: half the processors, at most 4)")
    ap.add_argument("--results-gb", metavar="GB", type=float, default=None,
                    help="the results' size cap; past it the oldest ended jobs are removed (default: 2)")
    return ap


def main(argv=None) -> int:
    """Run the server: parse the arguments, check the SDK, open the workspace and serve stdio.

    Parameters
    ----------
    argv : sequence of str, optional
        The arguments; default the command line's.

    Returns
    -------
    int
        0 when the client closed the connection; 1 without the SDK; 2 for an allowed folder that does not exist or a queue setting
        that is not possible.
    """
    args = _parser().parse_args(argv)
    from linkelf.mcp_server.server import SDK_MISSING, run_stdio

    try:
        import mcp.server.lowlevel  # noqa: F401
        import mcp_types  # noqa: F401
    except ImportError:
        print(SDK_MISSING, file=sys.stderr)
        return 1
    from linkelf.mcp_server.jobs import QueueSettings
    from linkelf.mcp_server.store import Workspace

    try:
        ws = Workspace(args.workspace, args.allow)
        settings = QueueSettings.default(memory_gb=args.memory_gb, cost_gate_minutes=args.cost_gate_minutes,
                                         processes=args.processes, results_gb=args.results_gb).check()
    except (ValueError, OSError) as e:
        print(f"linkelf-mcp: {e}", file=sys.stderr)
        return 2
    run_stdio(ws, settings)
    return 0


if __name__ == "__main__":
    sys.exit(main())
