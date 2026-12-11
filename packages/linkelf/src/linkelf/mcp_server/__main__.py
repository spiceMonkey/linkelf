"""``python -m linkelf.mcp_server``: the same as the command ``linkelf-mcp`` (:mod:`linkelf.mcp_server.cli`)."""

import sys

from linkelf.mcp_server.cli import main

if __name__ == "__main__":
    sys.exit(main())
