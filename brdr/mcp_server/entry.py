"""Console-script entry point for the `brdr-mcp` command.

Kept separate from `brdr.mcp_server.server` so that a plain `pip install brdr`
(without the `mcp` extra) fails with a clear message instead of a raw
`ModuleNotFoundError` traceback when someone runs the `brdr-mcp` command.
"""

from __future__ import annotations

import sys


def main() -> None:
    try:
        from brdr.mcp_server.server import main as server_main
    except ModuleNotFoundError as exc:
        # Only a missing optional dependency gets the install hint; any other
        # import error is a real bug and must surface as-is.
        if (exc.name or "").split(".")[0] not in ("mcp",):
            raise
        sys.stderr.write(
            "The brdr MCP server requires the optional 'mcp' dependencies.\n"
            "Install them with: pip install brdr[mcp]\n"
        )
        raise SystemExit(1) from None
    server_main()


if __name__ == "__main__":
    main()
