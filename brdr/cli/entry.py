"""Console-script entry point for the `brdr` command.

Kept separate from `brdr.cli.app` so that a plain `pip install brdr` (without
the `cli` extra) fails with a clear message instead of a raw
`ModuleNotFoundError` traceback when someone runs the `brdr` command.
"""

from __future__ import annotations

import sys


def main() -> None:
    try:
        from brdr.cli.app import main as app_main
    except ModuleNotFoundError as exc:
        # Only a missing optional dependency gets the install hint; any other
        # import error is a real bug and must surface as-is.
        if (exc.name or "").split(".")[0] not in ("typer", "yaml", "click", "rich"):
            raise
        sys.stderr.write(
            "The brdr CLI requires the optional 'cli' dependencies.\n"
            "Install them with: pip install brdr[cli]\n"
        )
        raise SystemExit(1) from None
    app_main()


if __name__ == "__main__":
    main()
