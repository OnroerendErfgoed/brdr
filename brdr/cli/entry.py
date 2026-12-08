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
    except ImportError:
        sys.stderr.write(
            "The brdr CLI requires the optional 'cli' dependencies.\n"
            "Install them with: pip install brdr[cli]\n"
        )
        raise SystemExit(1)
    app_main()


if __name__ == "__main__":
    main()
