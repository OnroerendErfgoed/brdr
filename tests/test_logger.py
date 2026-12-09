"""brdr must never log to stdout (the MCP stdio transport and CLI use it)."""

import io
import logging
import subprocess
import sys

from brdr.logger import LOGGER, configure_console_logging


def test_import_writes_nothing_to_stdout():
    code = (
        "import brdr.aligner, brdr.logger as l;"
        "l.LOGGER.warning('hello-warning');"
        "assert not [h for h in l.LOGGER.handlers"
        " if getattr(h, 'stream', None) is __import__('sys').stdout]"
    )
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=True
    )
    assert "hello-warning" not in result.stdout
    # Python's last-resort handler still shows warnings, on stderr
    assert "hello-warning" in result.stderr


def test_configure_console_logging_is_idempotent():
    stream = io.StringIO()
    old_level = LOGGER.level
    try:
        configure_console_logging(level=logging.INFO, stream=stream)
        handler = configure_console_logging(level=logging.INFO, stream=stream)
        LOGGER.info("once")
        assert stream.getvalue().count("once") == 1
        assert logging.getLogger("brdr.be.grb.loader").getEffectiveLevel() == (
            logging.INFO
        )
    finally:
        for name in ("BRDR", "brdr"):
            logging.getLogger(name).removeHandler(handler)
            logging.getLogger(name).setLevel(old_level)
