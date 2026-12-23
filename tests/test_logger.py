"""brdr must never log to stdout (the MCP stdio transport and CLI use it)."""

import io
import logging
import subprocess
import sys

import pytest

from brdr.logger import LOGGER, configure_console_logging


@pytest.mark.slow  # spawns a Python subprocess (~3-5 s)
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


@pytest.mark.slow  # spawns a Python subprocess (~3-5 s)
def test_module_messages_go_through_the_brdr_logger_only():
    """Every brdr module logs via a child of "BRDR", never via the root logger:
    configuring "BRDR" covers all messages, and brdr does not configure the
    root logger (logging.warning() would call logging.basicConfig())."""
    code = (
        "import logging, brdr.geometry.operations as g, brdr.logger as l;"
        "seen = [];"
        "h = logging.Handler(); h.emit = lambda r: seen.append(r.name);"
        "l.LOGGER.addHandler(h); l.LOGGER.propagate = False;"
        "g.log.warning('module-message');"
        "assert seen == ['BRDR.geometry.operations'], seen;"
        "assert not logging.getLogger().handlers, logging.getLogger().handlers"
    )
    subprocess.run([sys.executable, "-c", code], check=True)


def test_get_logger_names():
    from brdr.logger import get_logger

    assert get_logger("brdr.be.grb.loader").name == "BRDR.be.grb.loader"
    assert get_logger("brdr") is LOGGER
