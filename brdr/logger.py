import logging
import sys

# brdr is a library: it does not attach handlers to its logger, so the
# application decides where messages go. Without any configuration Python's
# last-resort handler still shows warnings and errors on stderr. Never write
# to stdout here: the MCP server speaks JSON-RPC over stdout, and the CLI can
# write results there.
LOGGER = logging.getLogger("BRDR")

_LOGGER_NAMES = ("BRDR", "brdr")


def get_logger(module_name: str) -> logging.Logger:
    """
    The logger of a brdr module: a child of the "BRDR" logger, so that one
    configuration of "BRDR" (level, handlers, propagation) covers every
    message of brdr. Use as ``log = get_logger(__name__)``.
    """
    name = module_name.removeprefix("brdr.").removeprefix("brdr")
    return LOGGER.getChild(name) if name else LOGGER


_FORMAT = "%(asctime)s - %(levelname)s - %(message)s"
_DATE_FORMAT = "%d-%b-%y %H:%M:%S"


def configure_console_logging(level=logging.WARNING, stream=None):
    """Send brdr log messages to a stream (stderr by default).

    Meant for applications such as the brdr CLI and MCP server, and for
    scripts that want to see brdr's messages without configuring logging
    themselves. Calling it again replaces the handler it added before.

    Parameters
    ----------
    level : int or str, optional
        Minimum level to show. Default is WARNING.
    stream : file-like, optional
        Where to write. Default is ``sys.stderr``.

    Returns
    -------
    logging.Handler
        The handler that was added.
    """
    handler = logging.StreamHandler(stream if stream is not None else sys.stderr)
    handler.setFormatter(logging.Formatter(fmt=_FORMAT, datefmt=_DATE_FORMAT))
    handler._brdr_console_handler = True
    for name in _LOGGER_NAMES:
        logger = logging.getLogger(name)
        for old in list(logger.handlers):
            if getattr(old, "_brdr_console_handler", False):
                logger.removeHandler(old)
        logger.addHandler(handler)
        logger.setLevel(level)
    return handler


class Logger:
    def __init__(self, feedback=None):
        self.feedback = feedback

    def feedback_debug(self, text):
        if self.feedback is not None:
            # self.feedback.pushInfo(text)
            return
        LOGGER.debug(text)

    def feedback_info(self, text):
        if self.feedback is not None:
            self.feedback.pushInfo(text)
            return
        LOGGER.info(text)

    def feedback_warning(self, text):
        if self.feedback is not None:
            self.feedback.pushInfo(text)
            return
        LOGGER.warning(text)
