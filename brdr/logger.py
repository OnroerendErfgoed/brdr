import logging
import sys
import threading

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


_worker_state = threading.local()


def mark_worker_thread():
    """
    Marks the current thread as a brdr worker thread (use it as the
    ``initializer`` of a ThreadPoolExecutor). A `Logger` never calls its
    feedback object from such a thread: the messages wait until `Logger.flush`
    is called from the thread that runs the work (see `Logger`).
    """
    _worker_state.is_worker = True


def in_worker_thread() -> bool:
    """True in a thread marked with `mark_worker_thread`."""
    return getattr(_worker_state, "is_worker", False)


class Logger:
    """
    Sends brdr messages to a feedback object (e.g. a QgsProcessingFeedback) or,
    without one, to the "BRDR" logger.

    A feedback object (a Qt object in QGIS) is not safe to use from other
    threads. Messages from brdr worker threads (see `mark_worker_thread`) are
    therefore queued, and pushed to the feedback object by `flush` or by the
    next message from a non-worker thread, in their original order.
    """

    def __init__(self, feedback=None):
        self.feedback = feedback
        self._pending = []
        self._pending_lock = threading.Lock()

    def __getstate__(self):
        # A lock can't be copied or pickled (processors are): start empty.
        return {"feedback": self.feedback}

    def __setstate__(self, state):
        self.__init__(state.get("feedback"))

    def feedback_debug(self, text):
        if self.feedback is not None:
            # self.feedback.pushInfo(text)
            return
        LOGGER.debug(text)

    def feedback_info(self, text):
        if self.feedback is not None:
            self._push(text)
            return
        LOGGER.info(text)

    def feedback_warning(self, text):
        if self.feedback is not None:
            self._push(text)
            return
        LOGGER.warning(text)

    def _push(self, text):
        if in_worker_thread():
            with self._pending_lock:
                self._pending.append(text)
            return
        self.flush()
        self.feedback.pushInfo(text)

    def flush(self):
        """
        Pushes the queued messages of worker threads to the feedback object.
        Does nothing when called from a worker thread.
        """
        if self.feedback is None or in_worker_thread():
            return
        with self._pending_lock:
            pending, self._pending = self._pending, []
        for text in pending:
            self.feedback.pushInfo(text)
