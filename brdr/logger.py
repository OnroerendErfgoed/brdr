import contextlib
import contextvars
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

    Warnings (`feedback_warning`) go to ``feedback.pushWarning`` when the
    feedback object has that method (a QgsProcessingFeedback has), so the host
    can show them as warnings. Info messages go to ``pushInfo``. A feedback
    object without ``pushWarning`` gets the warnings on ``pushInfo``, as before.
    The level is kept while messages are queued. Debug messages are not sent to
    a feedback object. Exceptions raised by the feedback object are not caught.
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
            self._push(text, warning=False)
            return
        LOGGER.info(text)

    def feedback_warning(self, text):
        if self.feedback is not None:
            self._push(text, warning=True)
            return
        LOGGER.warning(text)

    def _send(self, text, warning):
        method = getattr(self.feedback, "pushWarning", None) if warning else None
        (method or self.feedback.pushInfo)(text)

    def _push(self, text, warning):
        if in_worker_thread():
            with self._pending_lock:
                self._pending.append((text, warning))
            return
        self.flush()
        self._send(text, warning)

    def flush(self):
        """
        Pushes the queued messages of worker threads to the feedback object.
        Does nothing when called from a worker thread.
        """
        if self.feedback is None or in_worker_thread():
            return
        with self._pending_lock:
            pending, self._pending = self._pending, []
        for text, warning in pending:
            self._send(text, warning)


# The `Logger` of the Aligner that is loading data, if any (see
# `feedback_scope`). A context variable: every thread (and asyncio task) has
# its own, so a load in one thread never reports to another Aligner.
_active_feedback_logger = contextvars.ContextVar(
    "brdr_active_feedback_logger", default=None
)


@contextlib.contextmanager
def feedback_scope(logger):
    """
    Sends brdr's log messages of the code in the ``with`` block (e.g. the
    load-time warnings of the loaders and of `normalize_geometries`) to the
    feedback object of `logger`, as `report` does.

    `Aligner.load_thematic_data` and `Aligner.load_reference_data` wrap the
    loader with it, so these messages reach the Aligner's feedback (in brdrQ:
    the Processing log) in the same way as the Aligner's own messages.

    Parameters
    ----------
    logger : Logger or None
        The `Logger` to send to. None: no change (messages go to the "BRDR"
        logger).
    """
    if logger is None:
        yield
        return
    token = _active_feedback_logger.set(logger)
    try:
        yield
    finally:
        _active_feedback_logger.reset(token)


def report(log: logging.Logger, level: int, msg: str, *args) -> None:
    """
    Logs a message to `log`, or, inside a `feedback_scope` with a feedback
    object, sends it to that feedback object instead (as
    `Logger.feedback_info` / `Logger.feedback_warning` do).

    Use it instead of ``log.warning(...)`` for messages a user should see
    while loading data: one message per load, not one per feature.

    Parameters
    ----------
    log : logging.Logger
        Logger to use without a feedback object (a logger of `get_logger`).
    level : int
        Logging level, e.g. ``logging.WARNING``.
    msg : str
        Message, with ``%``-style placeholders for `args`.
    *args
        Values for the placeholders.
    """
    logger = _active_feedback_logger.get()
    if logger is None or logger.feedback is None:
        log.log(level, msg, *args)
        return
    text = msg % args if args else msg
    if level >= logging.WARNING:
        logger.feedback_warning(text)
    elif level >= logging.INFO:
        logger.feedback_info(text)
    else:
        logger.feedback_debug(text)
