"""Exceptions raised by brdr."""


class BrdrConfigError(ValueError):
    """The processor cannot run with this configuration or reference data.

    Unlike a problem with one thematic geometry, this affects every feature,
    so :meth:`brdr.aligner.Aligner.process` raises it instead of logging a
    warning per feature and returning empty results. A subclass of
    ``ValueError`` so existing ``except ValueError`` handlers keep working.
    """
