"""Exceptions raised by brdr."""


class BrdrConfigError(ValueError):
    """The processor cannot run with this configuration or reference data.

    Unlike a problem with one thematic geometry, this affects every feature,
    so :meth:`brdr.aligner.Aligner.process` raises it instead of logging a
    warning per feature and returning empty results. A subclass of
    ``ValueError`` so existing ``except ValueError`` handlers keep working.
    """


class BrdrReferenceTypeError(BrdrConfigError):
    """The reference geometries are of a type the processor cannot use.

    Raised by the Dieussaert processor for a non-polygon reference. Unlike
    other :class:`BrdrConfigError` s, the default
    :class:`brdr.processor.AlignerGeometryProcessor` handles it by falling
    back to the Network processor.
    """


class BrdrServiceError(RuntimeError):
    """A remote service brdr depends on could not be reached or returned an
    unexpected response (network failure, HTTP error, invalid JSON).

    Raised, for example, by
    :func:`brdr.be.grb.utils.get_available_fiscal_parcel_years`. The
    underlying exception is available as ``__cause__``.
    """
