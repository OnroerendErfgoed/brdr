"""Validity cache and repair helpers (`ensure_valid`, `ensure_valid_output`)."""

import weakref

from shapely import make_valid
from shapely.geometry.base import BaseGeometry

from brdr.logger import get_logger

log = get_logger(__name__)


# ---------------------------------------------------------------------------
# Validity cache
# ---------------------------------------------------------------------------
# Shapely geometries are immutable, so the validity of one geometry object never
# changes. `is_valid` is O(n log n) and brdr checks the same objects many times
# (e.g. the input geometry before every overlay), so the outcome is remembered
# per object. Entries disappear together with the geometry (weak reference).
# Results of GEOS overlay operations and of `make_valid` on valid input are valid
# by construction and are registered as valid without a check. Final outputs
# are always checked for real (see `ensure_valid_output`).
_VALIDITY_CACHE: dict = {}


def _forget_validity(key, ref):
    entry = _VALIDITY_CACHE.get(key)
    if entry is not None and entry[0] is ref:
        _VALIDITY_CACHE.pop(key, None)


def _remember_validity(geometry: BaseGeometry, valid: bool) -> None:
    key = id(geometry)
    try:
        ref = weakref.ref(geometry, lambda r, key=key: _forget_validity(key, r))
    except TypeError:
        return
    _VALIDITY_CACHE[key] = (ref, valid)


def is_valid_cached(geometry: BaseGeometry) -> bool:
    """`geometry.is_valid`, computed at most once per geometry object."""
    entry = _VALIDITY_CACHE.get(id(geometry))
    if entry is not None and entry[0]() is geometry:
        return entry[1]
    valid = geometry.is_valid
    _remember_validity(geometry, valid)
    return valid


def _valid_result(geometry):
    """Register the result of an operation on valid input as valid."""
    if geometry is not None:
        _remember_validity(geometry, True)
    return geometry


def ensure_valid(geometry: BaseGeometry) -> BaseGeometry:
    """
    Return `geometry` when it is valid, otherwise a repaired copy (make_valid).

    Cheap replacement for an unconditional ``make_valid(geometry)``, which costs
    a full validity check plus a copy even for valid input.
    """
    if geometry is None or geometry.is_empty or is_valid_cached(geometry):
        return geometry
    return _valid_result(make_valid(geometry))


def ensure_valid_output(geometry: BaseGeometry) -> BaseGeometry:
    """
    Guarantee a valid geometry for final output with a real (uncached) check.

    The cache trusts GEOS for intermediate results; this check makes sure an
    output geometry is valid even if that trust was ever misplaced.
    """
    if geometry is None or geometry.is_empty:
        return geometry
    if geometry.is_valid:
        _remember_validity(geometry, True)
        return geometry
    return _valid_result(make_valid(geometry))
